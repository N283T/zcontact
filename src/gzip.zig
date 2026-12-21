// zbiokit-commons: src/io/gzip.zig @ dfed06c (mode: forked)
//! Bounded gzip input using Zig's standard-library DEFLATE implementation.
//!
//! Forked from `zbiokit-commons/src/io/gzip.zig @ dfed06c` to preserve the
//! transparent plain-file fallback and `readFile(allocator, path, max_size)` API.

const std = @import("std");
const flate = std.compress.flate;

pub const default_max_size: usize = 1024 * 1024 * 1024;

const chunk_size = 64 * 1024;
const gzip_magic = [2]u8{ 0x1f, 0x8b };

/// Reads a plain or gzip-compressed file. Gzip is detected by magic bytes, not
/// only by its extension. Supports multi-member / BGZF gzip streams, verifies
/// per-member CRC32 and ISIZE trailers, and enforces `max_size` before each
/// chunk allocation. The caller owns the returned slice.
pub fn readFile(allocator: std.mem.Allocator, path: []const u8, max_size: usize) ![]u8 {
    var threaded: std.Io.Threaded = .init_single_threaded;
    const io = threaded.io();

    const file = try std.Io.Dir.cwd().openFile(io, path, .{});
    defer file.close(io);

    var magic_buf: [2]u8 = undefined;
    const sniffed = try file.readPositionalAll(io, &magic_buf, 0);
    if (sniffed < 2 or magic_buf[0] != gzip_magic[0] or magic_buf[1] != gzip_magic[1]) {
        var file_buf: [chunk_size]u8 = undefined;
        var file_reader = file.reader(io, &file_buf);
        var out: std.Io.Writer.Allocating = .init(allocator);
        errdefer out.deinit();
        var limited = file_reader.interface.limited(.limited(max_size + 1), &.{});
        const count = try limited.interface.streamRemaining(&out.writer);
        if (count > max_size) return error.StreamTooLong;
        return out.toOwnedSlice();
    }

    var file_buf: [chunk_size]u8 = undefined;
    var file_reader = file.reader(io, &file_buf);
    var window: [flate.max_window_len]u8 = undefined;

    var buf: std.ArrayListUnmanaged(u8) = .empty;
    errdefer buf.deinit(allocator);

    while (true) {
        try readMember(allocator, &file_reader.interface, &window, &buf, max_size);
        const peeked = file_reader.interface.peek(gzip_magic.len) catch |err| switch (err) {
            error.EndOfStream => {
                if (file_reader.interface.bufferedLen() == 0) break;
                return error.TrailingGzipData;
            },
            error.ReadFailed => return error.ReadFailed,
        };
        if (!std.mem.eql(u8, peeked[0..gzip_magic.len], &gzip_magic)) {
            return error.TrailingGzipData;
        }
    }

    return buf.toOwnedSlice(allocator);
}

fn readMember(
    allocator: std.mem.Allocator,
    input: *std.Io.Reader,
    window: []u8,
    buf: *std.ArrayListUnmanaged(u8),
    max_size: usize,
) !void {
    var decompressor: flate.Decompress = .init(input, .gzip, window);
    var crc = std.hash.Crc32.init();
    const member_start = buf.items.len;

    while (true) {
        if (buf.items.len == max_size) {
            var extra: [1]u8 = undefined;
            const n = try decompressor.reader.readSliceShort(&extra);
            if (n == 0) break;
            return error.StreamTooLong;
        }
        const want = @min(chunk_size, max_size - buf.items.len);
        try buf.ensureUnusedCapacity(allocator, want);
        const dest = buf.unusedCapacitySlice()[0..want];
        const n = try decompressor.reader.readSliceShort(dest);
        if (n == 0) break;
        crc.update(dest[0..n]);
        buf.items.len += n;
    }

    const meta = decompressor.container_metadata.gzip;
    if (crc.final() != meta.crc) return error.WrongGzipChecksum;
    if (@as(u32, @truncate(buf.items.len - member_start)) != meta.count) return error.WrongGzipSize;
}

test "gzip input is decompressed, bounded, CRC-verified, and multi-member aware" {
    const gz_data = [_]u8{
        0x1f, 0x8b, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x03,
        0x01, 0x0c, 0x00, 0xf3, 0xff, 'H',  'e',  'l',  'l',  'o',
        ' ',  'w',  'o',  'r',  'l',  'd',  '\n', 0xd5, 0xe0, 0x39,
        0xb7, 0x0c, 0x00, 0x00, 0x00,
    };
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();
    try tmp.dir.writeFile(std.testing.io, .{ .sub_path = "test.gz", .data = &gz_data });
    const path = try tmp.dir.realPathFileAlloc(std.testing.io, "test.gz", std.testing.allocator);
    defer std.testing.allocator.free(path);
    const value = try readFile(std.testing.allocator, path, 64);
    defer std.testing.allocator.free(value);
    try std.testing.expectEqualStrings("Hello world\n", value);
    try std.testing.expectError(error.StreamTooLong, readFile(std.testing.allocator, path, 5));

    var bad_crc = gz_data;
    bad_crc[bad_crc.len - 8] ^= 0xff;
    try tmp.dir.writeFile(std.testing.io, .{ .sub_path = "bad.gz", .data = &bad_crc });
    const bad_path = try tmp.dir.realPathFileAlloc(std.testing.io, "bad.gz", std.testing.allocator);
    defer std.testing.allocator.free(bad_path);
    try std.testing.expectError(error.WrongGzipChecksum, readFile(std.testing.allocator, bad_path, 64));

    const multi = gz_data ++ gz_data;
    try tmp.dir.writeFile(std.testing.io, .{ .sub_path = "multi.gz", .data = &multi });
    const multi_path = try tmp.dir.realPathFileAlloc(std.testing.io, "multi.gz", std.testing.allocator);
    defer std.testing.allocator.free(multi_path);
    const cat = try readFile(std.testing.allocator, multi_path, 64);
    defer std.testing.allocator.free(cat);
    try std.testing.expectEqualStrings("Hello world\nHello world\n", cat);
}
