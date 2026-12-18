# zcontact — atomic and residue contact analysis for biomolecular structures (validated against Gemmi `contact`)

An independent ZBioKit member, kept as a finished, validated reference implementation and library: maintain it, do not grow its scope. The unified ZBioKit distribution is out of scope.

## Checks

```sh
zig fmt --check build.zig build.zig.zon src/*.zig tests/*.zig
zig build test --summary all        # unit tests plus the black-box CLI smoke script
zig build -Doptimize=ReleaseFast
scripts/validate_pairs.py STRUCTURE.cif.gz   # Gemmi pair-level oracle
```

- `validate_pairs.py` needs the ReleaseFast `zig-out/bin/zcontact` and a `gemmi` executable on `PATH` (or `--gemmi`). Pass means zero missing and zero extra pairs; distance deltas within 0.0055 Å (Gemmi prints 0.01 Å, zcontact 0.001 Å).
- Validation record, corpus results and benchmarks: `docs/VALIDATION.md`.

## Reference & data

- Oracle: Gemmi 0.7.4 (`gemmi contact`). Use already-installed tools or project-local/declarative environments; never install packages globally.
- `$HOME/pdb` is read-only. `$HOME/pdb/afdb` (clean AlphaFold DB models) suits smoke tests; use experimental PDB/mmCIF entries for altlocs, insertion codes, missing atoms, multiple models, assemblies and ligands. Keep small redistributable fixtures in this repository when tests need stable inputs.

## Invariants

- Selection rules, units, cutoffs, atom correspondence and edge-case behavior are documented in the CLI help and README; keep them in sync with any behavior change.

## Gotchas

- Raw `gemmi contact` output uses different altloc semantics, so `validate_pairs.py` compares against a surrogate mmCIF of zcontact's selected atoms. Conformer policy is tested separately (see `docs/VALIDATION.md`).
- Gemmi 0.7.4 `contact --count` reports half the actual row count; do not use it.

## Do not

- Do not import sibling ZBioKit repositories as implementation libraries. Copy a small, well-understood implementation instead, preserving licenses and attribution. The one considered exception is molecular-dynamics file I/O via `ztraj`, kept narrow and explicit.
