# Six-view two-phase Rubik's Cube solver (WASM)

Entry for make.fun's "Build the best Rubik's Cube solver, 6 December 2026"
bounty ($150 in USDC): https://make.fun/bounty/rubiks-cube-solver-01-run-20261206

## How it works

`main.ts` (Node 22, no dependencies) parses each cube, builds six views of
it — the three choices of which axis plays U/D in Kociemba's two-phase
algorithm, each applied to the cube and to its inverse — and hands them to a
WebAssembly search core. The core is `solver.c`, compiled to wasm32 and
embedded in `main.ts` as base64; the readable C source is in this repository.

The core searches each view with the two-phase (G1 reduction) algorithm:

- Phase 1 drives twist, flip and the slice-edge combination into the
  subgroup G1 = <U, D, R2, F2, L2, B2>, enumerating phase-1 depths in
  increasing order with per-level node caps weighted toward the depths where
  short totals usually split. Children are ordered by their lower bound.
- Phase 2 solves inside G1 as a shallow branch-and-bound search plus a
  meet-in-the-middle hash table holding every G1 state within 7 moves of
  solved, so a phase-1 hit can be tested for a short finish almost instantly.
- Pruning tables (slice x twist, slice x flip, twist x flip,
  corner-perm x slice-perm, UD-edge-perm x slice-perm, corner-perm distance)
  are generated deterministically at startup; no table files are shipped.
- A total-length bound (depth + corner-perm distance) prunes phase-1 paths
  that cannot beat the incumbent solution.

Search is budgeted by node count only (170M nodes across the set of ten
cubes, unused budget rolling forward), never by the clock, so two executions
on the same input write byte-identical output.

## Measured results (practice set)

On the kit's practice set (10 cubes, par 14-16) this entry solves all ten
cubes in 15-20 moves (19, 20, 19, 19, 19, 15, 20, 18, 19, 16), for a
practice score of 742,577 of 1,000,000 (kit grade-local, both executions
byte-identical, about 44 seconds of the 60-second wall on the development
machine). That is well above the house two-phase baseline (first solution,
20-22 moves on the same set) but below the previous run's winning scores
(817,746-832,130); it does not claim optimality.

## Rebuilding the WASM core

```
zig cc -target wasm32-freestanding -O3 -nostdlib -DLB_MODE=3 \
  -Wl,--no-entry -Wl,--export-memory -Wl,--strip-all solver.c -o solver.wasm
```

then replace the base64 block in `main.ts` with the base64 of `solver.wasm`.

## License

MIT (see LICENSE).

## v2 changes

- Search is capped at 19 moves from the start (every scramble is at most 18
  moves, so longer incumbents only loosen the bounds), and the per-hit
  phase-2 node cap is raised 20k -> 100k so promising G1 hits get a real
  chance to finish short instead of aborting mid-search.
- Node budget raised to 195M across the set (38M per cube cap), still
  node-counted only, never clock-based, so output stays deterministic.
- If no solution under the 19 cap is recorded for a cube, a short
  loose-cap re-search guarantees a valid solution is always written.
- Practice set: 751,773 (10/10 solved, lengths 19,18,19,19,19,15,20,18,19,16),
  up from v1's 742,577.
