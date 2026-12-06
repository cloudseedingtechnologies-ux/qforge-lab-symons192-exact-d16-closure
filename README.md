# qforge-lab-symons192-exact-d16-closure

Resolves Symons–Rajput–Browne `arXiv:2511.13560` `[[192,20,<=16]]` to **exact `d = 16`** via two independent paths (qforge-lab).

## Honesty
- `QPU = false`, `clay_proof = 0`
- Exact distance claim is for this finite CSS code only — not a Millennium / Clay proof.
- Bulk `.drat` blobs (~136 GB) are **not** included; the jsonl lists sha256s for local replay.

## Path A (DRAT)
- `ledger/symons192_w15_full_leaves.jsonl` — 2058 sec_L leaves, partition `1/1`, prefix-free, 0 stray.
- Label: `EXACT_DRAT_CERTIFIED_d_eq_16` (lower bound 16 + weight-16 logical witness).

## Path B (algebraic, zero DRAT)
- `prover/c35_symons192_inv_mask_prover.cpp` — INV_MASK MITM; independent Charmander replay: `exact_d = 16`.
- `prover/c35_exact_bb_prover.cpp` + `exact_bb_distances_settled.json` — also settles IBM-Gross / F16-180 / Champ codes.

## License
MIT.
