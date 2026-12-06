# Charmander C34 GitHub-Prep Audit

**When:** 2026-12-05/06 PT · **Where:** node-b (E-cores 18-25, CUDA_VISIBLE_DEVICES="")  
**Baseline:** C33 Phase A `e1485a51…` verified.

## Tier 1

| Item | Verdict | One-line |
|---|---|---|
| Symons-192 exact d=16 | **PASS** | 100% DRAT + algebraic d=16 agree; 6/6 drat-trim |
| Carbon Lean #8–#15 | **PASS** | 8/8 LEAN_OK_NANODA_OK; planted mutant rejected |
| Nonabelian Frobenius BB | **PASS** | CSS/k/girth/H_aut OK; d is <= ISD only |
| Zero-spill kernels | **HOLD** | Fixtures OK; Fonollosa hold until AJ2.1 done |

## Tier 2 (local only)

| Item | Verdict |
|---|---|
| AI2.1 Phase B | PASS (hold push) |
| AI4.1 Phase B | PASS (rehash; hold push) |
| gate_v5 | PASS (hold publish) |
| lean_comparator_v3 | PASS (hold publish) |

QPU=false · clay_proof=0 · no force-push · no .drat blobs.
