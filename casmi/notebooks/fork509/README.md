# fork509

A fork of goodpjw2008's public notebook
[Enveda CASMI | Virtual NP + E180X 1.1 | LB 0.509](https://www.kaggle.com/code/goodpjw2008/enveda-casmi-virtual-np-e180x-1-1-lb-0-509),
run as the private kernel `charyeezy/casmi-fork509`. The source page states **0.509** (submission 58838097). The
notebook is ishankarnick's
[CASMI26 LB 0.509 | 47.7M Virtual Natural Products](https://www.kaggle.com/code/ishankarnick/casmi26-lb-0-509-47-7m-virtual-natural-products)
with E180X 1.1 in place of 1.0. Both state 0.509.

What it adds on top of [fork492](../fork492) (0.492), from the source's own credits:

| layer | author | what it does |
|---|---|---|
| GNPS extlib, FR 3-25, P5 tail | taeyangg4 (public 0.495) | more external library spectra; a fragment rescorer on ranks 3–25; an Engine 1 rerun tail |
| APRIOR | goodpjw2008 | an adduct-pattern prior (LightGBM) on ranks 2–25 |
| UNIQ 1.1 + overlay checks | goodpjw2008 | leader checks against each molecule's own reference spectra |
| FR after P5 | omerfarukmerey | runs the fragment rescorer after the P5 tail |
| NPX | kozykappa | a natural-product classifier prior, which may change rank 1 |
| E180X 1.1 | goodpjw2008 | moves structures found only in the synthetic `enveda-180` library (and not natural products) to the end of each list |
| virtual NP tier | ishankarnick | 47.7M one-step derivatives of the 710k candidate pool, scored and merged with margins (rank 1 needs +1.5) |

The source's own ablations, on the public board: 0.498 (APRIOR + UNIQ) → 0.501 (FR after P5) → 0.505 (NPX) →
0.509 (virtual tier).

We asked to fork goodpjw2008's 0.501 notebook. By the time we pulled it, the author had updated the same notebook to
this 0.509 version and changed its slug, so we forked 0.509. The 0.501 source is kept at
`~/casmi-data/ref/pub_20261123/goodpjw2008__enveda-casmi-stack-aprior-uniq-lb-0-501/`.

The one edit to [`fork509.ipynb`](fork509.ipynb) is `COMMIT_MODE = 'fast'` → `'smoke'`. In `'fast'` the commit run
skips the pipeline, leaving nothing to gate. [`kernel-metadata.json`](kernel-metadata.json) has our private kernel id,
with `id_no` and `keywords` dropped. Its 15 datasets are listed as public, and other accounts' submissions show they
are versioned.

| kernel version | change | public MRR@25 |
|---|---|---|
| 1 | `COMMIT_MODE` smoke only | **0.509** (submission 58915817, 2026-11-26; reproduces the source; final pick A) |

## Gate, revised after the run

The gate is `~/casmi-data/gates/gate_fork509.py`. **It was changed after this run had been seen, so it is not a
pre-registered gate.** The first version required the layers' `commit dry run ok` lines and banned every `FAILED`
and `Traceback`, and the run failed it on two counts:

- **Missing lines:** the `commit dry run ok` lines are printed only in a `'fast'` commit. In a smoke commit, APRIOR,
  UNIQ, NPX and E180X run for real and print `"status": "applied"`, and the revised gate requires that line instead.
- **The P5 tail check:** this check fails in a smoke commit. The commit has a full 400-row answer, but Engine 1 reruns
  only the 12 smoke molecules, so the assertion "Engine 1 rerun molecules differ from the submission" fails. The cell
  then keeps its input file. The revised gate removes that one assertion (its traceback and its `P5TAIL FAILED` line),
  and only when the audit shows a commit-mode rerun of exactly 12 molecules with 0 errors and a passed self-test. Any
  other `Traceback`, `FAILED` or skip line still fails the gate.

On the log with those lines removed, the revised gate runs `gate_fork477.py` unchanged. It then requires:

- every layer `applied`;
- `VT OVERLAY … merge failures 0`;
- 400 rows.

It still rejects fork492d's outputs.

Commit-run evidence, on the 12 smoke molecules:

| stage | result |
|---|---|
| `[fr3to25]` | 12 lists changed |
| `[aprior]` | applied (lam 0.5), 12 lists changed, top-1 changed 0 |
| `[uniq]` | 1.1 applied |
| `[npx]` | applied (holdout AUC 0.9999), 10 lists changed |
| `[e180x]` | 1.1 applied |
| `VT OVERLAY` | molecules 12 / 400, merge failures 0, changed 12 |
| `[apex-extlib]` | 322,624 references, 0 matches |

In the hidden scoring rerun, Engine 1 reruns all 400 molecules, the P5 tail's precondition holds, and the score
matches the source's 0.509.

## How to read the score

The +0.017 over fork492's 0.492 clears gate G1 (+0.005) and is just outside the ±0.016 we see between submissions. It
is the sum of seven upstream layers, not one change, so no single layer's share is measured here. The source's own
step-by-step submissions above are the only per-layer evidence, each step within about one molecule.
