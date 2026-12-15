# probe_analog

A measurement, not a candidate: how many molecules does [fork517](../fork517)'s analog channel find **on its own**?
Run as the private kernel `charyeezy/casmi-probe-analog`.

In fork517 the analog channel runs in `'dump'` mode: it proposes one- or two-step biotransformation edits of each test
spectrum's modified-cosine train neighbours, ranks them with a LightGBM ranker, writes `analog_cands.json`, and
leaves the submission unchanged. Its only effect on the score is through the VT × analog agreement bonus, so its
reach was never measured.

## What changed from fork517

| | change |
|---|---|
| cell 30 | the dump also keeps each molecule's ranked SMILES: `dumped[mid] = dict(direct=…, cands={…}, smiles=list(top.smiles))` |
| appended probe cell | copies `submission.csv` to `submission_pre_probe.csv`, then rewrites every row to that molecule's top-25 analog SMILES, or the dummy `C` where the channel proposes none, and prints `[probe] {rows, with_analogs, dummy, median_len}` |
| [`kernel-metadata.json`](kernel-metadata.json) | our private kernel id; otherwise fork517 v2's 17 datasets |

| kernel version | change | public MRR@25 |
|---|---|---|
| 1 | the two cells above | **0.103** (submission 59422009, submitted 2026-12-06 15:18 AEDT, scored by 22:12 AEDT; a measurement) |

## Gate, written before the run

`~/casmi-data/gates/gate_probe_analog.py` runs `gate_fork517_v2.py` on the pre-probe submission (so the whole fork517
pipeline must have run), then requires the `[probe]` line with 400 rows and at least 200 molecules with analogs, a
dummy count equal to 400 minus that, and a submission whose `C` dummies match it with no list longer than 25. It
fails on fork517 v2's outputs and passes a synthetic positive. The run passed it: 290 molecules with analogs, 110
dummies, median list length 23.

## How to read the score

The go/no-go line was set before the run at 0.02. **0.103 is far above it**: the channel alone carries about as much
MRR as 41 molecules at rank 1, over 400. So the analog channel does find correct structures by itself, and the line is
open.

What it does not say is whether those molecules are ones fork517 already ranks well. Overlap could not be measured
locally: the commit run is a smoke run, so its pre-probe submission has full lists for only 12 molecules (the other 388
hold one candidate), and the scoring rerun's lists are never visible to us. The next step, also fixed before the run,
measures that on the board: insert the analog top 3 at ranks 2, 4 and 6 of fork517's lists. Not yet submitted.
