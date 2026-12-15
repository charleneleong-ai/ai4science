# fork531-an2q

[fork531](../fork531) with one change: the AN2 rank-2 analog insert covers the top **quarter** of eligible
molecules instead of the top half. Private kernel `charyeezy/casmi-fork531-an2q`.

Widening the insert to all eligible molecules ([fork531-an2full](../fork531_an2full)) scored 0.528, −0.003 against
fork531's 0.531, so this run tests the other direction.

## What we changed

| | change |
|---|---|
| [`fork531_an2q.ipynb`](fork531_an2q.ipynb) | cell 54 only, built by [`scripts/an2_share.py`](../../scripts/an2_share.py) `… 0.25`: `round(0.5 * len(_an2_elig))` → `round(0.25 * len(_an2_elig))` in the decoded e160 code |
| [`kernel-metadata.json`](kernel-metadata.json) | kernel id only; the same 23 datasets |

| kernel version | change | public MRR@25 |
|---|---|---|
| 1 | AN2 share 0.5 → 0.25 | **0.531** (ref 59827749, scored 15:10 AEDT 14 Dec) |

## Gate, written before the run

`~/casmi-data/gates/gate_fork531_an2q.py` runs `gate_fork531.py` (with the `[overlay]` check already dropped), then
requires `eligible > 0` and `chosen == round(0.25 * eligible)` (13 of 53 at the commit run's eligibility). Checked
before the run: it fails fork531's outputs (26 chosen) and fork531-an2full's (53 chosen).

## Result: DISCARD

The commit run chose 13 of 53 eligible molecules and passed the gate. The score, 0.531, ties fork531 exactly, so
narrowing the insert neither gains nor loses on the public split. fork531 stays pick A, as the simpler of the two.

With [fork531-an2full](../fork531_an2full) and [fork532-an2full](../fork532_an2full), the AN2 share curve is
0.25 → 0.531, 0.5 → 0.531, 1.0 → 0.528. Widening is closed; narrowing is flat.
