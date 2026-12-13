# fork531-an2full

[fork531](../fork531) with one change: the AN2 rank-2 analog insert covers **all** eligible molecules instead of the
top half. Private kernel `charyeezy/casmi-fork531-an2full`.

## What we changed

| | change |
|---|---|
| [`fork531_an2full.ipynb`](fork531_an2full.ipynb) | cell 54 only. Its code is a zlib + base64 blob (`_E160_CELL35_Z`, no checksum); decoded, one line changes, `round(0.5 * len(_an2_elig))` → `round(1.0 * len(_an2_elig))`. [`scripts/an2_share.py`](../../scripts/an2_share.py) reproduces the decoded code exactly |
| [`kernel-metadata.json`](kernel-metadata.json) | kernel id only; the same 23 datasets |

Nobody had published a test of the AN2 share, so this was our own lever.

| kernel version | change | public MRR@25 |
|---|---|---|
| 1 | AN2 share 0.5 → 1.0 | **0.528** (submission 59808517, submitted 2026-12-13 23:30 AEDT, scored by 06:52 AEDT 14 Dec; −0.003 vs fork531; DISCARD) |

## Gate, written before the run

`~/casmi-data/gates/gate_fork531_an2full.py` runs `gate_fork531.py`, then requires the e160 audit's `an2` block to
show `eligible > 0` and `chosen == eligible`. The commit run showed 53 of 53 chosen (fork531: 26 of 53). It failed
first on the same inherited `[overlay]` check as fork531 and passed after that check was dropped (declared in
[fork531](../fork531/README.md#gate)).

## How to read the score

−0.003 against a base that scored identically to its source (fork520 and fork531 both reproduced their sources
exactly), so the loss is real on the public split, about one molecule. The extra analog inserts, which go to the
lower-confidence half of eligible molecules, displace more right answers from rank 2 than they add. The same change
on the 0.532 notebook ([fork532-an2full](../fork532_an2full)) is running; the opposite direction, share 0.25
([fork531-an2q](../fork531_an2q)), is running.
