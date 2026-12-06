"""Where a dqi part's Toffolis go: forward pass, position scan and reverse pass, by kernel.

`ToffoliTrace` keeps one row per CCX/CCZ (gate index, the three wires, conditioned) from a single
streamed pass over `dqi_ir.gates`, so the 3+ GB text is read once and the analysis runs on ~320k
rows. `kernels` cuts the Toffoli stream into blocks -- a block ends at a gap of more than `gap`
gates or when a Toffoli's target was a control in the block (or the reverse). `family` names a
block from its shape: a block of n x 99, 42 or 15 Toffolis writing between one and n multipliers'
worth of targets (24, 12 or 6 wires each) is that many GF(2^24), GF(2^12) or GF(2^6) multiplies,
the public line's kernels; sizes divisible by two of them go to the closer target count.
`StageSplit` finds the position scan as the longest run of isolated Toffolis and compares the
passes either side of it: the reverse pass's excess over the forward pass is reverse-only work
less forward-only work, so a lower bound on the reverse-only Toffolis a shared-denominator
rewrite (ACC1) could remove.

Wires are not compared across passes: the circuit moves data with ~557k SWAPs, over half of
them classically conditioned, so the same product sits on different wires going back.
"""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from functools import cached_property
from itertools import pairwise

import numpy as np

from quantum_compilation.dqi_ir import Declarations, gates

FAMILIES = ("m24", "m12", "m6", "single", "other")
MULTIPLIERS = ((99, 24, "m24"), (42, 12, "m12"), (15, 6, "m6"))  # Toffolis, target wires, name
Shape = tuple[int, int, int]  # Toffolis, control wires, target wires


def family(shape: Shape) -> str:
    size, _, targets = shape
    if size == 1:
        return "single"
    fits = [
        (abs(math.log(targets / (size // k * width))), name)
        for k, width, name in MULTIPLIERS
        if size % k == 0 and width <= targets <= size // k * width
    ]
    return min(fits)[1] if fits else "other"


@dataclass(frozen=True)
class Kernel:
    start: int  # row index into the trace
    stop: int
    controls: int  # distinct control wires
    targets: int  # distinct target wires

    @property
    def shape(self) -> Shape:
        return (self.stop - self.start, self.controls, self.targets)


@dataclass
class ToffoliTrace:
    gate: np.ndarray  # index among the circuit's gates (`dqi_ir.GATES`)
    wires: np.ndarray  # (n, 3): controls, then target
    ccz: np.ndarray  # bool
    conditioned: np.ndarray  # bool
    num_qubits: int

    @classmethod
    def from_lines(cls, lines: Iterable[str]) -> ToffoliTrace:
        rows: list[tuple[int, int, int, int, bool, bool]] = []
        top = -1
        for index, op in enumerate(gates(lines, Declarations()), 1):
            qubits = op.qubits
            top = max(top, *qubits) if qubits else top
            if op.name in ("CCX", "CCZ"):
                rows.append((index, *qubits, op.name == "CCZ", op.conditioned))
        table = np.array(rows, np.int64).reshape(-1, 6)
        return cls(table[:, 0], table[:, 1:4], table[:, 4].astype(bool), table[:, 5].astype(bool), top + 1)

    def kernels(self, gap: int) -> list[Kernel]:
        gate, ccz, cuts = self.gate.tolist(), self.ccz.tolist(), [0]
        controls: set[int] = set()
        targets: set[int] = set()
        for i, (a, b, t) in enumerate(self.wires.tolist()):
            joined = gate[i] - gate[i - 1] <= gap and ccz[i] == ccz[i - 1]
            if i and not (joined and t not in controls and targets.isdisjoint((a, b))):
                cuts.append(i)
                controls, targets = set(), set()
            controls |= {a, b}
            targets.add(t)
        wires = self.wires.tolist()
        return [
            Kernel(s, e, len({q for w in wires[s:e] for q in w[:2]}), len({w[2] for w in wires[s:e]}))
            for s, e in pairwise([*cuts, len(gate)])
        ]


def shape_deltas(kernels: list[Kernel], lo: int, hi: int, top: int) -> list[tuple[Shape, int, int]]:
    """Kernel shapes whose Toffolis differ most between the passes: (shape, forward, reverse)."""
    forward = Counter(k.shape for k in kernels if k.stop <= lo)
    reverse = Counter(k.shape for k in kernels if k.start >= hi)
    delta = {s: (reverse[s] - forward[s]) * s[0] for s in forward | reverse}
    return [(s, forward[s], reverse[s]) for s in sorted(delta, key=lambda s: -abs(delta[s]))[:top]]


@dataclass
class StageSplit:
    trace: ToffoliTrace
    kernels: list[Kernel]  # cut at a gap that keeps whole multipliers together
    window: int = 1000
    density: float = 0.9

    @cached_property
    def row_family(self) -> np.ndarray:
        codes = [FAMILIES.index(family(k.shape)) for k in self.kernels]
        return np.repeat(np.array(codes, np.int8), [k.stop - k.start for k in self.kernels])

    @cached_property
    def scan(self) -> tuple[int, int]:
        """Row range of the longest run where isolated Toffolis are `density` of a window."""
        single = (self.row_family == FAMILIES.index("single")).astype(float)
        dense = np.flatnonzero(np.convolve(single, np.ones(self.window) / self.window, "same") > self.density)
        if not len(dense):
            return 0, 0
        run = max(np.split(dense, np.flatnonzero(np.diff(dense) > 1) + 1), key=len)
        lo, hi = max(int(run[0]) - self.window // 2, 0), int(run[-1]) + self.window // 2
        inside = np.flatnonzero(single[lo:hi])
        return lo + int(inside[0]), lo + int(inside[-1]) + 1

    def counts(self) -> dict[str, dict[str, int]]:
        lo, hi = self.scan
        out = {}
        for name, rows in (("forward", slice(0, lo)), ("scan", slice(lo, hi)), ("reverse", slice(hi, None))):
            fam = np.bincount(self.row_family[rows], minlength=len(FAMILIES))
            out[name] = {
                "toffolis": int(fam.sum()),
                **dict(zip(FAMILIES, fam.tolist(), strict=True)),
                "conditioned": int(self.trace.conditioned[rows].sum()),
            }
        return out
