"""How much of a dqi circuit's cost local rewrites could touch, before any rewrite search is built.

The dqi cost is R * Q^2 * T, so a rewrite search (RL, MCTS or beam search over local moves) can
only earn what local patterns hold. `RewriteReach` streams a circuit's text form once and bounds
each:

- `peak_live`: the most wires dirty at once, a wire being dirty from its first touch until an
  `HMR` or `R` cleans it (syndrome-input wires from the start). Relabelling wires reaches
  `Q = peak_live` without changing a gate; it overstates live wires uncomputed without a reset.
- `cancelling`: identical CCX pairs with nothing touching the target and no control written in
  between, or CCZ pairs with none of their wires written in between (CCZ is diagonal); each
  pair deletes to identity, two Toffolis.
- `recomputed`: CCX whose control pair is unwritten since that pair's previous CCX -- the
  `dqi_ir.CircuitColumns.recomputations` rule, counted with no spare-wire check, so an upper bound.
- `discarded`: CCX whose target is next reset by `R`, or never touched again outside a register.
- `conditioned`: CCX or CCZ inside a condition block or carrying an `if`, which a shot runs only
  sometimes (the verifier scores the per-shot mean); none of the patterns above count them.

The write rule and syndrome registers are `dqi_ir`'s. The text is 3+ GB for a current dqi part,
too much to build `dqi_ir.CircuitColumns` from, so `stream_lines` pipes it through a FIFO from a
separate process (kickmix's `to_file` holds the GIL, so a reader thread deadlocks).
"""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field
from pathlib import Path

from quantum_compilation.dqi_ir import CLEANING, OPCODE, syndrome_wires, written
from quantum_compilation.submission import Op

GATES = frozenset({"X", "Z", "CX", "CZ", "SWAP", "CCX", "CCZ", "CSWAP", "HMR", "R", "NEG"})
WRITER = "import kickmix as km, sys; km.Circuit.from_file(sys.argv[1]).to_file(sys.argv[2])"
Pair = tuple[int, int]


def stream_lines(circuit_path: Path) -> Iterator[str]:
    """kickmix's text form of a `.kmb`, line by line, never written to disk."""
    with tempfile.TemporaryDirectory() as tmp:
        fifo = Path(tmp) / "circuit.kmx"
        os.mkfifo(fifo)
        writer = subprocess.Popen([sys.executable, "-I", "-c", WRITER, str(circuit_path), str(fifo)])
        try:
            with fifo.open() as fh:
                yield from fh
            if writer.wait() != 0:
                raise RuntimeError(f"kickmix writer exited {writer.returncode} on {circuit_path}")
        finally:
            writer.kill()
            writer.wait()


@dataclass
class RewriteReach:
    toffolis: int = 0
    cancelling: int = 0
    recomputed: int = 0
    discarded: int = 0
    conditioned: int = 0
    peak_live: int = 0
    num_qubits: int = 0
    _index: int = field(default=0, init=False, repr=False)
    _depth: int = field(default=0, init=False, repr=False)
    _dirty: set[int] = field(default_factory=set, init=False, repr=False)
    _last_write: dict[int, int] = field(default_factory=dict, init=False, repr=False)
    _last_pair: dict[Pair, int] = field(default_factory=dict, init=False, repr=False)
    _last_ccz: dict[tuple[int, ...], int] = field(default_factory=dict, init=False, repr=False)
    # target -> (index, controls) of the CCX that last wrote it, while nothing has touched it since
    _pending: dict[int, tuple[int, Pair]] = field(default_factory=dict, init=False, repr=False)
    _registers: dict[str, str] = field(default_factory=dict, init=False, repr=False)
    _appended: list[tuple[int, str]] = field(default_factory=list, init=False, repr=False)
    _register_qubits: set[int] = field(default_factory=set, init=False, repr=False)

    COUNTS = ("toffolis", "cancelling", "recomputed", "discarded", "conditioned", "peak_live",
              "num_qubits")

    @classmethod
    def scan(cls, lines: Iterable[str]) -> RewriteReach:
        reach = cls()
        for line in lines:
            reach.feed(line)
        reach.resolve_syndrome()
        reach.discarded += len(reach._pending.keys() - reach._register_qubits)  # never read again
        return reach

    @property
    def toffoli_reach(self) -> int:
        return 2 * self.cancelling + self.recomputed + self.discarded

    def counts(self) -> dict[str, int]:
        return {name: getattr(self, name) for name in self.COUNTS}

    def feed(self, line: str) -> None:
        if line.startswith("BIT_") or not line.strip():
            return
        name, *args = line.split()
        if name in GATES:
            self.gate(name, args)
        elif name == "PUSH_CONDITION":
            self._depth += 1
        elif name == "POP_CONDITION":
            self._depth -= 1
        elif name == "REGISTER":
            self._registers[args[0]] = line.split('"')[1]
        elif name == "APPEND_TO_REGISTER" and args[0].startswith("q"):
            self._appended.append((int(args[0][1:]), args[1]))

    def resolve_syndrome(self) -> None:
        """Syndrome-input wires are dirty from the start; the declarations precede every gate."""
        self._register_qubits.update(q for q, _ in self._appended)
        for q in syndrome_wires(self._appended, self._registers):
            self.touch(q, dirty=True)
        self._appended.clear()

    def touch(self, q: int, dirty: bool) -> None:
        self.num_qubits = max(self.num_qubits, q + 1)
        if not dirty:
            self._dirty.discard(q)
        elif q not in self._dirty:
            self._dirty.add(q)
            self.peak_live = max(self.peak_live, len(self._dirty))

    def gate(self, name: str, args: list[str]) -> None:
        if self._appended:
            self.resolve_syndrome()
        self._index += 1
        op = Op(name, tuple(args), self._depth)
        code, qubits = OPCODE[name], list(op.qubits)
        last_ccx = {q: self._pending.pop(q) for q in qubits if q in self._pending}
        if name == "R":
            self.discarded += len(last_ccx)
        if name in ("CCX", "CCZ"):
            self.toffolis += 1
            if op.conditioned:
                self.conditioned += 1
            elif name == "CCX":
                self.toffoli(qubits, last_ccx.get(qubits[-1]))
            else:
                self.diagonal_toffoli(qubits)
        for q in written(code, qubits):
            self._last_write[q] = self._index
        for q in qubits:
            self.touch(q, dirty=code not in CLEANING)

    def toffoli(self, qubits: list[int], last_on_target: tuple[int, Pair] | None) -> None:
        """A cancelling pair is counted once, not also as a recomputation."""
        a, b, t = qubits
        pair = (min(a, b), max(a, b))
        prev_pair = self._last_pair.get(pair)
        self._last_pair[pair] = self._index
        if last_on_target and last_on_target[1] == pair and self.unwritten(pair, last_on_target[0]):
            self.cancelling += 1
            return
        self._pending[t] = (self._index, pair)
        if prev_pair is not None and self.unwritten(pair, prev_pair):
            self.recomputed += 1

    def diagonal_toffoli(self, qubits: list[int]) -> None:
        key = tuple(sorted(qubits))
        prev = self._last_ccz.pop(key, None)
        if prev is not None and self.unwritten(key, prev):
            self.cancelling += 1
        else:
            self._last_ccz[key] = self._index

    def unwritten(self, wires: tuple[int, ...], since: int) -> bool:
        return all(self._last_write.get(q, -1) < since for q in wires)
