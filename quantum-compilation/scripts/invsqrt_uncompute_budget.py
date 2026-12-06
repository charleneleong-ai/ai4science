"""Per-stage forward and uncompute Toffolis of an invsqrt circuit, and what conditions the uncompute.

Each qubit's value across shots is fingerprinted after every step; a value's birth is the first
forward step holding it, and at each uncompute step the latest-born value still held marks how far
back the uncompute has got. The uncompute Toffolis spent between landmarks are set against the
forward Toffolis between the same landmarks. Findings: docs/invsqrt-diagnosis.md, "19ac00a3612d".

    uv run python scripts/invsqrt_uncompute_budget.py <invsqrt.kmb> --kick 10150 11700 \
        --landmark 6957 --landmark 5690 --landmark 904 --landmark 23 --verifiers <dir>
"""

from __future__ import annotations

import hashlib
from collections import Counter
from pathlib import Path
from typing import Annotated

import kickmix as km
import numpy as np
import typer

from quantum_compilation.cli import VerifiersOption
from quantum_compilation.invsqrt import sample_inputs
from quantum_compilation.submission import Op
from quantum_compilation.verify import load_verifier

TOFFOLI_LIKE = ("CCX", "CCZ", "CSWAP")


def fingerprints(state: np.ndarray) -> list[bytes]:
    return [hashlib.blake2b(np.packbits(row).tobytes(), digest_size=8).digest() if row.any() else b""
            for row in state]


def trace(ops: list[Op], sim: km.Simulator, qubits: list[km.q], kick: tuple[int, int], shots: int
          ) -> tuple[dict[int, float], list[tuple[int, float]]]:
    """Cumulative Toffolis per shot at each forward step, and (rewound-to, uncompute Toffolis)."""
    born: dict[bytes, int] = {}
    forward: dict[int, float] = {}
    rewind: list[tuple[int, float]] = []
    for a, b in Op.steps(ops, Op.body_start(ops), len(ops)):
        sim.do(Op.circuit(ops[a:b]))
        toffolis = sim.operation_statistics().num_toffoli_like / shots
        prints = fingerprints(sim.read_across_shots(qubits))
        if b <= kick[0]:
            forward[a] = toffolis
            for fp in filter(None, prints):
                born.setdefault(fp, a)
        elif a >= kick[1]:
            held = [born[fp] for fp in prints if fp in born]
            rewind.append((max(held, default=0), toffolis))
    return forward, rewind


def condition_kinds(ops: list[Op], start: int) -> Counter[str]:
    """Static Toffolis from `start` on, by how many measurement outcomes gate them."""
    gated = Op.condition_sources(ops, len(ops))
    kinds: Counter[str] = Counter()
    for i in range(start, len(ops)):
        if ops[i].name in TOFFOLI_LIKE:
            n = len(gated.get(i, ()))
            kinds["unconditioned" if not n else "1 outcome" if n == 1 else "several"] += 1
    return kinds


def main(
    circuit_path: Annotated[Path, typer.Argument(help="The invsqrt .kmb file.")],
    verifiers: VerifiersOption,
    kick: Annotated[tuple[int, int], typer.Option(help="Instructions bracketing the phase kick.")],
    landmark: Annotated[list[int], typer.Option(help="Forward instructions to split stages at.")],
    shots: Annotated[int, typer.Option(help="Inputs simulated as one batch.")] = 1024,
) -> None:
    vf = load_verifier(verifiers, "invsqrt")
    circuit = km.Circuit.from_file(str(circuit_path), format="kmb")
    spec = vf.ProblemSpecInvSqrt.for_n_p(10)
    x_reg, _ = vf.validate_registers(circuit, spec)
    ops = Op.parse(circuit)
    xs = sample_inputs(spec.max_x, shots, 0)
    sim = km.Simulator(batch_size=len(xs), debug_print=False, seed=0, counting_operations=True)
    sim.write_across_shots(x_reg, vf.to_bits(xs, spec.width))
    forward, rewind = trace(ops, sim, [km.q(i) for i in range(circuit.num_qubits)], kick, len(xs))
    steps = sorted(forward)

    def spent_before(at: int) -> float:
        return forward[steps[max(np.searchsorted(steps, at) - 1, 0)]]

    top, base = steps[-1], rewind[0][1]
    typer.echo(f"{len(xs)} inputs; forward {forward[top]:.1f}, uncompute {rewind[-1][1] - base:.1f} per shot")
    marks, previous_mark, previous_spent, low = sorted(landmark, reverse=True), top, base, top
    for held, spent in rewind:
        low = min(low, held)
        while marks and low <= marks[0]:
            mark = marks.pop(0)
            stage = spent_before(previous_mark) - spent_before(mark)
            typer.echo(f"  instructions {mark:>6}..{previous_mark:<6} forward {stage:6.1f}"
                       f"  uncompute {spent - previous_spent:6.1f}")
            previous_mark, previous_spent = mark, spent
    typer.echo(f"uncompute Toffolis by condition: {dict(condition_kinds(ops, kick[1]))}")


if __name__ == "__main__":
    typer.run(main)
