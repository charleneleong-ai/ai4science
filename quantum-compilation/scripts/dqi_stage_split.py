"""Split a dqi part's Toffolis into forward pass, position scan and reverse pass, by kernel.

    uv run python -I scripts/dqi_stage_split.py <circuit.kmb> --blend 33.62311 [--out split.json]

Streams the part once (`quantum_compilation.dqi_stages`). Stages and kernel families use blocks
cut at `STAGE_GAP` gates, which keeps whole multipliers together; the shape comparison uses
`SHAPE_GAP`, which splits batched multipliers so the same kernel lines up across passes. The
reverse pass's excess over the forward pass prices the best case of a shared-denominator rewrite
(ACC1, +`ACC1_QUBITS` qubits): every excess Toffoli removed and none added.
"""

from __future__ import annotations

import json
from pathlib import Path

import typer

from quantum_compilation.cost import blend_gain, dqi_cost_at, dqi_qubit_break_even
from quantum_compilation.dqi_stages import StageSplit, ToffoliTrace, shape_deltas
from quantum_compilation.rewrite_reach import stream_lines

STAGE_GAP, SHAPE_GAP = 400, 40
ACC1_QUBITS = 24  # the shared denominator register, author-reported


def main(circuit: Path, blend: float = typer.Option(...), out: Path | None = None, top: int = 15) -> None:
    trace = ToffoliTrace.from_lines(stream_lines(circuit))
    split = StageSplit(trace, trace.kernels(STAGE_GAP))
    counts = split.counts()
    excess = counts["reverse"]["toffolis"] - counts["forward"]["toffolis"]
    q, t = trace.num_qubits, len(trace.gate)
    before, acc1 = dqi_cost_at(q, t), dqi_cost_at(q + ACC1_QUBITS, t - excess)
    record = {
        "circuit": circuit.name,
        "toffolis": t,
        "num_qubits": q,
        "scan_rows": list(split.scan),
        "stages": counts,
        "reverse_excess": excess,
        "acc1_cost_factor_best_case": acc1 / before,
        "acc1_blend_gain_best_case": blend_gain(blend, acc1, before),
        "acc1_break_even_toffolis": dqi_qubit_break_even(t, q, ACC1_QUBITS),
        "shape_deltas": [
            {"shape": list(s), "forward": f, "reverse": r}
            for s, f, r in shape_deltas(trace.kernels(SHAPE_GAP), *split.scan, top)
        ],
    }
    text = json.dumps(record, indent=2)
    typer.echo(text)
    if out:
        out.write_text(text + "\n")


if __name__ == "__main__":
    typer.run(main)
