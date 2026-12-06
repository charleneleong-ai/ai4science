"""Whether a local-rewrite search (RL, MCTS, beam) could move a dqi part's score: its reach first.

    uv run python -I scripts/dqi_rewrite_reach.py <circuit.kmb> --blend 33.62311 [--out reach.json]

Streams the part once (`quantum_compilation.rewrite_reach`) and prices each pattern's best case
on the blend with `cost.dqi_cost_at` and `cost.blend_gain`: every Toffoli it reaches removed, and
Q cut to the peak of live wires. Beside them, the step one failed shot in `cost.DQI_SHOTS` costs;
a gain below that cannot be confirmed by a submission, since the board's draw can add it.
"""

from __future__ import annotations

import json
from pathlib import Path

import typer

from quantum_compilation.cost import blend_gain, dqi_cost_at
from quantum_compilation.rewrite_reach import RewriteReach, stream_lines


def main(circuit: Path, blend: float = typer.Option(...), out: Path | None = None) -> None:
    found = RewriteReach.scan(stream_lines(circuit))
    q, t = found.num_qubits, found.toffolis
    base = dqi_cost_at(q, t)
    cases = {  # (cost after, cost before)
        "toffoli": (dqi_cost_at(q, t - found.toffoli_reach), base),
        "qubits": (dqi_cost_at(found.peak_live, t), base),
        "lost_shot": (base, dqi_cost_at(q, t, failures=1)),
    }
    record = {
        "circuit": circuit.name,
        **found.counts(),
        "toffoli_reach": found.toffoli_reach,
        "blend": blend,
        **{f"blend_gain_{k}": blend_gain(blend, *pair) for k, pair in cases.items()},
    }
    text = json.dumps(record, indent=2)
    typer.echo(text)
    if out:
        out.write_text(text + "\n")


if __name__ == "__main__":
    typer.run(main)
