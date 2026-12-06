"""Whether a local-rewrite search (RL, MCTS, beam) could move a dqi part's score: its reach first.

    uv run python -I scripts/dqi_rewrite_reach.py <circuit.kmb> --blend 33.62311 [--out reach.json]

Streams the part once (`quantum_compilation.rewrite_reach`) and prices each pattern's best case
on the blend with `cost.dqi_cost` and `cost.blend_factor`: every Toffoli it reaches removed, and
Q cut to the peak of live wires. Beside them, the step one failed shot in `SHOTS` costs; a gain
below that cannot be confirmed by a submission, since the board's draw can add it.
"""

from __future__ import annotations

import json
from pathlib import Path

import typer

from quantum_compilation.cost import blend_factor, clopper_pearson_upper_bound, dqi_cost
from quantum_compilation.rewrite_reach import RewriteReach, stream_lines

SHOTS = 102_400  # the dqi verifier's shot count


def main(circuit: Path, blend: float = typer.Option(...), out: Path | None = None) -> None:
    found = RewriteReach.scan(stream_lines(circuit))
    q, t, clean = found.num_qubits, found.toffolis, clopper_pearson_upper_bound(0, SHOTS)
    base = dqi_cost(q, t, clean)
    cases = {  # (cost after, cost before)
        "toffoli": (dqi_cost(q, t - found.toffoli_reach, clean), base),
        "qubits": (dqi_cost(found.peak_live, t, clean), base),
        "lost_shot": (base, dqi_cost(q, t, clopper_pearson_upper_bound(1, SHOTS))),
    }
    record = {
        "circuit": circuit.name,
        **found.counts(),
        "toffoli_reach": found.toffoli_reach,
        "blend": blend,
        **{f"blend_gain_{k}": blend * (blend_factor(*pair) - 1) for k, pair in cases.items()},
    }
    text = json.dumps(record, indent=2)
    typer.echo(text)
    if out:
        out.write_text(text + "\n")


if __name__ == "__main__":
    typer.run(main)
