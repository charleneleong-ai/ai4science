"""Where the public parts market and the leaderboard stand, before choosing a submission.

    uv run python -I scripts/parts_frontier.py parts <manifest.csv> [--top 6]
    uv run python -I scripts/parts_frontier.py board <leaderboard.zip> [--score 33.62297]

`parts` ranks each task's parts in a `vqcc-apache-public-circuits` manifest by their author's
own default-salt cost and prints the blend of the cheapest part per task; a cluster of board
scores at that blend means the market, not a new method, moved the board. `board` prints the
score at fixed ranks of a downloaded public leaderboard and where `--score` would land. Both
files are untrusted downloads, only parsed as CSV (`quantum_compilation.frontier`).
"""

from __future__ import annotations

import csv
from pathlib import Path

import typer

from quantum_compilation.cost import DEFAULT_CALIBRATION, score, task_ratio
from quantum_compilation.frontier import GOLD_RANK, Standing, board_scores, ranked_parts

RANKS = (1, GOLD_RANK, 50, 100, 200, 400, 800)

app = typer.Typer(add_completion=False)


@app.command()
def parts(manifest: Path, top: int = 6) -> None:
    with manifest.open(encoding="utf-8", newline="") as fh:
        ranked = ranked_parts(csv.DictReader(fh))
    for task, found in ranked.items():
        typer.echo(f"== {task}: {len(found)} costed parts")
        for cost, row in found[:top]:
            typer.echo(f"  {cost:.7g}  ratio {task_ratio(task, cost, DEFAULT_CALIBRATION):.4f}  "
                       f"{row['sha12']}  {row['licence']}  {row['author']}  {row['release_date']}")
    if all(ranked.values()):
        cheapest = {task: found[0][0] for task, found in ranked.items()}
        typer.echo(f"cheapest part per task blends to {score(cheapest, DEFAULT_CALIBRATION):.5f}")


@app.command()
def board(leaderboard: Path, ours: float = typer.Option(None, "--score")) -> None:
    scores = board_scores(leaderboard)
    typer.echo(f"{len(scores)} teams; " + ", ".join(
        f"rank {r}: {scores[r - 1]:.5f}" for r in RANKS if r <= len(scores)))
    if ours is not None:
        standing = Standing(scores, ours)  # a new entry lands behind its whole tie block
        typer.echo(f"{ours:.5f} would rank {standing.worst + 1} (tied with {standing.tied})")


if __name__ == "__main__":
    app()
