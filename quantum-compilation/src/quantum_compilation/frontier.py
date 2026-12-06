"""The public parts market and the leaderboard, read from their downloaded CSVs."""

from __future__ import annotations

import csv
import io
import zipfile
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import ClassVar

from quantum_compilation.cost import TASKS

GOLD_RANK = 16  # the last gold-medal rank on the public leaderboard
MANIFEST_ALIAS = {"chemistry": "dfthcsos"}  # the parts manifest's name for a task, where it differs


def ranked_parts(rows: Iterable[Mapping[str, str]]) -> dict[str, list[tuple[float, Mapping[str, str]]]]:
    """Each task's manifest parts that state a numeric cost, cheapest first."""
    ranked: dict[str, list[tuple[float, Mapping[str, str]]]] = {task: [] for task in TASKS}
    for row in rows:
        task = MANIFEST_ALIAS.get(row["task"], row["task"])
        if task not in ranked:
            raise ValueError(f"manifest names an unknown task {row['task']!r}")
        try:
            ranked[task].append((float(row["local_task_score"]), row))
        except ValueError:
            continue
    for found in ranked.values():
        found.sort(key=lambda part: part[0])
    return ranked


def board_scores(leaderboard_zip: Path) -> list[float]:
    """Every team's public score, best first, from a downloaded leaderboard archive."""
    with zipfile.ZipFile(leaderboard_zip) as archive, archive.open(archive.namelist()[0]) as raw:
        rows = csv.DictReader(io.TextIOWrapper(raw, encoding="utf-8", newline=""))
        return sorted((float(row["Score"]) for row in rows), reverse=True)


@dataclass(frozen=True)
class Standing:
    """Where one score sits in a leaderboard snapshot, its tie block included."""

    # Leaderboard scores are published rounded, so an exact float comparison would split a
    # tie block; this is half of the last published digit.
    TOLERANCE: ClassVar[float] = 5e-6

    scores: list[float]
    score: float

    @property
    def teams(self) -> int:
        return len(self.scores)

    @property
    def above(self) -> int:
        return sum(1 for s in self.scores if s > self.score + self.TOLERANCE)

    @property
    def tied(self) -> int:
        return sum(1 for s in self.scores if abs(s - self.score) < self.TOLERANCE)

    @property
    def best(self) -> int:
        return self.above + 1

    @property
    def worst(self) -> int:
        return self.above + self.tied

    @property
    def leader(self) -> float:
        return self.scores[0]
