"""Parts-market ranking and leaderboard standing."""

import pytest
from quantum_compilation.frontier import Standing, ranked_parts


def _row(task: str, cost: str, sha12: str) -> dict[str, str]:
    return {"task": task, "local_task_score": cost, "sha12": sha12}


class TestRankedParts:
    def test_maps_chemistry_sorts_cheapest_first_and_skips_uncosted_rows(self):
        ranked = ranked_parts([
            _row("dqi", "3.1e11", "b"), _row("dqi", "3.0e11", "a"), _row("dqi", "", "x"),
            _row("chemistry", "2.4e8", "c"),
        ])
        assert [row["sha12"] for _, row in ranked["dqi"]] == ["a", "b"]
        assert [row["sha12"] for _, row in ranked["dfthcsos"]] == ["c"]
        assert ranked["invsqrt"] == []

    def test_an_unknown_task_label_raises_rather_than_dropping_its_parts(self):
        with pytest.raises(ValueError, match="unknown task"):
            ranked_parts([_row("femoco", "1", "y")])


class TestStanding:
    @pytest.mark.parametrize(("ours", "above", "tied"), [
        (34.5, 0, 0), (34.000004, 0, 1), (33.2, 2, 0), (33.0, 2, 2), (32.0, 4, 0),
    ])
    def test_scores_within_rounding_count_as_one_tie_block(self, ours, above, tied):
        standing = Standing([34.0, 33.5, 33.0, 33.0], ours)
        assert (standing.above, standing.tied) == (above, tied)
