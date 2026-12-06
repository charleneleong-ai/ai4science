import pytest

from quantum_compilation.dqi_ir import CircuitColumns, Recomputation
from quantum_compilation.rewrite_reach import RewriteReach

# q0, q1 control a product computed twice into q2 and q4; q5 is reset first, so it is clean.
BASE = ["R q5", "CCX q0 q1 q2", "CX q2 q3", "CCX q1 q0 q4"]


def columns(lines: list[str]) -> CircuitColumns:
    return CircuitColumns.from_text("\n".join(lines))


class TestRecomputations:
    def test_unchanged_controls_pair_the_two_ccx(self) -> None:
        assert columns(BASE).recomputations() == [Recomputation(1, 3, (0, 1))]

    @pytest.mark.parametrize("write", ["X q0", "CX q3 q1", "SWAP q0 q6", "HMR q1 b0", "CSWAP q6 q0 q7"])
    def test_a_write_to_a_control_breaks_the_pair(self, write: str) -> None:
        assert columns([*BASE[:3], write, BASE[3]]).recomputations() == []

    @pytest.mark.parametrize(
        "ccx", ["CCX q0 q1 q4 if b3", "PUSH_CONDITION if b3\nCCX q0 q1 q4\nPOP_CONDITION"]
    )
    def test_conditioned_ccx_is_not_paired(self, ccx: str) -> None:
        assert columns([*BASE[:3], *ccx.split("\n")]).recomputations() == []


class TestHoldAssignment:
    def test_clean_idle_wire_holds_the_product(self) -> None:
        circuit = columns(BASE)
        assert circuit.hold_assignment(circuit.recomputations()) == {Recomputation(1, 3, (0, 1)): 5}

    @pytest.mark.parametrize(
        "lines",
        [["R q5", "X q5", *BASE[1:]], [*BASE[:3], "CX q0 q5", BASE[3]]],
        ids=["dirty-at-start", "touched-during"],
    )
    def test_dirty_or_busy_wire_holds_nothing(self, lines: list[str]) -> None:
        circuit = columns(lines)
        assert circuit.hold_assignment(circuit.recomputations()) == {}

    @pytest.mark.parametrize(
        ("name", "held"), [('"S0"', {}), ('"SCRATCH"', {Recomputation(3, 5, (0, 1)): 5})]
    )
    def test_only_syndrome_registers_are_never_spare(
        self, name: str, held: dict[Recomputation, int]
    ) -> None:
        circuit = columns(["APPEND_TO_REGISTER q5 r0", f"REGISTER r0 {name}", *BASE])
        assert circuit.hold_assignment(circuit.recomputations()) == held

    def test_back_to_back_holds_reuse_one_wire(self) -> None:
        lines = [*BASE, "CCX q6 q7 q8", "CX q8 q9", "CCX q6 q7 q10"]
        circuit = columns(lines)
        held = circuit.hold_assignment(circuit.recomputations())
        assert sorted(held.values()) == [5, 5]


def reach(lines: list[str]) -> RewriteReach:
    return RewriteReach.scan(lines)


class TestRewriteReach:
    @pytest.mark.parametrize(
        ("lines", "cancelling", "recomputed"),
        [
            (["CCX q0 q1 q2", "CCX q1 q0 q2"], 1, 0),
            (["CCX q0 q1 q2", "CX q2 q3", "CCX q1 q0 q2"], 0, 1),
            (["CCX q0 q1 q2", "X q0", "CCX q0 q1 q2"], 0, 0),
            (["CCZ q0 q1 q2", "CX q2 q3", "CCZ q2 q0 q1"], 1, 0),
            (["CCZ q0 q1 q2", "X q2", "CCZ q0 q1 q2"], 0, 0),
        ],
        ids=["adjacent-pair-cancels", "read-target-recomputes", "written-control-neither",
             "ccz-commutes-past-read", "ccz-blocked-by-write"],
    )
    def test_pairs(self, lines: list[str], cancelling: int, recomputed: int) -> None:
        found = reach(lines)
        assert (found.cancelling, found.recomputed) == (cancelling, recomputed)

    @pytest.mark.parametrize(
        ("after", "discarded"),
        [(["R q2"], 1), ([], 1), (["HMR q2 b0"], 0), (["CX q2 q3"], 0)],
        ids=["reset-unread", "never-touched", "measured-uncompute", "read"],
    )
    def test_discarded_target(self, after: list[str], discarded: int) -> None:
        assert reach(["CCX q0 q1 q2", *after]).discarded == discarded

    def test_output_register_target_is_not_discarded(self) -> None:
        assert reach(["APPEND_TO_REGISTER q2 r0", 'REGISTER r0 "Y"', "CCX q0 q1 q2"]).discarded == 0

    def test_conditioned_ccx_is_only_counted(self) -> None:
        found = reach(["CCX q0 q1 q2 if b3", "PUSH_CONDITION if b3", "CCX q0 q1 q2", "POP_CONDITION"])
        assert (found.toffolis, found.conditioned, found.toffoli_reach) == (2, 2, 0)

    def test_peak_live_frees_reset_wires_and_holds_syndrome(self) -> None:
        found = reach(["APPEND_TO_REGISTER q5 r0", 'REGISTER r0 "S0"', "X q0", "X q1", "R q0", "X q2"])
        assert (found.peak_live, found.num_qubits) == (3, 6)
