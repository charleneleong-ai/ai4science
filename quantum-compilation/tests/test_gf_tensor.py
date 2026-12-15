"""Field-multiplication tensors and the rank decompositions the flip-graph search hands back."""

import numpy as np
import pytest
from quantum_compilation.gf_tensor import GF4_MUL, ExtensionField, Scheme, is_field_multiplication

# GF(4) = GF(2)[x]/(x^2+x+1) by three products: a0b0, a1b1, (a0+a1)(b0+b1) (Karatsuba).
KARATSUBA = Scheme(1, np.array([[1, 0], [0, 1], [1, 1]], dtype=np.uint8),
                   np.array([[1, 0], [0, 1], [1, 1]], dtype=np.uint8),
                   np.array([[1, 1], [1, 0], [0, 1]], dtype=np.uint8))


@pytest.fixture(scope="module", params=[(1, 12), (2, 6), (2, 3)])
def field(request) -> ExtensionField:
    return ExtensionField(*request.param)


def test_gf4_is_a_field():
    nonzero = GF4_MUL[1:, 1:]
    assert all(1 in row for row in nonzero)  # every nonzero element has an inverse
    assert GF4_MUL[2, 2] == 3  # ω² = ω + 1


def test_the_tensor_contracts_to_field_multiplication(field):
    rng = np.random.default_rng(0)
    t, q = field.tensor(), 2**field.m
    for a, b in rng.integers(0, q, (20, 2, field.n), dtype=np.uint8):
        weights = GF4_MUL[a[:, None, None], b[None, :, None]]
        contracted = np.bitwise_xor.reduce(GF4_MUL[weights, t].reshape(-1, field.n))
        assert (contracted == field.multiply(a, b)).all()


def test_the_modulus_leaves_no_zero_divisors():
    small = ExtensionField(2, 2)  # 16 elements: brute-force every product
    elements = [np.array(e, dtype=np.uint8) for e in np.ndindex(4, 4)][1:]
    assert all(small.multiply(a, b).any() for a in elements for b in elements)


def test_schoolbook_reproduces_the_tensor(field):
    scheme = field.schoolbook()
    assert scheme.rank == field.n**2
    assert (scheme.tensor() == field.tensor()).all()


def test_karatsuba_has_rank_three_and_a_broken_term_fails():
    target = ExtensionField(1, 2).tensor()
    assert (KARATSUBA.tensor() == target).all()
    broken = Scheme(1, KARATSUBA.u, KARATSUBA.v, KARATSUBA.w ^ np.eye(3, 2, dtype=np.uint8))
    assert (broken.tensor() != target).any()


def test_schemes_survive_the_shared_text_format(tmp_path, field):
    path = tmp_path / "scheme.txt"
    field.schoolbook().to_file(path)
    scheme, back = field.schoolbook(), Scheme.from_file(path)
    assert back.m == scheme.m
    assert all((getattr(back, f) == getattr(scheme, f)).all() for f in "uvw")


class TestBasisFreeCheck:
    """Schemes in a tower basis are checked by the field axioms, not against the polynomial basis."""

    def test_field_tensors_pass_and_a_ring_with_zero_divisors_fails(self, field):
        assert is_field_multiplication(field.tensor(), field.m)
        dual_numbers = np.zeros((2, 2, 2), dtype=np.uint8)  # GF(2)[x]/(x^2): x·x = 0
        dual_numbers[0, 0, 0] = dual_numbers[0, 1, 1] = dual_numbers[1, 0, 1] = 1
        assert not is_field_multiplication(dual_numbers, 1)

    def test_karatsuba_over_karatsuba_reaches_the_optimal_nine_for_gf16(self):
        scheme = ExtensionField(1, 2).karatsuba_square(KARATSUBA)
        assert scheme.rank == 9  # µ2(4) = 9, proven optimal
        assert is_field_multiplication(scheme.tensor(), 1)

    def test_a_tower_over_gf64_is_gf4096_at_three_times_the_inner_rank(self):
        inner_field = ExtensionField(2, 3)
        scheme = inner_field.karatsuba_square(inner_field.schoolbook())
        assert (scheme.rank, scheme.n) == (27, 6)
        assert is_field_multiplication(scheme.tensor(), 2)

    @pytest.mark.parametrize("n", [2, 3])
    def test_splitting_gf4_coordinates_keeps_the_field_and_the_toffoli_count(self, n):
        scheme = ExtensionField(2, n).schoolbook()
        binary = scheme.over_gf2()
        assert (binary.m, binary.n, binary.rank) == (1, 2 * n, 3 * n * n)
        assert binary.toffolis == scheme.toffolis
        assert is_field_multiplication(binary.tensor(), 1)
