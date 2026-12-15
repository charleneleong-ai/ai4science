"""Multiplication in GF(2^(m·n)) as a bilinear map over GF(2^m), and rank decompositions of it.

A rank-r decomposition is r triples (u, v, w) with a·b = Σ (u·a)(v·b) w, so it costs r base-field
products: r Toffolis over GF(2), or r × 3 Toffolis over GF(4). Elements of GF(4) are 0, 1, ω and
ω² = ω + 1, encoded 0, 1, 2, 3 so that addition is XOR. The shared text format, also read and
written by scripts/gf_flipgraph.c, is a header `m n r` then one line `u v w` per term, each vector
a string of n digits.
"""

from __future__ import annotations

import itertools
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import numpy as np

GF4_MUL = np.array([[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]], dtype=np.uint8)
GF4_INV = np.array([0, 1, 3, 2], dtype=np.uint8)


def gf4_rank(matrix: np.ndarray) -> int:
    """Rank over GF(4), so also over GF(2) for 0/1 entries."""
    a, rank = matrix.copy(), 0
    for col in range(a.shape[1]):
        pivot = next((r for r in range(rank, len(a)) if a[r, col]), None)
        if pivot is None:
            continue
        a[[rank, pivot]] = a[[pivot, rank]]
        a[rank] = GF4_MUL[GF4_INV[a[rank, col]], a[rank]]
        for r in range(len(a)):
            if r != rank and a[r, col]:
                a[r] ^= GF4_MUL[a[r, col], a[rank]]
        rank += 1
    return rank


def contract(t: np.ndarray, a: np.ndarray) -> np.ndarray:
    """`t` with its first index contracted against `a`: the matrix of b ↦ a·b."""
    return np.bitwise_xor.reduce(GF4_MUL[a[:, None, None], t], axis=0)


def is_field_multiplication(t: np.ndarray, m: int) -> bool:
    """Whether `t` multiplies a commutative, associative GF(2^m)-algebra with no zero divisors: a
    finite field, so multiplication in GF(2^(m·n)) in some basis, which a CNOT-only map converts."""
    n = len(t)
    if not (t == t.transpose(1, 0, 2)).all():
        return False
    for i, j, k in itertools.product(range(n), repeat=3):
        ij_k = contract(t, t[i, j])[k]  # (e_i e_j) e_k
        i_jk = np.bitwise_xor.reduce(GF4_MUL[t[j, k][:, None], t[i]], axis=0)  # e_i (e_j e_k)
        if (ij_k != i_jk).any():
            return False
    elements = itertools.product(range(2**m), repeat=n)
    next(elements)  # skip zero
    return all(gf4_rank(contract(t, np.array(a, dtype=np.uint8))) == n for a in elements)


@dataclass(frozen=True)
class Scheme:
    m: int
    u: np.ndarray  # (r, n) coefficients of the left linear forms
    v: np.ndarray  # (r, n) right linear forms
    w: np.ndarray  # (r, n) where each product lands

    @property
    def rank(self) -> int:
        return len(self.u)

    @property
    def n(self) -> int:
        return self.u.shape[1]

    @property
    def toffolis(self) -> int:
        """One per term over GF(2); three over GF(4), each GF(4) product being a 2-term Karatsuba."""
        return self.rank * (1 if self.m == 1 else 3)

    def tensor(self) -> np.ndarray:
        products = GF4_MUL[self.u[:, :, None], self.v[:, None, :]]
        terms = GF4_MUL[products[..., None], self.w[:, None, None, :]]
        return np.bitwise_xor.reduce(terms, axis=0)

    def over_gf2(self) -> Scheme:
        """The same multiplication over GF(2), each GF(4) coordinate split into its 1 and ω bits:
        x·y = (x0·y0 + x1·y1) + (x0·y0 + (x0 + x1)(y0 + y1))·ω, so each term becomes three, landing
        on ω² = 1 + ω, 1 and ω times its output."""
        if self.m == 1:
            return self

        def forms(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:  # the 1 and ω parts of x·a
            xw = GF4_MUL[x, 2]  # a_k = a_k0 + a_k1·ω, so a_k1 is weighted by x_k·ω
            return np.hstack([x & 1, xw & 1]), np.hstack([x >> 1, xw >> 1])

        (u0, u1), (v0, v1) = forms(self.u), forms(self.v)
        u, v = np.vstack([u0, u1, u0 ^ u1]), np.vstack([v0, v1, v0 ^ v1])
        outputs = [GF4_MUL[c, self.w] for c in (3, 1, 2)]  # coordinate k's 1 bit at k, its ω bit at n + k
        w = np.vstack([np.hstack([x & 1, x >> 1]) for x in outputs])
        return Scheme(1, u, v, w)

    def to_file(self, path: Path) -> None:
        rows = (" ".join("".join(map(str, vec)) for vec in term) for term in zip(self.u, self.v, self.w))
        path.write_text(f"{self.m} {self.n} {self.rank}\n" + "\n".join(rows) + "\n")

    @classmethod
    def from_file(cls, path: Path) -> Scheme:
        header, *rows = path.read_text().splitlines()
        m = int(header.split()[0])
        digits = np.array([[[int(c) for c in vec] for vec in row.split()] for row in rows], dtype=np.uint8)
        return cls(m, digits[:, 0], digits[:, 1], digits[:, 2])


class ExtensionField:
    """GF(2^m)[x] / f for the first monic irreducible f of degree n, in lexicographic order."""

    def __init__(self, m: int, n: int) -> None:
        self.m, self.n = m, n
        self.modulus = next(f for f in self.monic(n) if self.irreducible(f))

    def monic(self, degree: int) -> Iterator[np.ndarray]:
        q = 2**self.m
        return (np.array([*low, 1], dtype=np.uint8) for low in itertools.product(range(q), repeat=degree))

    @staticmethod
    def remainder(a: np.ndarray, divisor: np.ndarray) -> np.ndarray:
        """`a mod divisor` for a monic divisor."""
        a, d = a.copy(), len(divisor) - 1
        for top in range(len(a) - 1, d - 1, -1):
            a[top - d:top + 1] ^= GF4_MUL[a[top], divisor]
        return a[:d]

    def irreducible(self, f: np.ndarray) -> bool:
        degree = len(f) - 1
        return all(self.remainder(f, g).any() for k in range(1, degree // 2 + 1) for g in self.monic(k))

    def multiply(self, a: np.ndarray, b: np.ndarray) -> np.ndarray:
        product = np.zeros(2 * self.n - 1, dtype=np.uint8)
        for i, coefficient in enumerate(a):
            product[i:i + self.n] ^= GF4_MUL[coefficient, b]
        return self.remainder(product, self.modulus)

    def tensor(self) -> np.ndarray:
        """`T[i, j, k]`: the x^k coefficient of x^i · x^j."""
        basis = np.eye(self.n, dtype=np.uint8)
        return np.array([[self.multiply(a, b) for b in basis] for a in basis])

    def karatsuba_square(self, inner: Scheme) -> Scheme:
        """A scheme for K[y]/(y² + y + c) from one for this field K, of rank 3 × inner's: Karatsuba's
        P0 = a0·b0, P1 = a1·b1, P2 = (a0 + a1)(b0 + b1), then a·b = (P0 + c·P1) + (P0 + P2)·y."""
        elements = [np.array(e, dtype=np.uint8) for e in itertools.product(range(2**self.m), repeat=self.n)]

        def has_root(c: np.ndarray) -> bool:
            return any(not (self.multiply(y, y) ^ y ^ c).any() for y in elements)

        c = next(c for c in elements[1:] if not has_root(c))
        times_c = np.array([self.multiply(c, e) for e in np.eye(self.n, dtype=np.uint8)])
        cw = np.bitwise_xor.reduce(GF4_MUL[inner.w[:, :, None], times_c[None]], axis=1)
        u, v, w, zero = inner.u, inner.v, inner.w, np.zeros_like(inner.u)
        halves = [  # (left form, right form, output) per Karatsuba product, as (low, high) halves
            ((u, zero), (v, zero), (w, w)),
            ((zero, u), (zero, v), (cw, zero)),
            ((u, u), (v, v), (zero, w)),
        ]
        u2, v2, w2 = (np.vstack([np.hstack(term[f]) for term in halves]) for f in range(3))
        return Scheme(self.m, u2, v2, w2)

    def schoolbook(self) -> Scheme:
        n, eye = self.n, np.eye(self.n, dtype=np.uint8)
        return Scheme(self.m, np.repeat(eye, n, 0), np.tile(eye, (n, 1)), self.tensor().reshape(-1, n))
