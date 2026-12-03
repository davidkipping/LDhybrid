"""Rational limb-darkening profiles: even powers of μ plus double poles,

    I(μ) = Σ_n c_n μ^{2n} + Σ_k d_k (μ² + ε_k)^-2,   ε_k > 0,

the class the hybrid laws belong to, and the pieces they are built from: the
pole shape Π_ε, the analytic pole ladder, and hybrid2's physical triangle.

    Π_ε(μ) = [(μ² + ε)^-2 − (1 + ε)^-2] / [ε^-2 − (1 + ε)^-2],

which falls from 1 at the limb (μ = 0) to 0 at the centre.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass(frozen=True)
class Law:
    """I(μ) = Σ_n c[n] μ^{2n} + Σ_k d[k] (μ² + eps[k])^-2."""
    c: np.ndarray = field(default_factory=lambda: np.array([1.0]))
    d: np.ndarray = field(default_factory=lambda: np.zeros(0))
    eps: np.ndarray = field(default_factory=lambda: np.zeros(0))

    def __post_init__(self):
        object.__setattr__(self, "c", np.atleast_1d(np.asarray(self.c, float)))
        object.__setattr__(self, "d", np.atleast_1d(np.asarray(self.d, float)))
        object.__setattr__(self, "eps", np.atleast_1d(np.asarray(self.eps, float)))
        if self.d.shape != self.eps.shape:
            raise ValueError("d and eps must have the same length")
        if np.any(self.eps <= 0):
            raise ValueError("pole offsets eps must be > 0")

    def __add__(self, other: "Law") -> "Law":
        n = max(self.c.size, other.c.size)
        c = np.zeros(n)
        c[: self.c.size] += self.c
        c[: other.c.size] += other.c
        u, inv = np.unique(np.concatenate([self.eps, other.eps]), return_inverse=True)
        d = np.bincount(inv, weights=np.concatenate([self.d, other.d]), minlength=u.size)
        return Law(c, d, u)

    def __mul__(self, s: float) -> "Law":
        return Law(self.c * s, self.d * s, self.eps)

    __rmul__ = __mul__

    def intensity(self, mu):
        m2 = np.asarray(mu, float) ** 2
        out = np.polynomial.polynomial.polyval(m2, self.c)
        for dk, ek in zip(self.d, self.eps):
            out = out + dk / (m2 + ek) ** 2
        return out

    def star_flux(self) -> float:
        """F★ = 2π ∫₀¹ I(μ) μ dμ (closed form)."""
        n = np.arange(self.c.size)
        poles = np.sum(self.d * (1.0 / self.eps - 1.0 / (1.0 + self.eps))) / 2.0
        return float(2.0 * np.pi * (np.sum(self.c / (2 * n + 2)) + poles))


def pole_shape(eps: float) -> Law:
    """Π_ε(μ): 1 at the limb, 0 at the centre."""
    N = eps ** -2 - (1.0 + eps) ** -2
    return Law([-(1.0 + eps) ** -2 / N], [1.0 / N], [eps])


def ladder(K: int, alpha_eff: float = 1.0) -> np.ndarray:
    """Analytic pole ladder ε_k = exp[(2π / √α_eff)(√(k + 1/2) − √K)],
    k = 0..K−1."""
    k = np.arange(K)
    return np.exp(2.0 * np.pi / np.sqrt(alpha_eff) * (np.sqrt(k + 0.5) - np.sqrt(K)))


def hybrid2_vertices(eps: float):
    """(V_c, V_ℓ) of hybrid2's exact physical triangle in (w1, w2) (the third
    vertex is the origin): the profiles with zero slope at the centre and at
    the limb, both with zero limb intensity. g0, g1 are the pole shape's
    slopes in ξ = μ² at the limb and the centre."""
    N = eps ** -2 - (1.0 + eps) ** -2
    g0 = 2.0 / (N * eps ** 3)
    g1 = 2.0 / (N * (1.0 + eps) ** 3)
    Vc = np.array([-g1 / (1.0 - g1), 1.0 / (1.0 - g1)])
    Vl = np.array([g0 / (g0 - 1.0), -1.0 / (g0 - 1.0)])
    return Vc, Vl
