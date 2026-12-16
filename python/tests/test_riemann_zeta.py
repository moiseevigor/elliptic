"""Riemann zeta, xi, theta and Hardy Z against encyclopedia values and reference libraries.

Sources of truth
----------------
Encyclopedia  DLMF ch. 25 (https://dlmf.nist.gov/25) closed forms; OEIS decimal
              expansions (A002117 Apery, A059750 zeta(1/2), A013663 zeta(5),
              A001620 Euler gamma, A058303 first zero, A013661 zeta(2));
              A. Odlyzko's table of the first 100 zeros (zeros1).
              Every typed constant is also checked against mpmath at 40 digits,
              so a typo fails loudly instead of loosening a test.
mpmath        mp.zeta / mp.siegelz / mp.siegeltheta / mp.zetazero / mp.grampoint
              at 40 digits, evaluated at the exact double inputs.
Arb (FLINT)   python-flint acb.zeta, rigorous ball arithmetic (skipped if absent).

Tolerances
----------
zeta, xi      relative 1e-13 for |Im s| <= 100; for larger |Im s| the phase
              s*log(n) carries an absolute error ~ eps*|s|*log|s|, so the
              bound is 2e-15*|s|*log|s| relative.
Z, theta      absolute 2e-15*t*log(t) + 1e-13 (phase-limited, see riemann.py).
"""
import math

import mpmath as mp
import numpy as np
import pytest

import elliptic
from elliptic import zeta, riemannXi, riemannSiegelTheta, hardyZ

mp.mp.dps = 40
EPS = np.finfo(float).eps


def _a(x):
    return np.asarray(x)


def _rel(got, ref):
    got, ref = complex(got), complex(ref)
    return abs(got - ref) / abs(ref)


def _tol_s(s):
    a = abs(complex(s))
    return max(1e-13, 4e-15 * a * math.log(a)) if a > 1 else 1e-13


def _tol_t(t):
    t = abs(t)
    return 1e-13 + (2e-15 * t * math.log(t) if t > 1 else 0.0)


def _xi_mp(s):
    s = mp.mpc(s)
    if s in (0, 1):
        return mp.mpf(0.5)
    return s * (s - 1) / 2 * mp.pi ** (-s / 2) * mp.gamma(s / 2) * mp.zeta(s)


# ---------------------------------------------------------------------------
# Encyclopedia constants (typed digits, each cross-checked with mpmath)
# ---------------------------------------------------------------------------
CONSTANTS = [
    # (s, value string, source)
    (2.0, "1.644934066848226436472415166646025189218949901206", "OEIS A013661, pi^2/6, DLMF 25.6.1"),
    (3.0, "1.202056903159594285399738161511449990764986292340", "OEIS A002117, Apery"),
    (5.0, "1.036927755143369926331365486457034168057080919501", "OEIS A013663"),
    (0.5, "-1.460354508809586812889499152515298012467229331012", "OEIS A059750"),
    (0.0, "-0.5", "DLMF 25.6.1"),
    (-1.0, "-0.083333333333333333333333333333333333333333333333", "DLMF 25.6.3, -B_2/2 = -1/12"),
]


@pytest.mark.parametrize("s,val,src", CONSTANTS, ids=[c[2] for c in CONSTANTS])
def test_encyclopedia_constants(s, val, src):
    ref = mp.mpf(val)
    assert abs(mp.zeta(s) - ref) < mp.mpf(10) ** -35, f"typed digits disagree with mpmath: {src}"
    got = float(zeta(_a(s)))
    assert abs(got - float(ref)) <= 2 * EPS * abs(float(ref)), src


@pytest.mark.parametrize("n", range(1, 31))
def test_even_positive_integers_bernoulli(n):
    """DLMF 25.6.2: zeta(2n) = (-1)^(n+1) B_2n (2 pi)^(2n) / (2 (2n)!)."""
    ref = (-1) ** (n + 1) * mp.bernoulli(2 * n) * (2 * mp.pi) ** (2 * n) / (2 * mp.factorial(2 * n))
    assert _rel(zeta(_a(2.0 * n)), ref) <= 4 * EPS


@pytest.mark.parametrize("n", list(range(1, 60)) + [99, 100, 101, 121, 151])
def test_negative_integers_bernoulli(n):
    """DLMF 25.6.3: zeta(-n) = -B_(n+1)/(n+1); zero for even n (trivial zeros)."""
    ref = -mp.bernoulli(n + 1) / (n + 1)
    got = float(zeta(_a(-float(n))))
    if n % 2 == 0:
        assert got == 0.0
    elif n < 100:
        assert got == float(ref)                       # tabulated rational, correctly rounded
    else:
        assert _rel(got, ref) <= _tol_s(-n)


def test_trivial_zeros_exact_and_complex_input():
    s = -2.0 * np.arange(1, 150)
    assert np.all(zeta(s) == 0.0)
    assert np.all(zeta(s + 0j) == 0)


def test_euler_gamma_laurent():
    """DLMF 25.2.4: zeta(s) - 1/(s-1) -> gamma (OEIS A001620) as s -> 1."""
    gamma = 0.5772156649015328606065120900824024310422
    assert abs(float(mp.euler) - gamma) < 1e-16
    for h in (1e-3, 1e-4, -1e-4, 1e-5):
        s = 1.0 + h
        ref = float(mp.zeta(s) - 1 / (mp.mpf(s) - 1))
        got = float(zeta(_a(s))) - 1.0 / ((1.0 + h) - 1.0)
        assert abs(got - ref) <= 4 * EPS / abs(h)
        assert abs(got - gamma) <= 0.08 * abs(h) + 4 * EPS / abs(h)   # gamma_1 = -0.0728...


def test_pole_and_limits():
    assert zeta(_a(1.0)) == math.inf
    assert zeta(_a(math.inf)) == 1.0
    assert math.isnan(float(zeta(_a(-math.inf))))
    assert math.isnan(float(zeta(_a(math.nan))))
    assert np.isnan(zeta(_a(complex(math.nan, 1.0))))
    for e in (1e-6, 1e-9, 1e-12, 1e-15):
        for s in (1 + e, 1 - e):
            assert _rel(zeta(_a(s)), mp.zeta(mp.mpf(s))) <= 1e-14
    assert float(zeta(_a(60.0))) == 1.0 + float(mp.zeta(60) - 1)


# ---------------------------------------------------------------------------
# Zeros: Odlyzko's table, mpmath.zetazero, Gram points, Lehmer pair
# ---------------------------------------------------------------------------
ODLYZKO = [
    "14.134725141734693790457251983562470270784257115699",
    "21.022039638771554992628479593896902777334340524903",
    "25.010857580145688763213790992562821818659549672558",
    "30.424876125859513210311897530584091320181560023715",
    "32.935061587739189690662368964074903488812715603517",
    "37.586178158825671257217763480705332821405597350831",
    "40.918719012147495187398126914633254395726165962777",
    "43.327073280914999519496122165406805782645668371837",
    "48.005150881167159727942472749427516041686844001144",
    "49.773832477672302181916784678563724057723178299677",
]


@pytest.mark.parametrize("k", range(1, 11))
def test_odlyzko_zeros(k):
    g = mp.mpf(ODLYZKO[k - 1])
    assert abs(mp.im(mp.zetazero(k)) - g) < mp.mpf(10) ** -30, "typed zero disagrees with mpmath"
    gd = float(g)
    dz = float(abs(mp.diff(mp.siegelz, g)))
    # Z, zeta and Xi vanish at the double nearest the zero, to rounding x slope
    assert abs(float(hardyZ(_a(gd)))) <= 64 * EPS * gd * dz + 1e-15
    assert abs(complex(zeta(_a(0.5 + 1j * gd)))) <= 64 * EPS * gd * dz + 1e-15
    xi = complex(riemannXi(_a(0.5 + 1j * gd)))
    xi_scale = float(abs(mp.diff(lambda t: _xi_mp(mp.mpf(0.5) + 1j * t), g)))
    assert abs(xi) <= 64 * EPS * gd * xi_scale + 1e-300
    # a sign change brackets every zero
    zl, zr = hardyZ(_a([gd - 1e-6, gd + 1e-6]))
    assert zl * zr < 0


def test_zero_count_below_1000():
    """N(1000) = 649 (mpmath.nzeros); counted as sign changes of Z on a fine grid."""
    t = np.linspace(1.0, 1000.0, 400_001)
    z = hardyZ(t)
    assert int(np.sum(np.sign(z[1:]) != np.sign(z[:-1]))) == int(mp.nzeros(1000)) == 649


def test_lehmer_pair_7005():
    """Lehmer's close pair near t = 7005.06/7005.10: Riemann-Siegel path resolves both."""
    pair = [float(mp.im(mp.zetazero(k))) for k in (6709, 6710)]
    assert 7005.0 < pair[0] < pair[1] < 7005.2 and pair[1] - pair[0] < 0.04
    probes = np.array([pair[0] - 0.01, 0.5 * (pair[0] + pair[1]), pair[1] + 0.01])
    got, ref = hardyZ(probes), [float(mp.siegelz(t)) for t in probes]
    assert np.all(np.sign(got) == np.sign(ref))
    assert got[0] * got[1] < 0 and got[1] * got[2] < 0


@pytest.mark.parametrize("n", [-1, 0, 1, 2, 10, 100, 1000])
def test_gram_points(n):
    g = float(mp.grampoint(n))
    assert abs(float(riemannSiegelTheta(_a(g))) - n * math.pi) <= _tol_t(g) + 4 * EPS * abs(n * math.pi)


# ---------------------------------------------------------------------------
# Xi exact values and symmetries
# ---------------------------------------------------------------------------
def test_xi_closed_forms():
    assert float(riemannXi(_a(0.0))) == 0.5 and float(riemannXi(_a(1.0))) == 0.5
    assert _rel(riemannXi(_a(2.0)), mp.pi / 6) <= 8 * EPS                  # 1/2*2*1*pi^-1*pi^2/6
    assert _rel(riemannXi(_a(4.0)), mp.pi ** 2 / 15) <= 8 * EPS            # 6*pi^-2*pi^4/90
    assert _rel(riemannXi(_a(0.5)), _xi_mp(0.5)) <= 4 * EPS                # Xi(0) = 0.4971207781...


S_GRID = [complex(a, b) for a in (-7.5, -2.0, -0.5, 0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 3.0, 9.0)
          for b in (0.0, 0.1, 1.0, 9.06472028365439, 14.0, 37.5, 99.0)]


def test_symmetries():
    s = np.array(S_GRID)
    s = s[s != 1]
    z = zeta(s)
    np.testing.assert_allclose(zeta(np.conj(s)), np.conj(z), rtol=1e-14, atol=0)
    x = riemannXi(s)
    np.testing.assert_allclose(riemannXi(1 - s), x, rtol=1e-12, atol=1e-300)
    np.testing.assert_allclose(riemannXi(np.conj(s)), np.conj(x), rtol=1e-14, atol=0)
    t = np.array([0.5, 7.0, 150.0, 2500.0, 1e5])
    np.testing.assert_array_equal(hardyZ(-t), hardyZ(t))
    np.testing.assert_array_equal(riemannSiegelTheta(-t), -riemannSiegelTheta(t))
    assert float(riemannSiegelTheta(_a(0.0))) == 0.0
    # |Z(t)| = |zeta(1/2 + it)| and Xi(t) real on the critical line
    tt = np.array([3.0, 17.5, 60.0, 400.0])
    np.testing.assert_allclose(np.abs(hardyZ(tt)), np.abs(zeta(0.5 + 1j * tt)), rtol=1e-12)
    assert np.all(np.abs(riemannXi(0.5 + 1j * tt).imag) <= 1e-14 * np.abs(riemannXi(0.5 + 1j * tt)))


def test_functional_equation():
    """DLMF 25.4.1, checked independently of the code path (mpmath Gamma)."""
    for s in [complex(-3.3, 2.0), complex(-0.2, 25.0), complex(-11.0, 0.5)]:
        lhs = complex(zeta(_a(s)))
        sm = mp.mpc(s)
        chi = complex(2 ** sm * mp.pi ** (sm - 1) * mp.sin(mp.pi * sm / 2) * mp.gamma(1 - sm))
        rhs = chi * complex(zeta(_a(1 - s)))
        assert _rel(lhs, rhs) <= 2 * _tol_s(s)


# ---------------------------------------------------------------------------
# Reference library sweeps at the exact double inputs
# ---------------------------------------------------------------------------
REAL_GRID = np.concatenate([
    np.linspace(-60.0, 60.0, 241) + 0.123,          # off the integers
    [-170.5, -100.25, -30.5, -1e-12, 1e-12, 0.999, 1.001, 1e3, 1e5],
])


def test_real_grid_mpmath():
    got = zeta(REAL_GRID)
    for s, g in zip(REAL_GRID, got):
        ref = mp.zeta(mp.mpf(float(s)))
        tol = 1e-13 if s > -20 else 1e-12            # |zeta| ~ Gamma(1-s) at very negative s
        assert _rel(g, ref) <= tol, s


COMPLEX_GRID = [complex(a, b)
                for a in (-20.0, -5.5, -1.0, -1e-9, 1e-9, 0.3, 0.5, 0.7, 1.0, 1.0 + 1e-9, 2.0, 10.0, 40.0)
                for b in (1e-12, 1e-3, 0.5, 3.0, 9.06472028365439, 18.13, 50.0, 100.0, 333.3, 1000.0, 4321.0)]


def test_complex_grid_mpmath():
    s = np.array(COMPLEX_GRID)
    got = zeta(s)
    for si, g in zip(s, got):
        ref = mp.zeta(mp.mpc(si.real, si.imag))
        assert _rel(g, ref) <= _tol_s(si) * (10 if si.real < -10 else 1), si


def test_xi_grid_mpmath():
    s = np.array([c for c in COMPLEX_GRID if abs(c.imag) <= 300])
    got = riemannXi(s)
    for si, g in zip(s, got):
        assert _rel(g, _xi_mp(mp.mpc(si.real, si.imag))) <= 1e-12, si


T_GRID = np.concatenate([
    [0.0, 1e-8, 0.5, 1.0, 6.29, 10.0, 17.8455995404, 50.0, 100.0, 777.7],
    [1999.9, 2000.0, 2000.1, 2500.0, 5000.5, 1e4, 3.3e4, 1e5, 1e6, 1e7],
])


def test_theta_mpmath():
    for t in T_GRID:
        assert abs(float(riemannSiegelTheta(_a(t))) - float(mp.siegeltheta(t))) <= _tol_t(t), t


def test_hardyZ_mpmath():
    got = hardyZ(T_GRID)
    for t, g in zip(T_GRID, got):
        ref = float(mp.siegelz(t))
        assert abs(g - ref) <= _tol_t(t) * (1 + abs(ref)), t


def test_hardyZ_random_sweep():
    rng = np.random.default_rng(20261216)
    t = np.concatenate([rng.uniform(0, 2000, 60), 10 ** rng.uniform(np.log10(2000), 6.5, 60)])
    got = hardyZ(t)
    for ti, g in zip(t, got):
        ref = float(mp.siegelz(ti))
        assert abs(g - ref) <= _tol_t(ti) * (1 + abs(ref)), ti



def test_arb_rigorous():
    """Rigorous balls from Arb (FLINT): zeta at the exact doubles."""
    flint = pytest.importorskip("flint")
    flint.ctx.prec = 200
    pts = [2.5, -7.25, 0.5 + 14.134725141734694j, 0.3 + 1000.0j, -4.0 + 30.0j, 1.0 + 1e-9j, 20.0 + 0.5j]
    for s in pts:
        sc = complex(s)
        ref = flint.acb(flint.arb(sc.real), flint.arb(sc.imag)).zeta()
        refc = complex(float(ref.real.mid()), float(ref.imag.mid()))
        assert float(ref.real.rad()) < 1e-40 and float(ref.imag.rad()) < 1e-40
        got = complex(zeta(_a(sc)))
        scale = max(abs(refc), 1e-15)
        assert abs(got - refc) / scale <= _tol_s(sc) or abs(got - refc) < 64 * EPS * abs(sc), s


# ---------------------------------------------------------------------------
# Array semantics and backends
# ---------------------------------------------------------------------------
def test_shapes_dtypes_and_empty():
    assert zeta(np.zeros((0,))).shape == (0,)
    assert hardyZ(np.zeros((0,))).shape == (0,)
    a = np.array([[2.0, 3.0], [-1.0, 0.5]])
    out = zeta(a)
    assert out.shape == (2, 2) and out.dtype == np.float64
    assert zeta(a + 0j).dtype == np.complex128
    assert zeta(np.array([2, 4])).dtype == np.float64       # integers are promoted
    assert np.isnan(hardyZ(_a([math.nan, math.inf]))).all()
    # float32 is promoted: the phase t*log(n) needs float64
    assert zeta(np.array([2.0], dtype=np.float32)).dtype == np.float64
    assert abs(float(hardyZ(np.array([1e6], dtype=np.float32))[0]) - float(mp.siegelz(1e6))) < 1e-8


@pytest.mark.parametrize("t", [1e10, 1e14, 1e18])
def test_theta_huge_heights(t):
    """Stirling powers of 1/w underflow instead of overflowing (finite up to 1e18 and beyond)."""
    assert _rel(riemannSiegelTheta(_a(t)), mp.siegeltheta(t)) <= 4 * EPS


def test_backends_agree_with_numpy(xp):
    def to_array(xp, x):
        if xp is np:
            return x
        if "torch" in str(xp):
            import torch
            return torch.from_numpy(x)
        return xp.asarray(x)
    s = np.array([2.0, -3.5, 0.5, 1.0 + 1e-6, 30.0, -21.0])
    c = np.array([0.5 + 14.13j, 2 - 3j, -4 + 50j, 0.7 + 300j])
    t = np.array([0.0, 14.13, 1500.0, 2500.0, 2e4])
    for f, x in [(zeta, s), (zeta, c), (riemannXi, c)]:
        np.testing.assert_allclose(np.asarray(f(to_array(xp, x))), f(x), rtol=1e-12, atol=1e-14)
    # critical-line functions are phase-limited; compare each backend with mpmath
    for f, ref in [(riemannSiegelTheta, mp.siegeltheta), (hardyZ, mp.siegelz)]:
        got = np.asarray(f(to_array(xp, t)))
        for ti, g in zip(t, got):
            r = float(ref(ti))
            assert abs(g - r) <= _tol_t(ti) * (1 + abs(r)), (f.__name__, ti)


def test_not_the_other_zetas():
    """elliptic.zeta is Riemann's; the Jacobi and Weierstrass zetas keep their own names."""
    assert elliptic.zeta is zeta
    assert elliptic.weierstrassZeta is not zeta
