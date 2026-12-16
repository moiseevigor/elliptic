"""Riemann zeta function and its critical-line companions.

    zeta(s)                 Riemann zeta, real or complex s (pole at s = 1)
    riemannXi(s)            xi(s) = s(s-1)/2 * pi^(-s/2) Gamma(s/2) zeta(s)
    riemannSiegelTheta(t)   theta(t) = Im log Gamma(1/4 + it/2) - (t/2) log pi
    hardyZ(t)               Z(t) = exp(i theta(t)) zeta(1/2 + it), real for real t

Methods
-------
zeta, Re s >= 0: Euler-Maclaurin summation (DLMF 25.2.9) with N terms,
    N >= (|s| + 2M)/pi and M = 28 Bernoulli corrections, so each correction
    is at most 1/4 of the previous one.  Cost O(|s|) per point.
zeta, Re s < 0: functional equation (DLMF 25.4.2)
    zeta(s) = 2^s pi^(s-1) sin(pi s/2) Gamma(1-s) zeta(1-s), in logarithms, so
    that large |Im s| does not overflow; trivial zeros are returned as exact 0.
hardyZ, |t| <= 2000: Re(exp(i theta) zeta(1/2+it)) by Euler-Maclaurin.
hardyZ, |t| > 2000: Riemann-Siegel formula with the corrections C0..C4
    (Gabcke 1979), cost O(sqrt t) per point.

Accuracy is limited by double precision of the phase: theta(t) and t*log(n)
are of size t*log(t), so the absolute error of Z(t) grows like eps*t*log t.
Everything is computed in float64 (float32 inputs are promoted): in float32
the phase t*log(n) is wrong by O(1) radians already at t ~ 1e6.
A batch picks one truncation length from its largest |s|, so the inputs must
be concrete arrays (no jax.jit tracing).
"""
from __future__ import annotations

import math
from fractions import Fraction

import numpy as np

from ._xputils import get_xp

_M = 28                       # Euler-Maclaurin Bernoulli corrections
_T_RS = 2000.0                # hardyZ: Riemann-Siegel above this |t|
_LOG_PI = math.log(math.pi)
_LOG_2 = math.log(2.0)
_HALF_LOG_2PI = 0.5 * math.log(2 * math.pi)


def _bernoulli_even(n):
    """B_2, B_4, ..., B_2n as exact fractions (Akiyama-Tanigawa)."""
    a, out = [], []
    for m in range(2 * n + 1):
        a.append(Fraction(1, m + 1))
        for j in range(m, 0, -1):
            a[j - 1] = j * (a[j - 1] - a[j])
        if m >= 2 and m % 2 == 0:
            out.append(a[0])
    return out


_B = _bernoulli_even(50)
_EM_COEF = [float(b / math.factorial(2 * k + 2)) for k, b in enumerate(_B[:_M])]       # B_2k/(2k)!
_NEG_ODD = [float(-b / (2 * k)) for k, b in enumerate(_B, 1)]   # zeta(1-2k) = -B_2k/(2k), DLMF 25.6.3
_STIRLING = [float(b / ((2 * k + 2) * (2 * k + 1))) for k, b in enumerate(_B[:12])]    # B_2k/(2k(2k-1))


def _cplx(xp, x):
    """x as a complex array of matching precision."""
    x = xp.asarray(x)
    if xp.isdtype(x.dtype, "complex floating"):
        return xp.astype(x, xp.complex128), True
    return xp.astype(x, xp.float64) + 0j, False


def _loggamma(xp, z):
    """Principal log Gamma(z) for Re z > 0 (continuous there): Stirling at z + 10."""
    w = z + 10.0
    acc = (w - 0.5) * xp.log(w) - w + _HALF_LOG_2PI
    iw = 1.0 / w
    iw2, ip = iw * iw, iw                                   # powers of 1/w: underflow, never overflow
    for c in _STIRLING:
        acc = acc + c * ip
        ip = ip * iw2
    for j in range(10):
        acc = acc - xp.log(z + float(j))
    return acc


def _zeta_em(xp, s, sm1):
    """Euler-Maclaurin zeta for Re s >= 1/2, s != 1; sm1 = s - 1 passed exactly."""
    smax = float(xp.max(xp.abs(s))) if math.prod(s.shape) else 0.0  # ponytail: one N per batch
    N = max(10, math.ceil((smax + 2 * _M) / math.pi))
    block = _block(s)
    acc = xp.zeros_like(s)
    for n0 in range(1, N, block):
        n = xp.asarray(np.arange(n0, min(n0 + block, N), dtype=np.float64), device=_device(xp, s))
        acc = acc + xp.sum(xp.exp(-s[..., None] * xp.log(n)), axis=-1)
    logN = math.log(N)
    nps = xp.exp(-s * logN)                                 # N^-s
    acc = acc + nps * N / sm1 + 0.5 * nps
    term = nps * s / N                                      # (s)_1 N^(-s-1)
    for k, c in enumerate(_EM_COEF):
        acc = acc + c * term
        term = term * (s + (2 * k + 1)) * (s + (2 * k + 2)) / (N * N)
    return acc


_BLOCK_ELEMS = 1 << 24          # ~256 MiB of complex128 per len(x) x block temporary


def _block(x):
    """Terms per inner step, so len(x) * block stays bounded for any batch size."""
    return max(4, min(1024, _BLOCK_ELEMS // max(1, math.prod(x.shape))))


def _device(xp, x):
    return getattr(x, "device", None)


def _logsin_half_pi(xp, s):
    """log sin(pi s / 2) for Im s >= 0 without overflow; sigma reduced mod 4 exactly."""
    sr = xp.real(s)
    sr = sr - 4.0 * xp.round(sr / 4.0)
    w = (math.pi / 2) * (sr + 1j * xp.imag(s))
    small = xp.imag(w) < 20.0                               # sin(w) cannot overflow
    w_s = xp.where(small, w, xp.zeros_like(w) + 1.0)
    w_l = xp.where(small, xp.zeros_like(w) + 20j, w)        # exp(2iw) tiny: no cancellation
    return xp.where(small, xp.log(xp.sin(w_s)), -1j * w_l + xp.log((xp.exp(2j * w_l) - 1.0) / 2j))


def trivial_mask(xp, s):
    """s = -2, -4, ... (trivial zeros)."""
    sig = xp.real(s)
    return (xp.imag(s) == 0) & (sig < 0) & (xp.remainder(sig, 2.0) == 0)


_LANCZOS = [0.99999999999980993, 676.5203681218851, -1259.1392167224028,
            771.32342877765313, -176.61502916214059, 12.507343278686905,
            -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7]


def _gamma_lanczos(xp, z):
    """Gamma(z) for Re z >= 1/2 (Lanczos g = 7, n = 9); t^(z-1/2) split to delay overflow."""
    z = z - 1.0
    x = _LANCZOS[0] + 0 * z
    for i in range(1, 9):
        x = x + _LANCZOS[i] / (z + float(i))
    t = z + 7.5
    h = xp.exp(0.5 * (z + 0.5) * xp.log(t))
    return math.sqrt(2 * math.pi) * h * (h * xp.exp(-t)) * x


def _zeta_complex(xp, s):
    dev = _device(xp, s)
    finite = xp.isfinite(s)
    plus_inf = (xp.real(s) == math.inf) & (xp.imag(s) == 0)
    s = xp.where(finite, s, xp.asarray(2.0 + 0j, device=dev))
    # zeta(conj s) = conj zeta(s): work in the upper half plane
    neg_t = xp.imag(s) < 0
    s = xp.where(neg_t, xp.conj(s), s)
    sig = xp.real(s)
    refl = sig < 0.5
    se = xp.where(refl, 1.0 - s, s)
    pole = s == 1.0
    origin = s == 0.0
    two = xp.asarray(2.0 + 0j, device=dev)
    se_safe = xp.where(pole | origin, two, se)
    sm1 = xp.where(pole | origin, xp.ones_like(s), xp.where(refl, -s, s - 1.0))   # exact se - 1
    z = _zeta_em(xp, se_safe, sm1)
    # functional equation for Re s < 1/2 (se = 1 - s, Re se > 1/2)
    s_r = xp.where(refl & ~origin & ~trivial_mask(xp, s), s, xp.asarray(-1.0 + 0j, device=dev))
    # chi(s) = 2^s pi^(s-1) sin(pi s/2) Gamma(1-s): direct products where they
    # cannot overflow (a few ulp), logarithms elsewhere (large |Im s|, s << 0)
    direct = (xp.abs(xp.imag(s_r)) <= 5.0) & (xp.real(s_r) >= -10.0)
    s_d = xp.where(direct, s_r, xp.asarray(-1.0 + 0j, device=dev))
    sr = xp.real(s_d) - 4.0 * xp.round(xp.real(s_d) / 4.0)
    chi_d = (xp.exp(s_d * _LOG_2) * xp.exp((s_d - 1.0) * _LOG_PI)
             * xp.sin((math.pi / 2) * (sr + 1j * xp.imag(s_d))) * _gamma_lanczos(xp, 1.0 - s_d))
    L = (s_r * _LOG_2 + (s_r - 1.0) * _LOG_PI
         + _loggamma(xp, 1.0 - s_r) + _logsin_half_pi(xp, s_r))
    chi = xp.where(direct, chi_d, xp.exp(L))
    z = xp.where(refl, chi * z, z)
    trivial = trivial_mask(xp, s)
    z = xp.where(trivial, xp.zeros_like(z), z)
    # negative odd integers: exact rationals -B_2k/(2k), correctly rounded
    sig_r = xp.real(s)
    odd = (xp.imag(s) == 0) & (sig_r < 0) & (sig_r >= 1.0 - 2 * len(_NEG_ODD)) & (xp.remainder(sig_r, 2.0) == 1.0)
    k = xp.astype(xp.where(odd, (1.0 - sig_r) / 2.0 - 1.0, xp.zeros_like(sig_r)), xp.int64)
    table = xp.asarray(np.asarray(_NEG_ODD), device=dev)
    exact = xp.reshape(xp.take(table, xp.reshape(k, (-1,))), k.shape)
    z = xp.where(odd, exact + 0j, z)
    z = xp.where(pole, xp.asarray(complex(math.inf, 0.0), device=dev), z)
    z = xp.where(origin, xp.asarray(-0.5 + 0j, device=dev), z)             # 0 * inf limit
    z = xp.where(neg_t, xp.conj(z), z)
    z = xp.where(finite, z, xp.zeros_like(z) + math.nan)                    # NaN, -inf -> NaN
    return xp.where(plus_inf, xp.asarray(1.0 + 0j, device=dev), z)


def zeta(s):
    """Riemann zeta function zeta(s).

    Real input gives a real result, complex input a complex result.
    zeta(1) = +inf.  Same array type and device as the input.

    >>> round(float(zeta(2.0)), 12)
    1.644934066848
    """
    xp = get_xp(s)
    sc, was_complex = _cplx(xp, s)
    z = _zeta_complex(xp, sc)
    return z if was_complex else xp.real(z)


def riemannXi(s):
    """Riemann xi(s) = s(s-1)/2 pi^(-s/2) Gamma(s/2) zeta(s); entire, xi(s) = xi(1-s).

    On the critical line xi(1/2 + it) = Xi(t) is real and vanishes exactly
    at the non-trivial zeros of zeta.
    """
    xp = get_xp(s)
    sc, was_complex = _cplx(xp, s)
    neg_t = xp.imag(sc) < 0
    sc = xp.where(neg_t, xp.conj(sc), sc)
    on_line = xp.real(sc) == 0.5
    sc = xp.where(xp.real(sc) < 0.5, 1.0 - sc, sc)          # xi(s) = xi(1-s)
    dev = _device(xp, sc)
    one = sc == 1.0
    ss = xp.where(one, xp.asarray(2.0 + 0j, device=dev), sc)
    # pi^(-s/2) Gamma(s/2): direct Lanczos for small |s| (a few ulp), logs elsewhere
    direct = (xp.abs(xp.imag(ss)) <= 10.0) & (xp.real(ss) <= 20.0)
    sd = xp.where(direct, ss, xp.asarray(2.0 + 0j, device=dev))
    g_d = xp.exp(-0.5 * sd * _LOG_PI) * _gamma_lanczos(xp, 0.5 * sd + 1.0) / (0.5 * sd)
    g_l = xp.exp(-0.5 * ss * _LOG_PI + _loggamma(xp, 0.5 * ss))
    x = 0.5 * ss * (ss - 1.0) * xp.where(direct, g_d, g_l) * _zeta_complex(xp, ss)
    x = xp.where(one, xp.full_like(x, 0.5), x)
    x = xp.where(on_line, xp.real(x) + 0j, x)               # Xi(t) is real
    x = xp.where(neg_t, xp.conj(x), x)
    return x if was_complex else xp.real(x)


def riemannSiegelTheta(t):
    """Riemann-Siegel theta(t) = arg Gamma(1/4 + it/2) - (t/2) log pi, continuous, odd in t."""
    xp = get_xp(t)
    t = xp.astype(xp.asarray(t), xp.float64)
    return xp.imag(_loggamma(xp, 0.25 + 0.5j * t)) - 0.5 * _LOG_PI * t


# --- Riemann-Siegel corrections ----------------------------------------------
# Psi(p) = cos(2 pi (p^2 - p - 1/16)) / cos(2 pi p), entire.  Taylor
# coefficients in z = p - 1/2 by a Cauchy integral (FFT) on |z| = 1, where
# Psi = -cos(2 pi z^2 - 5 pi / 8) / cos(2 pi z) has no removable points.
def _psi_taylor(n=48, npts=256, r=1.0):
    z = r * np.exp(2j * np.pi * np.arange(npts) / npts)
    f = -np.cos(2 * np.pi * z * z - 5 * np.pi / 8) / np.cos(2 * np.pi * z)
    c = np.fft.fft(f) / npts
    return (c[:n] / r ** np.arange(n)).real


def _deriv(c, k):
    """Taylor coefficients of the k-th derivative."""
    for _ in range(k):
        c = c[1:] * np.arange(1, len(c))
    return c


def _rs_polys():
    c = _psi_taylor()
    pi2 = math.pi ** 2
    terms = [
        [(1.0, 0)],
        [(-1 / (96 * pi2), 3)],
        [(1 / (64 * pi2), 2), (1 / (18432 * pi2 ** 2), 6)],
        [(-1 / (64 * pi2), 1), (-1 / (3840 * pi2 ** 2), 5), (-1 / (5308416 * pi2 ** 3), 9)],
        [(1 / (128 * pi2), 0), (19 / (24576 * pi2 ** 2), 4), (11 / (5898240 * pi2 ** 3), 8),
         (1 / (2038431744 * pi2 ** 4), 12)],
    ]
    polys = []
    for combo in terms:
        p = np.zeros(len(c))
        for w, k in combo:
            d = _deriv(c, k)
            p[:len(d)] += w * d
        polys.append(np.trim_zeros(p, "b").tolist())
    return polys


_RS_POLYS = _rs_polys()


def _horner(coefs, z):
    acc = coefs[-1] + 0 * z
    for c in reversed(coefs[:-1]):
        acc = acc * z + c
    return acc


def _hardyZ_rs(xp, t):
    """Riemann-Siegel Z(t), t >= 2000 (t > 0)."""
    a = xp.sqrt(t / (2 * math.pi))
    N = xp.floor(a)
    th = riemannSiegelTheta(t)
    acc = xp.zeros_like(t)
    if not math.prod(t.shape):
        return t
    nmax = int(xp.max(N))
    block = _block(t)
    dev = _device(xp, t)
    for n0 in range(1, nmax + 1, block):
        n = xp.asarray(np.arange(n0, min(n0 + block, nmax + 1), dtype=np.float64), device=dev)
        terms = xp.cos(th[..., None] - t[..., None] * xp.log(n)) / xp.sqrt(n)
        acc = acc + xp.sum(xp.where(n <= N[..., None], terms, xp.zeros_like(terms)), axis=-1)
    z = (a - N) - 0.5
    ia = 1.0 / a                                            # (t/2pi)^(-1/2)
    corr, w = xp.zeros_like(t), xp.ones_like(t)
    for poly in _RS_POLYS:
        corr = corr + w * _horner(poly, z)
        w = w * ia
    sign = 1.0 - 2.0 * xp.remainder(N - 1.0, 2.0)
    return 2.0 * acc + sign * xp.sqrt(ia) * corr


def hardyZ(t):
    """Hardy Z(t) = exp(i theta(t)) zeta(1/2 + it); real, even, |Z(t)| = |zeta(1/2+it)|.

    Its sign changes are the zeros of zeta on the critical line.
    """
    xp = get_xp(t)
    t = xp.astype(xp.asarray(t), xp.float64)
    bad = ~xp.isfinite(t)
    at = xp.where(bad, xp.zeros_like(t), xp.abs(t))
    big = at > _T_RS
    t_small = xp.where(big, xp.zeros_like(at), at)          # masked inputs keep N small
    t_big = xp.where(big, at, xp.full_like(at, _T_RS + 1.0))
    zs = xp.real(xp.exp(1j * riemannSiegelTheta(t_small)) * _zeta_complex(xp, 0.5 + 1j * t_small))
    zb = _hardyZ_rs(xp, t_big)
    out = xp.where(big, zb, zs)
    return xp.where(bad, t * math.nan, out)
