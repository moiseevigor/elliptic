"""Riemann zeta on CPU/GPU with elliptic: validation against mpmath, throughput, zero counting.

    python examples/riemann_zeta_gpu.py [cpu|cuda] [--count-to T]

Part 1  Riemann's Xi(t) computed from the complete elliptic integral K via
        theta_3(q)^2 = 2K(m)/pi  (Riemann 1859, second proof of the functional equation).
Part 2  elliptic.zeta / hardyZ on the chosen device against mpmath (40 digits).
Part 3  throughput of hardyZ (Riemann-Siegel) and zeta (Euler-Maclaurin), float64.
Part 4  count zeros of Z(t) on (10, T) by sign changes; compare with mpmath.nzeros(T).
"""
import argparse, math, time

import mpmath as mp
import numpy as np
import torch

import elliptic

mp.mp.dps = 40


def psi(x):
    """sum_{n>=1} exp(-pi n^2 x) = (theta3(q) - 1)/2 with theta3(q)^2 = 2K(m)/pi, q = e^{-pi x}."""
    m = elliptic.inversenomeq(np.exp(-np.pi * x))
    K = elliptic.cel1(np.sqrt(1.0 - m))
    return (np.sqrt(2.0 * K / np.pi) - 1.0) / 2.0


def xi_from_K(t, nodes=200, xmax=12.0):
    """Xi(t) = 1/2 - (t^2 + 1/4) int_1^inf psi(x) x^{-3/4} cos(t/2 ln x) dx (Gauss-Legendre)."""
    g, w = np.polynomial.legendre.leggauss(nodes)
    x = 1 + (xmax - 1) * (g + 1) / 2
    w = w * (xmax - 1) / 2
    t = np.atleast_1d(t)[:, None]
    return 0.5 - (t[:, 0] ** 2 + 0.25) * (w * psi(x) * x ** -0.75 * np.cos(t / 2 * np.log(x))).sum(1)


def sync(dev):
    if dev.startswith("cuda"):
        torch.cuda.synchronize()


def timed(f, x, dev, reps=3):
    f(x[:16]); sync(dev)                                  # warm-up
    best = math.inf
    for _ in range(reps):
        t0 = time.perf_counter(); y = f(x); sync(dev); best = min(best, time.perf_counter() - t0)
    return y, best


def count_zeros(T0, T1, dev, per_spacing=40, chunk=4_000_000):
    step = 2 * math.pi / math.log(T1 / (2 * math.pi)) / per_spacing
    n_pts = int((T1 - T0) / step) + 1
    changes, last = 0, None
    for i in range(0, n_pts, chunk):
        t = T0 + step * torch.arange(i, min(i + chunk, n_pts), dtype=torch.float64, device=dev)
        s = torch.sign(elliptic.hardyZ(t))
        if last is not None:
            changes += int(last != s[0])
        changes += int((s[1:] != s[:-1]).sum())
        last = s[-1]
    return changes, n_pts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("device", nargs="?", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--count-to", type=float, default=1e4)
    a = ap.parse_args()
    dev = a.device
    name = torch.cuda.get_device_name(0) if dev.startswith("cuda") else "cpu"
    print(f"device: {dev} ({name}), torch {torch.__version__}")

    print("\n# Part 1: Xi(t) from K(m)")
    for t in [0.0, 5.0, 14.134725141734694, 21.022039638771555, 30.0]:
        ref = float(mp.re(mp.mpf(0.5) * (mp.mpf(0.5) + 1j * t) * (-mp.mpf(0.5) + 1j * t)
                          * mp.pi ** (-(mp.mpf(0.5) + 1j * t) / 2) * mp.gamma((mp.mpf(0.5) + 1j * t) / 2)
                          * mp.zeta(mp.mpf(0.5) + 1j * t)))
        print(f"Xi({t:9.5f})  via K = {xi_from_K(t)[0]: .12e}   elliptic.riemannXi = "
              f"{float(elliptic.riemannXi(0.5 + 1j * t).real): .12e}   mpmath = {ref: .12e}")

    print("\n# Part 2: accuracy on device vs mpmath")
    ts = [14.134725141734694, 100.0, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8]
    z = elliptic.hardyZ(torch.tensor(ts, dtype=torch.float64, device=dev)).cpu().numpy()
    for t, v in zip(ts, z):
        r = float(mp.siegelz(t))
        print(f"Z({t:.4g}) = {v: .15f}   mpmath {r: .15f}   abs err {abs(v - r):.1e}")
    ss = [2.0, 0.5, -1.0, -7.5, 0.5 + 14.134725141734694j, 2 + 3j, -4 + 30j, 0.3 + 1000j]
    zz = elliptic.zeta(torch.tensor(ss, dtype=torch.complex128, device=dev)).cpu().numpy()
    for s, v in zip(ss, zz):
        r = complex(mp.zeta(mp.mpc(s)))
        print(f"zeta({s}) = {v:.15g}   rel err {abs(v - r) / max(abs(r), 1e-300):.1e}")
    t, n = 1e6, 398                                         # last Riemann-Siegel term at t = 1e6
    ph32 = float(torch.tensor(t, dtype=torch.float32) * torch.log(torch.tensor(float(n), dtype=torch.float32)))
    print(f"why float64: phase t*ln(n) at t=1e6, n=398 is {float(mp.mpf(t) * mp.log(n)):.6f} rad; "
          f"float32 gives {ph32:.6f} (error {abs(ph32 - float(mp.mpf(t) * mp.log(n))):.3f} rad)")

    print("\n# Part 3: throughput (float64, best of 3, includes no host transfer)")
    print(f"{'function':10s} {'height':>8s} {'batch':>10s} {'seconds':>9s} {'M values/s':>11s}")
    for T in [1e4, 1e6, 1e8]:
        for n in [10 ** 5, 10 ** 6, 10 ** 7]:
            if dev == "cpu" and n * math.sqrt(T) > 4e9:
                continue
            x = torch.linspace(T, T + 1000.0, n, dtype=torch.float64, device=dev)
            _, sec = timed(elliptic.hardyZ, x, dev)
            print(f"{'hardyZ':10s} {T:8.0e} {n:10d} {sec:9.3f} {n / sec / 1e6:11.2f}")
    for T in [10.0, 1e3]:
        for n in [10 ** 5, 10 ** 6]:
            x = 0.5 + 1j * torch.linspace(T, T + 10.0, n, dtype=torch.float64, device=dev)
            _, sec = timed(elliptic.zeta, x, dev)
            print(f"{'zeta':10s} {T:8.0e} {n:10d} {sec:9.3f} {n / sec / 1e6:11.2f}")

    print("\n# Part 4: zero counting by sign changes of Z on a grid of mean spacing/40")
    T = a.count_to
    t0 = time.perf_counter(); n, pts = count_zeros(10.0, T, dev); sync(dev); sec = time.perf_counter() - t0
    ref = int(mp.nzeros(T))
    print(f"(10, {T:.0e}): sign changes {n}, mpmath.nzeros {ref}, missed {ref - n}, "
          f"grid {pts} points, {sec:.1f} s")


if __name__ == "__main__":
    main()
