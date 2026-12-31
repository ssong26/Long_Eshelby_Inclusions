"""Recompute the values of J in the table of the paper and compare them.
Usage: check_J.py [--full]. The default runs the row gamma=25, n=3, a=80 at two resolutions.
--full runs all rows and a third resolution.
"""
import sys
import numpy as np
from tilted_bodies import Sh

ROWS = [(45, 20, 3.60e-5), (45, 60, 3.7e-7), (45, 80, -1.3e-7), (45, 160, -1.9e-7),
        (25, 40, 1.8e-6), (25, 80, -1.23e-6)]
UNIT = [1e-7, 1e-8, 1e-8, 1e-8, 1e-7, 1e-8]  # last printed digit of each row


def run(gamma, a, Lm, Ns, Nf):
    S = Sh(float(a), Lm=Lm, gam=np.radians(gamma), Ns=Ns, Nf=Nf)
    c, hist = S.solve(3, 0.03, Nu=Lm + 6, Nf=Lm)
    J = S.J(c, Nu=2 * Lm + 4, Nf=Lm + 2)[0]
    J0 = S.J(0 * c, Nu=2 * Lm + 4, Nf=Lm + 2)[0]
    return J, J0, hist[-1]


def main():
    ok = True
    if "--full" in sys.argv:
        jobs = [(g, a, 9, 44, 26, v, u) for (g, a, v), u in zip(ROWS, UNIT)] + [(25, 80, 12, 72, 40, -1.227e-6, 1e-9)]
    else:
        jobs = [(25, 80, 8, 32, 20, -1.230e-6, 1e-9), (25, 80, 10, 48, 28, -1.227e-6, 1e-9)]
    for g, a, Lm, Ns, Nf, v, u in jobs:
        J, J0, res = run(g, a, Lm, Ns, Nf)
        good = bool(np.isfinite([J, J0, res]).all() and abs(J - v) <= 0.51 * u
                    and abs(J0) < (3e-11 if Lm >= 9 else 1e-9) and res < (1e-7 if Lm == 8 else 2e-8))
        ok &= good
        print(f"gamma={g} a={a} Lm={Lm}: J={J:.4e} (paper {v:.3e}) spheroid {J0:.1e} "
              f"surface residual {res:.1e} {'ok' if good else 'DIFFERS'}", flush=True)
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
