"""Floating-point checks of formulas used in Section 4 and Lemma 5.3(a). Not part of the proofs."""
import sys
import numpy as np

FAIL = []


def report(name, value, tol):
    good = bool(np.isfinite(value) and value <= tol)
    if not good:
        FAIL.append(name)
    print(f"{name}: {value:.2e} (tolerance {tol:.0e}) {'ok' if good else 'FAILED'}")


def ghat(p, m1, m2, k, g):
    s = p * p + m1**2 + m2**2
    X = p * np.cos(g) + m1 * np.sin(g)
    return (k * s + X * X) / s**2


def Kpoly(m1, m2, m0, k, g):
    """(1+|m|^2)^3 (8 Ghat + (m-m0).grad Ghat) at (1,m), written out."""
    s = 1 + m1**2 + m2**2
    X = np.cos(g) + np.sin(g) * m1
    N = k * s + X * X
    q = m1 * (m1 - m0) + m2 * m2
    return 8 * N * s + s * (2 * k * q + 2 * X * np.sin(g) * (m1 - m0)) - 4 * N * q


def condition_M():
    r = np.concatenate([np.linspace(0, 5, 120), np.geomspace(5, 1e4, 120)])
    t = np.linspace(0, 2 * np.pi, 361)
    m1, m2 = np.outer(r, np.cos(t)), np.outer(r, np.sin(t))
    scale = (1 + m1**2 + m2**2) ** 2
    worst = np.inf
    for g in np.linspace(0, np.pi, 121):
        for k in (1 / 48, 0.1, 1.0):
            worst = np.minimum(worst, (Kpoly(m1, m2, 0.0, k, g) / scale).min())
        if np.sin(g) >= 0.25:
            for k in (0.0, 1e-3, 0.5):
                worst = np.minimum(worst, (Kpoly(m1, m2, -1 / np.tan(g), k, g) / scale).min())
    report("condition (M), largest violation on the grid", np.maximum(0.0, -worst), 1e-10)
    # control: the test must see that m0=0 fails for small kappa and small angle
    bad = (Kpoly(m1, m2, 0.0, 0.0, 0.05) / scale).min()
    report("control, m0=0 kappa=0 gamma=0.05 is negative", 0.0 if bad < -1e-6 else 1.0, 0)


def grid(R, n):
    x = (np.arange(n) + 0.5) / n * 2 * R - R
    return np.meshgrid(x, x, indexing="ij"), (2 * R / n) ** 2


def dilation_identity():
    k, g, beta = 0.2, 0.7, np.array([0.7, -0.4])
    B = np.array([1.0, 1.7])
    b = beta / B
    (m1, m2), da = grid(14.0, 2400)
    w = ghat(1.0, -m1, -m2, k, g)
    h = 1e-4
    dw1 = (ghat(1.0, -m1 - h, -m2, k, g) - ghat(1.0, -m1 + h, -m2, k, g)) / (2 * h)
    dw2 = (ghat(1.0, -m1, -m2 - h, k, g) - ghat(1.0, -m1, -m2 + h, k, g)) / (2 * h)
    Kw = 8 * w + (m1 - beta[0]) * dw1 + (m2 - beta[1]) * dw2
    Qs = m1**2 / (2 * B[0]) + m2**2 / (2 * B[1])

    def bracket(x):
        return np.maximum(m1 * x[1] + m2 * x[2] - x[0] - Qs, 0)

    def eta(x):
        return (w * bracket(x)).sum() * da

    err = 0.0
    for x in [(-1, 0, 0), (-0.5, 1, 0.5), (0, 2, -1), (1, 2.5, 1), (-2, -1, 2)]:
        x = np.array(x, float)
        v = np.array([2 * x[0] - beta @ x[1:], x[1] - b[0], x[2] - b[1]])
        d = 1e-3
        grad = np.array([(eta(x + d * u) - eta(x - d * u)) / (2 * d) for u in np.eye(3)])
        left = 4 * eta(x) + v @ grad
        right = (Kw * bracket(x)).sum() * da
        err = np.maximum(err, abs(left - right) / abs(right))
    report("dilation identity for eta_P, relative error", err, 1e-3)


def slice_formula():
    """eta_E for an ellipsoid (theta=1): slice formula against direct integration in space."""
    k, g, N, h = 0.2, 0.7, 6.0, 0.5
    B = np.array([1.0, 1.7])
    axes2 = np.array([(N / h) ** 2, 1 / (B[0] * h), 1 / (B[1] * h)])
    e = np.array([np.cos(g), np.sin(g), 0.0])
    t, wt = np.polynomial.legendre.leggauss(1200)
    S = 9.0
    th = 2 * np.arctan(np.exp(S * t))
    jac = np.sin(th) ** 2 * wt * S
    nf = 240
    f = (np.arange(nf) + 0.5) * 2 * np.pi / nf
    o = np.stack([np.cos(th)[:, None] * np.ones(nf), np.outer(np.sin(th), np.cos(f)), np.outer(np.sin(th), np.sin(f))])

    def T(y):  # y relative to the centre
        A = np.tensordot(1 / axes2, o**2, 1)
        Bq = np.tensordot(y / axes2, o, 1)
        C = (y * y / axes2).sum() - 1
        disc = Bq**2 - A * C
        q = np.sqrt(np.maximum(disc, 0))
        r1, r2 = np.maximum((-Bq - q) / A, 0), np.maximum((-Bq + q) / A, 0)
        val = np.where(disc > 0, (r2**2 - r1**2) / 2, 0) * (1 + 2 * k - np.tensordot(e, o, 1) ** 2) / (8 * np.pi)
        return (jac @ val).sum() * 2 * np.pi / nf

    # interior quadratic fitted at interior points
    rng = np.random.default_rng(0)
    pts = rng.uniform(-0.55, 0.55, (30, 3)) * np.sqrt(axes2)
    mono = lambda y: np.array([1, y[0]**2, y[1]**2, y[2]**2, y[0]*y[1], y[0]*y[2], y[1]*y[2]])
    c = np.linalg.lstsq(np.array([mono(y) for y in pts]), np.array([T(y) for y in pts]), rcond=None)[0]
    # slice formula, polar coordinates with logarithmic radius
    lr, wr = np.polynomial.legendre.leggauss(1500)
    rad = np.exp(lr * 12)
    ph = (np.arange(720) + 0.5) * 2 * np.pi / 720
    m1, m2 = np.outer(rad, np.cos(ph)), np.outer(rad, np.sin(ph))
    wm = (wr * 12 * rad**2)[:, None] * 2 * np.pi / 720
    Ss = m1**2 / B[0] + m2**2 / B[1]
    err = 0.0
    for Y, X1, X2 in [(1.0, 3.0, 1.0), (0.2, 0.5, -2.0), (-0.5, 1.0, 1.0), (2.0, -2.5, 0.5)]:
        # axial coordinate relative to the centre: s - N/h with s = N Y
        y = np.array([N * Y - N / h, X1, X2])
        direct = T(y) - mono(y) @ c
        u = m1 * X1 + m2 * X2 - Y
        num = np.maximum(2 * u + h * u * u - Ss, 0) / (1 + h * Ss) ** 1.5
        val = (wm * N**2 * ghat(1.0, -N * m1, -N * m2, k, g) * num).sum() / (4 * np.pi * np.sqrt(B.prod()))
        err = np.maximum(err, abs(val - direct) / abs(direct))
    report("slice formula for eta_E, relative error", err, 1e-3)


if __name__ == "__main__":
    condition_M()
    dilation_identity()
    slice_formula()
    print("FAIL: " + ", ".join(FAIL) if FAIL else "PASS")
    sys.exit(1 if FAIL else 0)
