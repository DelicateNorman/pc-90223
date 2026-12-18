"""Quadrature diagnostics for the two-plane factors, not part of the proof."""

import numpy as np


def run(q, beta, length, lam):
    # Each cut has two spins connected by one rung. The two copies share ends.
    u = np.arange(q) * 2 * np.pi / q
    states = np.stack(np.meshgrid(u, u), axis=-1).reshape(-1, 2)
    mean = np.exp(1j * states).mean(axis=1)
    rung = np.cos(states[:, 0] - states[:, 1])
    diff = states[None, :, :] - states[:, None, :]
    cosine = np.cos(diff).sum(axis=2)
    sine = np.sin(diff).sum(axis=2)
    kernel = np.exp(beta * (cosine + 0.5 * (rung[:, None] + rung[None, :]) - 3)) / q**2
    deriv = -beta * sine * kernel
    second = (beta**2 * sine**2 - beta * cosine) * kernel
    pref = np.linalg.matrix_power(kernel, length - 1)
    h = pref @ kernel
    dh = pref @ deriv
    d2 = pref @ second
    weight = np.exp(lam * (mean.real[:, None] - 1))
    z = (weight * h * h).sum()
    score = 4 * (weight * dh * dh).sum() / z
    curv = 2 * (weight * (dh * dh - h * d2)).sum() / z
    # Integration by parts and normalization check.
    X = mean.imag[None, :] - mean.imag[:, None]
    avg = (weight * h * h * mean.real[None, :]).sum() / z
    ip = -2 * (X * weight * h * dh).sum() / z
    var = (X * X * weight * h * h).sum() / z
    assert avg**2 <= score * var + 1e-9
    fixed = -2 * d2[0, 0] / h[0, 0]
    assert 0 < score < fixed
    # Add untwisted fields on both planes.
    old = curv
    for field in (0.25, 1.0, 2.0):
        w = weight * np.exp(field * (mean.real[:, None] + mean.real[None, :] - 2))
        new = 2 * (w * (dh * dh - h * d2)).sum() / (w * h * h).sum()
        assert old < new < fixed
        old = new

    # Independently distribute twist along the whole ladder, differentiate
    # -2 log H by fourth-order finite differences, with the end angles pinned.
    def free(t):
        prod = np.ones((1, len(mean))) * 0
        prod[0, 0] = 1
        for _ in range(length):
            step = (
                np.exp(
                    beta
                    * (
                        np.cos(diff + t / length).sum(axis=2)
                        + (rung[:, None] + rung[None, :]) / 2
                        - 3
                    )
                )
                / q**2
            )
            prod = prod @ step
        return -2 * np.log(prod[0, 0])

    dt = 0.004
    fd = (
        -free(-2 * dt) + 16 * free(-dt) - 30 * free(0) + 16 * free(dt) - free(2 * dt)
    ) / (12 * dt**2)
    errors = np.abs([score - curv, ip - avg, fixed - fd])
    assert np.max(errors) < 2e-8, errors
    return np.array([score, curv, ip, avg, fixed, fd]), errors


worst = np.zeros(3)
refine = 0
cases = 0
for beta, length, lam in [(0.7, 2, 1.0), (1.1, 3, 2.0), (1.35, 4, 0.5)]:
    a, e = run(16, beta, length, lam)
    b, f = run(20, beta, length, lam)
    worst = np.maximum(worst, np.maximum(e, f))
    refine = max(refine, np.max(abs(a - b)))
    cases += 2
    # The gain must detect dropping the doubled-kernel factor.
    assert abs(b[1] / 2 - b[0]) > 0.001
    print(
        "beta, length, tilt; score, twice pinned curvature:",
        beta,
        length,
        lam,
        *(round(b[i], 8) for i in (0, 4)),
    )
assert refine < 2e-8
print("quadrature cases:", cases, "max mesh change:", refine)
print("max discrepancies (curvature, by parts, distributed twist):", worst)
