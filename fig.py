"""Data for Figure 1: lambda_{R+2}(0) on the half line, free chain and one random chain."""
import math
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
RMAX = 150


def christoffel(vs, mu):
    """Return lambda_{R+2}(mu) for R = 0..len(vs)-1, with a_n = 1 and b_{n+1} = vs[n]."""
    p_prev, p, total, out = 0.0, 1.0, 1.0, []
    for v in vs:
        p_prev, p = p, (mu - v) * p - p_prev
        total += p * p
        out.append(1.0 / total)
    return out


def lyapunov(mu, width, steps, seed):
    rng = random.Random(seed)
    p_prev, p, acc = 0.0, 1.0, 0.0
    for _ in range(steps):
        p_prev, p = p, (mu - rng.uniform(-width, width)) * p - p_prev
        nrm = math.hypot(p, p_prev)
        acc += math.log(nrm)
        p, p_prev = p / nrm, p_prev / nrm
    return acc / steps


free = christoffel([0.0] * (RMAX + 1), 0.0)
for r, value in enumerate(free):
    assert abs(value - 1.0 / math.ceil((r + 2) / 2)) < 1e-12
rng = random.Random(1)
rnd = christoffel([rng.uniform(-2.0, 2.0) for _ in range(RMAX + 1)], 0.0)
gamma = lyapunov(0.0, 2.0, 400000, 2)

for name, seq in (("fig_free.dat", free), ("fig_rand.dat", rnd)):
    with open(os.path.join(HERE, name), "w", encoding="utf-8") as fh:
        fh.write("R lam\n")
        for r, value in enumerate(seq):
            fh.write("%d %.6e\n" % (r, value))

print("gamma", round(gamma, 4))
for r in (20, 50, 100, 150):
    print(r, "%.3e" % rnd[r], "%.3e" % math.exp(-2 * gamma * r), round(-math.log(rnd[r]) / (2 * r), 4))
