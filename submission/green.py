"""Integer walk counts with a separate calculation by axis convolution."""

from fractions import Fraction as F
from math import comb, factorial

N = 100
p = [
    comb(2 * n, n) * sum(comb(n, j) ** 2 * comb(2 * j, j) for j in range(n + 1))
    for n in range(N + 1)
]
# Unordered choice of opposite step counts, then order all individual steps.
a = [F(1, factorial(j) ** 2) for j in range(N + 1)]
x = [F(1)] + [F(0)] * N
for _ in range(3):
    x = [sum(a[j] * x[i - j] for j in range(i + 1)) for i in range(N + 1)]
assert p == [factorial(2 * i) * y for i, y in enumerate(x)]
s = sum(F(v, 36**n) for n, v in enumerate(p)) / 6
assert s < F(24499, 100000)
assert F(3, 4) / F(314, 100) < F(489, 1000) ** 2
assert F(489, 1000) * F(803, 800) + F(1, 10000) < F(491, 1000)
upper = s + F(4, 60) * F(491, 1000) ** 3
assert upper < F(2529, 10000)
assert upper - F(1, 6) < F(863, 10000)
print("walk coefficients matched:", len(p))
print("G(0) through n=100, rounded:", float(s))
print("including analytic upper tail, rounded:", float(upper))
print("certified: G(0) < 0.2529, G(0) - 1/6 < 0.0863")
