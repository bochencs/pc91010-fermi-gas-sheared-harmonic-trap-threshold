"""Rational checks for the first crossing and the uniform margins."""
from fractions import Fraction as Q
from math import comb, isqrt

# b_d for S(z)/y with indexing from d = 0. The omitted tail lies in
# [0, y**count/(1-y)] by positivity and b_d < 1 for d >= 2.
count = 64
scale = 10**36
for z in (3, 4):
    y = Q(z, z + 1)
    lower = Q(0)
    upper = y**count / (1 - y)
    for d in range(count):
        for j in range(d + 1):
            entry = y**d * comb(d, j) * (-1)**j / scale
            root = isqrt((1 + j)**3 * scale**2)
            lower += entry * (root + (entry < 0))
            upper += entry * (root + (entry > 0))
    print("z", z, "interval for S(z)/y", float(lower), float(upper))
    assert lower > Q(1, 1000) if z == 3 else upper < -Q(1, 1000)

# Compare the power of h in each error with the required positive term.
epsilon = Q("0.002")
degree = 502
assert 2*epsilon*(degree - 1) > 2
assert Q(".96")*Q(".8")**2 > Q(".60") > Q(".53")
assert Q(".49")*Q("1.6")**2 > Q(".8")
assert Q(".035")*1000**2 > 111
assert 2*(Q(5, 18) - Q(".01") - Q(".08")) > Q(".36")
assert Q(".18") + 2*epsilon < Q(".36")
assert all(x > 2*epsilon for x in (
    Q(".08") - epsilon - Q(".02"), Q(".02") - epsilon, Q(".02"),
    Q(".08"), Q(".99") - Q(".02"), Q(".99") - epsilon,
))
print("threshold and scale comparisons verified")
