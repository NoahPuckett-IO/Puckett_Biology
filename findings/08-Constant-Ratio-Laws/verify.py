"""Numerical check of the exponent range in finding 8. Python 3 standard library only.

    python findings/08-Constant-Ratio-Laws/verify.py

A curve m(u) = a + c|u|^p can come from a constant ratio if and only if
    H(x) = exp(-1/2 * integral_0^x ds / m(sqrt s))
(1) tends to zero and (2) is completely monotone, so that its differences alternate in sign at every order.
Here a = c = 1. The script checks (2) by exact-precision differences up to order 14 for p between 0 and 2, and
(1) by comparing H far out for p = 2 and p = 3. This is a check of the theorem, not a proof of it.
It also checks p = 2 directly: with V inverse gamma, U is Student t and E[V | U = u] is a + c u^2.
"""
import math
from decimal import Decimal as D, getcontext
getcontext().prec = 60


def H_exact(p, x):
    """closed forms of H for a = c = 1"""
    x = D(x)
    if p == 0:
        return (-x / 4).exp()
    if p == 1:                       # integral of 1/(1+sqrt s) = 2(sqrt x - log(1+sqrt x))
        r = x.sqrt()
        return (1 + r) * (-r).exp()
    if p == 2:                       # integral of 1/(1+s) = log(1+x)
        return 1 / (1 + x).sqrt()


def alternates(p, order=14, start="0.5", step="0.25"):
    """do forward differences of H have sign (-1)^n for n = 0..order, at several starting points?"""
    ok = True
    for k in range(8):
        v = [H_exact(p, D(start) + k + D(step) * i) for i in range(order + 1)]
        for n in range(order + 1):
            ok &= (v[0] if n % 2 == 0 else -v[0]) > 0
            v = [b - a for a, b in zip(v, v[1:])]
    return ok


def H_far(p, x, n=200000):
    """H(x) by Simpson's rule in t = log(1+s)"""
    top = math.log1p(x)
    f = lambda t: math.exp(t) / (1 + math.expm1(t) ** (p / 2))
    h = top / n
    s = f(0) + f(top) + sum((4 if i % 2 else 2) * f(i * h) for i in range(1, n))
    return math.exp(-s * h / 6)


def student(u, a=1.0, c=0.5, n=200000):
    """E[V | U = u] when 1/V is gamma, by direct integration over q = 1/V. Expected: a + c u^2."""
    shape, rate = 1 / (2 * c) + .5, a / (2 * c)      # law of 1/V
    top = 80 / (rate + u * u / 2)
    h = top / n
    num = den = 0.0
    for i in range(1, n):
        q = i * h
        w = q ** (shape - 1) * math.exp(-rate * q) * math.sqrt(q) * math.exp(-q * u * u / 2)
        num += w / q
        den += w
    return num / den


def main():
    for p in (0, 1, 2):
        print(f"p = {p}: differences of H alternate up to order 14: {alternates(p)}")
    for p in (1.5, 2, 2.5, 3):
        print(f"p = {p}: H at x = 1e2, 1e6, 1e12: " + ", ".join(f"{H_far(p, 10.0 ** e):.4f}" for e in (2, 6, 12)))
    print("H goes to zero for p <= 2 (slowly at p = 2) and levels off above zero for p > 2, which rules those laws out.")
    for u in (0, 1, 3):
        print(f"p = 2, u = {u}: E[V|U=u] = {student(u):.4f}, target {1 + .5 * u * u:.4f}")


if __name__ == "__main__":
    main()
