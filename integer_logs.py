"""Certified natural logarithms as integers scaled by 2**84."""
from fractions import Fraction
from functools import lru_cache

SCALE = 1 << 84
GRID = 128


def ceil_div(a, b):
    return -((-a) // b)


@lru_cache(maxsize=None)
def grid_log(k):
    """Enclose log(k/GRID) by the atanh series, including the positive tail."""
    z = Fraction(k - GRID, k + GRID)
    power = z
    total = Fraction(0)
    for j in range(32):
        total += 2 * power / (2*j + 1)
        power *= z*z
    upper = total + 2 * power / (65 * (1-z*z))
    return (total.numerator*SCALE // total.denominator,
            ceil_div(upper.numerator*SCALE, upper.denominator))


@lru_cache(maxsize=131072)
def log_bounds(n):
    """Use log(n)=e log(2)+log(k/128)+log(1+z), 0 <= z < 1/128."""
    if n <= 0:
        raise ValueError("positive integer required")
    e = n.bit_length() - 1
    k, rem = divmod(n*GRID, 1 << e)
    ref_lo, ref_hi = grid_log(k)
    two_lo, two_hi = grid_log(2*GRID)
    den = k << e
    z_lo = rem * SCALE // den
    z_hi = ceil_div(rem * SCALE, den)
    lo = hi = 0
    pow_lo, pow_hi = z_lo, z_hi
    # The alternating series through order 8 is a lower bound and the
    # series through order 9 is an upper bound.
    for j in range(1, 9):
        if j % 2:
            lo += pow_lo // j
            hi += ceil_div(pow_hi, j)
        else:
            lo -= ceil_div(pow_hi, j)
            hi -= pow_lo // j
        pow_lo = pow_lo * z_lo // SCALE
        pow_hi = ceil_div(pow_hi * z_hi, SCALE)
    hi += ceil_div(pow_hi, 9)
    return e*two_lo + ref_lo + lo, e*two_hi + ref_hi + hi
