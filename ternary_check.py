"""Certify the gain in bits for the ternary [13,10,3] quantizer at p=1/3."""
from fractions import Fraction
from math import comb


def natural_log_interval(x):
    """Use a positive atanh series on [1,2], including its omitted tail."""
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    terms = 14
    low = 2 * sum(z ** (2*i + 1) / (2*i + 1) for i in range(terms))
    remainder = 2 * z ** (2*terms + 1) / ((2*terms + 1) * (1 - z*z))
    return low, low + remainder


def log2_interval(x):
    assert x > 0
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    mantissa = x / (Fraction(2) ** exponent)
    if mantissa < 1:
        exponent -= 1
        mantissa *= 2
    lo, hi = natural_log_interval(mantissa)
    lo2, hi2 = natural_log_interval(Fraction(2))
    return exponent + lo / hi2, exponent + hi / lo2


def main():
    n = 13
    sums = Fraction(0)
    log3_lo, log3_hi = log2_interval(Fraction(3))
    lower = n * log3_lo - Fraction(10, 3)
    upper = n * log3_hi - Fraction(10, 3)
    for weight in range(n + 1):
        per_output = Fraction(4 ** (n-weight) * (5 + 3*weight), 18 * 6**n)
        mass = comb(n, weight) * (2**weight) * per_output
        sums += mass
        log_lo, log_hi = log2_interval(per_output)
        lower += mass * log_lo
        upper += mass * log_hi
    assert sums == 1
    assert Fraction(961801399, 10**10) < lower <= upper < Fraction(961801400, 10**10)
    print("0.0961801399 < gain in bits < 0.0961801400")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    main()
