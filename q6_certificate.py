"""Finite-alphabet two-discard counterexamples; exact standard-library certificate."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache


def unit_log_interval(x):
    """Enclose log(x), 1 <= x <= 2, by a rational atanh series."""
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    terms = 14
    lower = 2 * sum(z ** (2*j + 1) / (2*j + 1) for j in range(terms))
    tail = 2 * z ** (2*terms + 1) / ((2*terms + 1) * (1 - z*z))
    return lower, lower + tail


@lru_cache(maxsize=None)
def log_interval(x):
    x = Fraction(x)
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    power = Fraction(2) ** exponent
    if x < power:
        exponent -= 1
        power /= 2
    a, b = unit_log_interval(Fraction(2))
    lower, upper = unit_log_interval(x / power)
    return (lower + min(exponent*a, exponent*b),
            upper + max(exponent*a, exponent*b))


def six_state_column_sizes():
    """CRT syndrome space F_2^2 x F_3^2, each entry indexed by residue mod 6."""
    bin_dirs = [(1, 0), (0, 1), (1, 1)]
    ter_dirs = [(1, 0), (0, 1), (1, 1), (1, 2)]
    leaders = set()
    sizes = []
    for i, u in enumerate(bin_dirs):
        for j, v in enumerate(ter_dirs):
            symbols = [1, 5]
            if i == j:
                symbols.append(3)
            if i == j % 3:
                symbols.extend([2, 4])
            for symbol in symbols:
                tag = tuple(symbol*x % 2 for x in u) + tuple(symbol*x % 3 for x in v)
                assert tag != (0, 0, 0, 0) and tag not in leaders
                leaders.add(tag)
            sizes.append(len(symbols))
    assert len(leaders) == 35
    return sizes


def gain_bounds(q, sizes):
    """At rho=1/2, compute normalized likelihood histogram under zero input."""
    m = q*q
    assert 1 + sum(sizes) == m
    t = q + 1
    weights = Counter({t: 1})
    for s in sizes:
        new_weights = Counter()
        # Under zero input, the output is zero, a selected nonzero
        # symbol, or an unselected nonzero symbol.
        for k, count in weights.items():
            for inc, multiplicity in ((s, t), (t*(t+s-1), s), (s*t, q-1-s)):
                if multiplicity:
                    new_weights[k + inc] += count * multiplicity
        weights = new_weights
    total = (2*q) ** len(sizes)
    assert sum(weights.values()) == total
    assert sum(k*count for k, count in weights.items()) == total*t*m
    lo2, hi2 = log_interval(2)
    lo_t, hi_t = log_interval(t)
    factor = Fraction((q+1)**2, 2*q*q)
    low = factor*lo_t - 2*hi2
    high = factor*hi_t - 2*lo2
    for k, count in weights.items():
        likelihood = Fraction(k, t*m)
        mass = Fraction(count, total) * likelihood
        lo, hi = log_interval(likelihood)
        low += mass * lo
        high += mass * hi
    assert low > 0
    return low / hi2, high / lo2


def main():
    if not __debug__:
        raise RuntimeError('Enable Python assertions to verify the certificate.')
    for q, sizes, lo, hi in (
        (6, six_state_column_sizes(), '0.00146957835710', '0.00146957835713'),
        (7, [1]*48, '0.01574005868303', '0.01574005868307'),
    ):
        lower, upper = gain_bounds(q, sizes)
        assert Fraction(lo) < lower <= upper < Fraction(hi)
        print(f'q={q}, N={len(sizes)}, d=2: {lo} < gain in bits < {hi}')


if __name__ == '__main__':
    main()
