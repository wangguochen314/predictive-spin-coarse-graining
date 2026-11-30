"""The length-15 binary Hamming-code quantizer strictly beats 11 coordinates."""
from fractions import Fraction
from math import comb
from ternary_check import log2_interval

def main():
    n = 15
    log3_lo, log3_hi = log2_interval(Fraction(3))
    # C(1/4) = (3/4)log2(3)-1. Therefore the excess is 26-(33/4)log2(3)-H.
    lower = 26 - Fraction(33,4)*log3_hi
    upper = 26 - Fraction(33,4)*log3_lo
    mass_total = Fraction(0)
    for w in range(n+1):
        probability = Fraction(3**(n-w)*(18+8*w),48*4**n)
        mass = comb(n,w)*probability
        mass_total += mass
        l,h = log2_interval(probability)
        lower += mass*l
        upper += mass*h
    assert mass_total == 1 and Fraction(688,10000) < lower <= upper
    print('Binary Hamming 15 to 11 at p=1/4: gain > 0.0688 bit.')
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions for verification.')
    main()
