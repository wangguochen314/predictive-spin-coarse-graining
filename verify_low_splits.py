"""Low-noise supporting lines for binary quantization (dimension-free induction).
Run alongside integer_logs.py and verify_middle.py, using only the standard library.
Intervals are checked by channel degradation using outward-rounded entropy bounds.
"""
from fractions import Fraction as F
from functools import cache

from integer_logs import log_bounds
from verify_middle import capacity, downsets, histogram, info_lower, star_terms

# (right endpoint of closed band, supporting-line slope)
BANDS = ((F(1,32), F(69,50)), (F(1,16), F(6,5)), (F(3,32), F(11,10)),
         (F(7,64), F(26,25)), (F(1,8), F(101,100)))


@cache
def entropy(x):
    u, v = x.numerator, x.denominator
    if u in (0,v):
        return F(0), F(0)
    v_lo, v_hi = log_bounds(v)
    a_lo, a_hi = log_bounds(u)
    b_lo, b_hi = log_bounds(v-u)
    return (v_lo-F(u*a_hi+(v-u)*b_hi,v),
            v_hi-F(u*a_lo+(v-u)*b_lo,v))


@cache
def cut_lower(p,m,a):
    """Lower enclosure of m times the single-coordinate information in scaled nats."""
    return m*(entropy(p+(1-2*p)*F(a,m))[0]-entropy(p)[1])


def cap_upper(p):
    return capacity(p)[1] if p else F(log_bounds(2)[1])


@cache
def geometries(m):
    if m in (9,10,11):
        return ((m-1, star_terms(m-1)),)
    return tuple({(n,tuple(sorted(histogram((n,vertices)))))
                  for n,vertices in downsets(m)})


@cache
def least_cell_info(p,m):
    return min(info_lower(n,m,hist,p) for n,hist in geometries(m))


def large_cell_checks(p,beta):
    # For m>=12 and a<=4, use J_1=0, J_2>=1, J_3>=14/9, J_4>=2.
    # For 5<=a<=m/2 use the supporting line on both children.
    bounds = (3+beta,4+2*beta,9+3*beta-F(14,3),4+4*beta,8*beta)
    return [cut_lower(p,12,a)/cap_upper(p)-need for a,need in enumerate(bounds,1)]


def finite_checks(left,right,beta):
    """Return all margins for m<=11 except the separately treated 8-point base."""
    c = cap_upper(left)
    small = {1:F(0), 2:F(2), 3:F(14,3), 4:F(8), 8:F(24)}
    target = lambda m: 3*m+beta*(m-8)
    for m in (5,6,7):
        small[m] = m*least_cell_info(right,m)/c
    margins = [v-target(m) for m,v in small.items() if m!=8]
    # Every m>=9 cell either has a split of smaller size >=2, or
    # projects injectively on a unit star; projection cannot raise I.
    # Use the already established line for the recursively smaller cells 9,10.
    for m in (9,10,11):
        t = target(m)
        margins.append(m*least_cell_info(right,m)/c-t)
        for a in range(2,m//2+1):
            margins.append(cut_lower(right,m,a)/c+small[a]+small[m-a]-t)
        small[m] = t
    return margins


def prove():
    left = F(1,128)  # the manuscript proves the smaller-noise window analytically
    for end,beta in BANDS:
        large = min(large_cell_checks(end,beta))
        assert large > 0
        todo = [(left,end)]
        leaves = 0
        min_margin = 1
        while todo:
            lo,hi = todo.pop()
            margin = min(finite_checks(lo,hi,beta))
            if margin>0:
                leaves += 1
                min_margin = min(min_margin,margin)
            else:
                assert hi-lo > F(1,2**30), (lo,hi,margin)
                mid = (lo+hi)/2
                todo.extend([(lo,mid),(mid,hi)])
        print(left,end,beta,leaves,'all large margins >', large.numerator*10000//large.denominator,'/10000',
              'finite margins >', min_margin.numerator*10000//min_margin.denominator,'/10000')
        left=end


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without optimization to enable certificate assertions.')
    prove()
