"""Integer and interval certificate for the binary d=3 middle and high noise regimes."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb

from integer_logs import log_bounds

@lru_cache(maxsize=None)
def capacity(p):
    u, v = p.numerator, p.denominator
    l2, h2 = log_bounds(2)
    vl, vh = log_bounds(v)
    a, b = log_bounds(u)
    c, d = log_bounds(v-u)
    return (Fraction(v*(l2-vh)+u*a+(v-u)*c,v),
            Fraction(v*(h2-vl)+u*b+(v-u)*d,v))

def histogram(shape):
    n, vertices = shape
    spectra = Counter()
    for y in range(1 << n):
        counts = Counter((y ^ x).bit_count() for x in vertices)
        spectra[tuple(counts[i] for i in range(n+1))] += 1
    return tuple(spectra.items())

def star_terms(n):
    # Each row lists distance multiplicity from a noisy output y of weight w
    # to inputs {0,e_1,...,e_n}. Empty entries are omitted.
    ret=[]
    for w in range(n+1):
        row=[0]*(n+1)
        row[w]=1
        if w: row[w-1]=w
        if w<n: row[w+1]=n-w
        ret.append((tuple(row),comb(n,w)))
    return tuple(ret)

def info_lower(n,m,hist,p):
    u,v=p.numerator,p.denominator
    weights=[u**j*(v-u)**(n-j) for j in range(n+1)]
    D=m*v**n
    summed=0
    norm=0
    for row,count in hist:
        h=sum(num*q for num,q in zip(row,weights) if num)
        summed += count*h*log_bounds(h)[1]
        norm += count*h
    assert norm==D
    return (Fraction(log_bounds(m)[0])+Fraction(n*(u*log_bounds(u)[0]+(v-u)*log_bounds(v-u)[0]),v)-Fraction(summed,D))

def branches(n,m,hist,a,b):
    """Cover [a,b] by monotonicity of I and C for a BSC."""
    todo=[(a,b)]
    leaves=0
    at={}
    while todo:
        a,b=todo.pop()
        if b not in at:
            at[b]=info_lower(n,m,hist,b)
        if m*at[b]>(4*m-8)*capacity(a)[1]:
            leaves+=1
        else:
            assert b-a>Fraction(1,2**36), (n,m,a,b)
            mid=(a+b)/2
            todo.extend([(a,mid),(mid,b)])
    return leaves

def downsets(m):
    # m<=8. A downset containing a triple at m=8 is the 3-face,
    # handled exactly. All other downsets have just singletons and pairs.
    for n in range(1,m):
        t=m-1-n
        if not 0<=t<=comb(n,2): continue
        edges=[(1<<i)|(1<<j) for i,j in combinations(range(n),2)]
        for use in combinations(edges,t):
            yield n,tuple([0]+[1<<i for i in range(n)]+list(use))

def prove():
    a,c=Fraction(1,8),Fraction(63,128)
    baseleaves=basecount=0
    eightleaves=eightcount=0
    seen=set()
    for m in range(5,9):
        for n,vertices in downsets(m):
            h=histogram((n,vertices))
            key=(n,m,tuple(sorted(h)))
            if key in seen: continue
            seen.add(key)
            if n != m-1:
                baseleaves+=branches(n,m,h,a,c)
            basecount+=1
            if m == 8 and n != m-1:
                eightcount+=1
                cutoff=Fraction(1,128)
                eightleaves+=branches(n,m,h,cutoff,a)
    assert basecount == 17 and eightcount == 6
    print(f'{basecount-4} nonstar spectra: {baseleaves} closed intervals, plus analytic high-noise tails.')
    print(f'Additional eight-point check: {eightleaves} closed intervals, plus the analytic low-noise tail.')
if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without optimization to enable certificate assertions.')
    prove()
