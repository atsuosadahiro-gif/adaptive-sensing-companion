"""Exact regressions in the original experiment; no strengthening or deferral."""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb

assert __debug__
def test(n,b,t):
    p,q=(1+b*t)/2,(1-b)/2
    @lru_cache(None)
    def state(i,j,m):
        return p**j*(1-p)**(i-j)*t**(2*m),q**j*(1-q)**(i-j)
    @lru_cache(None)
    def best(i,j,m):
        if i+m==n:
            return min(state(i,j,m))
        return min(best(i,j,m+1), best(i+1,j,m)+best(i+1,j+1,m))
    fixed=[sum(comb(k,j)*min(state(k,j,n-k)) for j in range(k+1)) for k in range(n+1)]
    gain=min(fixed)-best(0,0,0)
    assert gain>=0
    if n<=2:
        assert gain==0
    elif 0<1-t<(b-b**3)/(4*(n-1)+3*b):
        assert t>b and min(fixed[:3])>min(fixed)
        for k in range(3,n+1):
            if fixed[k]!=min(fixed):continue
            assert p*(1-p)**(k-1)<q*(1-q)**(k-1)
            assert gain>=(1-p)**(k-1)*t**(2*(n-k))*(1-t*t)>0
    return gain
bs=[Q(1,10**6),Q(1,1000),Q(1,10),Q(1,2),Q(9,10),Q(999,1000)]
for n in (1,2):
    for b in bs:
        for j in range(101):test(n,b,Q(j,100))
print('PASS n=1,2',2*len(bs)*101)
for n in range(3,17):
    for b in bs:
        for f in (Q(1,10),Q(1,2),Q(999,1000)):
            test(n,b,1-f*(b-b**3)/(4*(n-1)+3*b))
print('PASS n=3..16',14*len(bs)*3)
gain=test(3,Q(1,1000),Q(9999,10000))*Q(9999,19999)
assert gain*10**9>=24947
print('3-reading optimal gain difference floor x 1e9',int(gain*10**9))
