"""Exact counts, no probability approximations. Sanity tests only."""
from math import comb
from functools import lru_cache
@lru_cache(None)
def count(m,z):
    return comb(m,(m+z)//2) if abs(z)<=m and (m+z)%2==0 else 0
def A(m,i,j):
    return count(m,j-i)-count(m,j+i)
assert __debug__
pairs=0
for i in range(1,24):
    state={i:1}
    for m in range(81):
        for j in range(1,i+m+4):
            a=A(m,i,j)
            assert state.get(j,0)==a
            assert (m+4)*A(m+2,i,j)>=4*(m+1)*a
            if a:
                pairs+=1
                assert A(m,i+2,j)*i*(m+3+i)>=a*(i+2)*(m+1-i)
                assert a*A(m,i+2,j+2)>=A(m,i+2,j)*A(m,i,j+2)
        assert (m+1)*A(m,i,1)==i*count(m+1,i)
        assert (m+2)*A(m,i,2)==i*count(m+2,i)
        state={z:state.get(z+1,0)+state.get(z-1,0) for z in range(1,i+m+2)}
print('PASS reflection, step ratios and minors',pairs)
for m in range(1,101):
    for l in [1,2,5,13,47,100]:
        def g(x):return max(-l,min(x,l))
        assert sum(count(m,i)*i*g(i) for i in range(-m,m+1))==m*sum(count(m-1,i)*(g(i+1)-g(i-1)) for i in range(1-m,m))
print('PASS clipped first moment',600)
