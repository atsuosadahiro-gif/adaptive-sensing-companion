"""Exact small path tests for the change of law and a reverse crossing bound."""
from fractions import Fraction as F
from math import comb
from itertools import product
assert __debug__
def count(k,i):
    return comb(k,(i+k)//2) if abs(i)<=k and (i+k)%2==0 else 0
def law(n):
    # e^-lambda rational. This test of identities needs no sensitivity restriction.
    u=F(9999,10000); M=(1+u*u if n%2==0 else 2*u)/(1-u*u)
    Q={}
    for path in product([-1,1],repeat=n):
        i=sum(path); weight=u**abs(i)
        for j in range(n+1):
            key=(i,path[n-j:])
            Q[key]=Q.get(key,0)+weight
    total=sum(v for (i,s),v in Q.items() if not s)
    for (i,s),mass in Q.items():
        j=len(s);k=n-j;r=i-sum(s)
        assert mass/total == (u**abs(i)/M/2**j)*(M*count(k,r)*2**j/total)
        if k:
            assert Q.get((i,(1,)+s),0)/mass==F(k+r,2*k)
    return len(Q)
print('suffix atoms',sum(law(n) for n in range(1,13)))
# Given S_k=i, every forward prefix ending at i is equiprobable.
# Count paths hitting a line at any positive prefix length.
def exp_lower(t):
    scale=10**70
    assert 0<t<2**20
    a=scale-int(-(-t*scale//2**20))
    for _ in range(20):a=a*a//scale
    return F(a,scale)
tested=nonzero=0
for L in map(F,['7','7.001','9.99','13.1','23.5']):
    c=L-F('.502')
    for d in map(F,['-.002','0','.002']):
        prev={}
        for k in range(1,121):
            nxt={}
            for i in range(-k,k+1,2):
                allpaths=count(k,i)
                hit=i<=-L+d*k
                num=allpaths if hit else prev.get(i-1,0)+prev.get(i+1,0)
                nxt[i]=num
                t=2*c*((i+c)/k-d)
                assert 0<=num<=allpaths
                if num and t>0:
                    assert F(num,allpaths)<=exp_lower(t)
                    nonzero+=1
                tested+=1
            prev=nxt
print('conditional states',tested,'nontrivial positive checks',nonzero)
