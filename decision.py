"""DM32. Exact arithmetic checks, independent of the earlier gap solver."""
from fractions import Fraction as Q
from functools import cache
from math import comb
assert __debug__
bs=[Q(1,1000),Q(1,3),Q(9,10)]
ts=[Q(0),Q(1,5),Q(1,2),Q(9999,10000),Q(1)]
def maj(n,p):
    return sum(comb(n,k)*p**k*(1-p)**(n-k)*Q(1+(2*k>n),2) for k in range((n+1)//2,n+1))
def stop(n,p,q,t):
    @cache
    def value(k,j):
        u=p**j*(1-p)**(k-j)*t**(2*(n-k))
        v=q**j*(1-q)**(k-j)
        return min(u,v) if k==n else min(u,v,value(k+1,j)+value(k+1,j+1))
    return value(0,0)
def tree(n,y,z,weights,overlap):
    @cache
    def rec(m,w):
        if m==0:return min(w) if overlap else max(0,sum(w))
        vals=[]
        for sensor in (y,z):
            a=tuple(x*p for x,p in zip(w,sensor))
            b=tuple(x-u for x,u in zip(w,a))
            vals.append(rec(m-1,a)+rec(m-1,b))
        return min(vals) if overlap else max(vals)
    ans=rec(n,weights)
    rec.cache_clear()
    return ans
hits=0
for n in range(1,11):
    for b in bs:
        for t in ts:
            q=(1-b)/2
            old=1
            for p in ((1+b*t)/2,(1+b)/2):
                full=tree(n,(t*t,Q(1)),(p,q),(Q(1),Q(1)),True)
                assert full==stop(n,p,q,t) and full<=old
                old=full
                hits+=1
print('full vs deferred overlaps',hits)
hits=0
for n in range(1,8):
    for b in bs:
        for t in ts:
            for d in (Q(1,4),Q(2,3),Q(1)):
                x=(d*t,-d,-d*t,d)
                z=tuple((1+b*v)/2 for v in x)
                w=tuple(v*m/(2*(1+t)) for v,m in zip(x,(1,t,1,t)))
                adaptive=tree(n,tuple(v*v for v in x),z,w,False)
                majority=sum(u*maj(n,p) for u,p in zip(w,z))
                assert adaptive==majority==d*t*(maj(n,z[0])-maj(n,z[1]))/(1+t)
                hits+=1
print('reflected mixtures',hits)
# n=1, b=1/1000, a=1/2, L=1/4. Direct witness for the boundary.
a=Q(1,2); L=Q(1,4); b=bs[0]; G=b*a/2
slope=G/(a*(1+a)); curvature=6*a*(1+a)
K=slope**2/(2*curvature)
for j in range(1,101):
    pi=Q(j,100); t=a-pi*slope/curvature
    for C in (G/2,G,G*2):
        witness=t*(1-t)-C+pi*(C-b*t/2)
        assert witness>=L-C+pi*(C-G)+K*pi**2
print('one-reading boundary witnesses',300,'K',K)
