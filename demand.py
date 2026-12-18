"""DM33 exact rational local checks. No floating decisions."""
from fractions import Fraction as Q
from math import comb
from functools import cache
assert __debug__
def root(n):
    s=2**96
    lo=0;hi=s
    while hi-lo>1:
        i=(lo+hi)//2
        if i**(2*n)*((2*n+1)*s+2*n*i)<=s**(2*n+1):lo=i
        else:hi=i
    return Q(lo,s)
def test(n,b):
    q=(1-b)/2
    def y(t):return t*(1-t**(2*n))/(1+t)
    def yp(t):return (1-t**(2*n)*(2*n+1+2*n*t))/(1+t)**2
    def r(p):
        return sum(comb(n,j)*p**j*(1-p)**(n-j)*Q(1+(2*j>n),2) for j in range((n+1)//2,n+1))
    def g(t):return t*(r((1+b*t)/2)-r(q))/(1+t)
    def gp(t):
        p=(1+b*t)/2
        deriv=sum(comb(n,j)*p**j*(1-p)**(n-j)*(j/p-(n-j)/(1-p))*Q(1+(2*j>n),2) for j in range((n+1)//2,n+1))
        return (r(p)-r(q))/(1+t)**2+b*t*deriv/(2*(1+t))
    def oracle(t):
        p=(1+b*t)/2
        @cache
        def overlap(k,j):
            stop=min(p**j*(1-p)**(k-j)*t**(2*(n-k)),q**j*(1-q)**(k-j))
            return stop if k==n else min(stop,overlap(k+1,j)+overlap(k+1,j+1))
        return t*(1-overlap(0,0))/(1+t)
    a=root(n)
    assert yp(a)>=0 and yp(a+Q(1,2**96))<0
    A=2*n*(2*n+1)*a**(2*n-1)/(1+a)
    slope=A/gp(a)**2
    for k in (32,40,48):
        h=Q(1,2**k); t=a-h; C=g(t)
        pi=yp(t)/gp(t)
        assert 0<pi<1 and oracle(t)==y(t) and y(t)>C
        for u in (a,t-h,t-h/2,t+h/2, Q(1),Q(0)):
            assert oracle(u)-pi*g(u)<y(t)-pi*C
        for side in (-1,1):
            other=pi*(1+Q(side,4))
            u=t-side*h/4
            assert y(u)-C+other*(C-g(u))>y(t)-C
        # The dyadic surrogate is used only as a diagnostic for Taylor scaling.
        gap=g(a)-C
        assert abs(pi/(slope*gap)-1)<Q(1,10**6)
        assert abs(2*(y(a)-y(t))/(slope*gap**2)-1)<Q(1,10**6)
for n in range(1,9):
    for b in [Q(1,1000),Q(1,10000)]:test(n,b)
print('PASS 48 interior prices, 288 competing priors, 96 competing probabilities')
for b in (Q(1,1000),Q(1,10000)):
    for j in range(-4,13):
        C=b/4-j*b*b/64
        p=max(Q(0),min(Q(1),Q(j,8)))
        def D(u):return u*C+max(0,(1-u*b/2)**2/4-C)
        for i in range(101):
            u=Q(i,100)
            assert D(u)>=D(p) and (D(u)==D(p))==(p==u)
print('PASS 34 one-reading prices, 3434 probability comparisons')
