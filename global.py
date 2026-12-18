"""DM34. Rational constants and original-channel adaptive Bellman tests."""
from fractions import Fraction as Q
from math import comb,lcm
from functools import cache
assert __debug__
v=Q('.45')
assert Q('.671')**2>v
assert Q('1.0001')**2>Q(10001,10000)
assert Q(9999,10001)>Q('.9998')
assert 1-3*v/6>0
z=Q('1.60016')*Q('.671')*(1-Q('.9998')*v/6+v*v/40)
assert z<Q('.999')<1-Q(1,20003)
assert 1-v/2-Q(1,10**6)>0
assert Q('.896')>Q('.8')
print('4Z upper with rounded sqrt',z)
def oracle(n,b,t,d):
    x=d*t
    probs=[x*x,d*d,(1+b*x)/2,(1-b*d)/2]
    D=lcm(*(p.denominator for p in probs))
    p,q,u,w=[int(D*r) for r in probs]
    @cache
    def val(k,a,c):
        if not a or not c:return 0
        if not k:return min(a,c)
        return min(val(k-1,a*s,c*r)+val(k-1,a*(D-s),c*(D-r)) for s,r in [(p,q),(u,w)])
    ov=Q(val(n,1,1),D**n)
    val.cache_clear()
    return d*t*(1-ov)/(1+t)
def test(n,b):
    def F(t):return t**(2*n)*(2*n+1+2*n*t)
    def y(t):return t*(1-t**(2*n))/(1+t)
    def h(x):
        p=(1+b*x)/2
        return sum(comb(n,j)*p**j*(1-p)**(n-j)*Q(1+(2*j>n),2) for j in range((n+1)//2,n+1))-Q(1,2)
    def M(t,d):return d*t*(h(d*t)+h(d))/(1+t)
    def ratio(t):
        k=(n-1)//2
        deriv=b*(2*k+1)*comb(2*k,k)*(1-b*b*t*t)**k/(2*4**k)
        return (1-F(t))/(h(t)+h(1)+t*(1+t)*deriv)
    def bisect(fun):
        l=Q(0);r=Q(1)
        for i in range(52):
            m=(l+r)/2
            if fun(m)>=0:l=m
            else:r=m
        return l,r
    a,A=bisect(lambda t:1-F(t))
    s,S=bisect(lambda t:ratio(t)-1)
    assert 0<s<S<a<A and M(S,1)<M(a,1) and 2*M(A,1)<y(a)
    t0=(a+S)/2
    assert 0<ratio(t0)<1 and M(S,1)<M(t0,1)<M(a,1)
    trials=[(u,d,oracle(n,b,u,d),M(u,d)) for u in [Q(j,10) for j in range(11)]+[a,s,t0,1-b/100] for d in (Q(1,3),Q(9,10),Q(1))]
    for u,d,W,m in trials:
        if d==1 and u<=a:assert W==y(u)
        if u<=a:
            assert W<=d*y(u) and m>=d*d*M(u,1)
        for p in (Q(0),Q(1,2),ratio(t0),Q(1)):
            if u<=a:assert W-p*m<=y(u)-p*M(u,1)
            if u>a:assert W-p*m<=y(a)-p*M(a,1)
            if p==ratio(t0):assert W-p*m<=y(t0)-p*M(t0,1)
    return len(trials)*4
print('prescribed-probability comparisons',sum(test(n,b) for n in range(1,9) for b in [Q(1,1000),Q(1,10000)]))
