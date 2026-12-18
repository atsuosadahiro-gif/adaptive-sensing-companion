"""Exact rational log enclosures on a sample pair, not an optimizer claim."""
from fractions import Fraction as Q
assert __debug__
x,d,b=Q('.9968'),Q('.9972'),Q('.001')
n=1000000; r=1000
def logbracket(v):
    t=(v-1)/(v+1)
    assert abs(t)<1
    p=2*sum(t**k/k for k in range(1,22,2))
    e=2*abs(t)**23/(23*(1-t*t))
    return p-e,p+e
# Rows ordered by increasing log likelihood ratio.
Y=[logbracket((x/d)**2),logbracket((1-x*x)/(1-d*d))]
Z=[logbracket((1-b*x)/(1+b*d)),logbracket((1+b*x)/(1-b*d))]
def prefix(m,k,side):
    a=m*Y[0][side]+(n-r-m)*Z[0][side]
    return a+min(k,m)*(Y[1][side]-Y[0][side])+max(0,k-m)*(Z[1][side]-Z[0][side])
for count in (0,1,250000,499999,500000,750000,999999,1000000):
    reserve_y=count>=n//2
    m=count-r*reserve_y
    target=Q('1.45') if reserve_y else Q(-5)
    i,j=0,n-r
    while j-i>1:
        mid=(i+j)//2
        if prefix(m,mid,0)>=target:j=mid
        else:i=mid
    low,high=prefix(m,j,0),prefix(m,j,1)
    if reserve_y:
        assert target<=low<=high<=Q('1.90')
        assert low+r*Y[0][0]>0 and high+r*Z[0][1]<Q('-.05')
    else:
        assert target<=low<=high<=-4
        assert high+r*Z[1][1]<0 and low+r*Y[1][0]>Q('.05')
    assert low*10**6//1 == high*10**6//1
    print('Y count, Y failures, Z ones, prefix log ratio floor x1e6',count,min(m,j),max(0,j-m),low*10**6//1)
