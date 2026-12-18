"""DM35 rational checks. No special-function evaluations."""
from fractions import Fraction as Q
from math import factorial
assert __debug__
def series(x,n):
    return sum(x**j/factorial(j) for j in range(n+1))
v=Q('.56')
assert Q('.74834')**2>v
assert Q('.39901')**2*2*Q('3.14159')>Q(450000,449999)
assert Q('.99999')*v>Q('.55999')
assert series(Q('.55999')/2,6)*Q('.756')>1
bound=2*Q('.39901')*Q('.74834')*(1-Q('.55999')/6+v*v/40+Q('.756'))
assert bound<Q('.998')<1-Q(1,900001)
assert 1-3*v/6>0 and Q('.9')*(1-Q('.9')**20)/Q('1.9')>Q('.4')
print('derivative upper',bound)
# n=10^6 b=.001. Central mass and logarithm bounds.
n=10**6; N=n-1;k=(N-1)//2
assert (Q('.797')*N/2000)**2>Q('.39849')**2*(N-1)
assert (Q('.8')*N/2000)**2<Q('.40001')**2*(N-1)
assert Q('.49999')<Q(k,n)<Q(k,n-1)<Q('.500001')
def integ(x,a,m):
    return sum((-a)**j*x**(2*j+1)/((2*j+1)*factorial(j)) for j in range(m+1))
def lo(x):return Q('.39849')*integ(x,Q('.500001'),3)
def hi(x):return Q('.40001')*integ(x,Q('.49999'),2)
# decreasing bracket on each mesh cell by positivity of cubic Taylor polynomial
assert 1-Q('.500001')-Q('.500001')**3/6>0
M=max(Q(j+1,1000)*(Q('.5')-lo(Q(j,1000))) for j in range(1000))
assert M<Q('.171') and Q('.5')-lo(Q(1))<Q('.1592')
u=max(Q(3,13)*(1-lo(Q(1))), (10*Q('.171')+3*Q('.1592'))/13)
assert u<Q('.1683')
x,d=Q('.74'),Q('.76')
# Affinity per reading <= 1 - (d-x)^2/2 by unit-circle chord
assert n*(d-x)**2/2==200 and series(Q(200),4)>10**6
l=x*d/(x+d)*(1-hi(x)-hi(d)-Q(1,10**6))
assert l>Q('.1692')
print('mesh upper ceil x1e7',int(M*10**7)+1)
print('uncontracted upper ceil x1e7',int(u*10**7)+1)
print('contracted lower floor x1e7',int(l*10**7))
assert x*d/(x+d)*(lo(x)+lo(d))>Q('.20')
print('contracted majority gain above 0.20, so the price 0.10 witness works for all p')
