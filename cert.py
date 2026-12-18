from fractions import Fraction as Q
from math import factorial
assert __debug__
def T(z,k):return sum(z**i/factorial(i) for i in range(k+1))
def I(x,a,m):return sum((-a)**j*x**(2*j+1)/((2*j+1)*factorial(j)) for j in range(m+1))
b=Q('.398941');c=Q('.398944');a=Q('.499999')
assert b*b*2*Q('3.14160')<Q(999999,1000000)
assert c*c*2*Q('3.14159')>Q(1000000,999999)
def lo(x):return b*I(x,Q('.5'),9)
def hi(x):return c*I(x,a,8)
def smin(x):return lo(x)+x*b*T(-x*x/2,9)
def smax(x):return hi(x)+x*c*T(-a*x*x,8)
p=Q('.857');q=Q('.88')
print('2ps(1)',float(2*p*smax(Q(1))), 'B',float(Q('.5')-p*lo(Q(1))))
assert 2*p*smax(Q(1))<1-Q(1,2000001)
assert Q('.5')-p*lo(Q(1))<Q('.2075')
for t in ['.74','.75','.76','.80','.943','.944']:
 x=Q(t);print(t,float(smin(x)),float(smax(x)),float(x*(Q('.5')-q*hi(x))),float(x*lo(x)))
assert b*q*T(-Q('.5'),9)>Q('.21')
print('M',lo(Q(1)))
assert smax(Q('.75'))<Q('.5')<q*smin(Q('.944'))
assert Q('.943')*(Q('.5')-q*hi(Q('.943')))>Q('.200008')
assert Q('.74')*lo(Q('.74'))>Q('.20')
assert Q('.9')*(1-Q('.9')**20)/Q('1.9')>Q('.4')>hi(Q(1))
assert 2*c<Q('.8')
assert Q('.8')*Q('.003')**2/2+Q(1,2)/T(Q(18),30)<Q('.000004')
assert Q('.21')*Q('.0065')**2/2>Q('.000004')
assert Q('.944')+Q('.0065')+Q('.001')<Q('.952')
assert Q('.75')-Q('.0065')>Q('.74')
assert Q('.952')**4/(2*(1-Q('.952')**2))<Q('4.4')
assert 1/(2*(1-Q('.8')**2))<Q('4.4')
assert Q('8.8')/(1-Q('4.4')/10**6)<9
assert Q('.37')*T(Q(-9),51)/2>Q('.000004')
print('PASS rational bounds')
assert Q('.75')*(Q('.5')-hi(Q('.75')))>Q('.1699')+Q('.000004')
# Both one-reading reconstructions on a rational grid
def valid(v):return 0<=v<=1
counts=[0,0,0]
for b0 in (Q(1,1000),Q(1,4),Q(1,2),Q(9,10)):
 for j in range(1,41):
    d=Q(j,40)
    for i in range(1,j+1):
        x=Q(i,40); gap=d-x; u=x*d
        l=(1+b0*x)/2;r=(1-b0*d)/2
        A=u+gap/b0; B=u-gap/b0
        assert A*(1-l)+B*l==x*x and A*(1-r)+B*r==d*d
        assert (valid(A) and valid(B))==(gap<=b0*min(u,1-u))
        if gap:
            U=(1+b0*u/gap)/2;V=(1-b0*(1-u)/gap)/2
            assert U*(1-x*x)+V*x*x==l and U*(1-d*d)+V*d*d==r
            assert (valid(U) and valid(V))==(gap>=b0*max(u,1-u))
        counts[0 if gap>=b0*max(u,1-u) else 1 if gap<=b0*min(u,1-u) else 2]+=1
print('Y simulates Z, Z simulates Y, neither',counts)
assert 2*p*smax(Q(1))<Q('.99981')<1-Q(1,2000001)
assert hi(Q(1))<Q('.4')
assert sum(counts)==3280
x,d,b0=Q('.74'),Q('.76'),Q('.001')
U=(1+b0*x*d/(d-x))/2
V=(1-b0*(1-x*d)/(d-x))/2
assert U==Q('.51406') and V==Q('.48906')
print('DM35 witness simulation',U,V)
