"""DM38. Exact comparisons for the strict purchase probability gap."""
from fractions import Fraction as Q
from math import factorial
assert __debug__
def T(x,m):return sum(x**i/factorial(i) for i in range(m+1))
def expupper(x,m=80):
    return T(x,m)+x**(m+1)/factorial(m+1)/(1-x/(m+2))
def I(x,a,m):return sum((-a)**j*x**(2*j+1)/((2*j+1)*factorial(j)) for j in range(m+1))
def lo(x):return Q('.398941')*I(x,Q('.5'),9)
def hi(x):return Q('.398944')*I(x,Q('.499999'),8)
def sm(x):return lo(x)+x*Q('.398941')*T(-x*x/2,9)
def sp(x):return hi(x)+x*Q('.398944')*T(-Q('.499999')*x*x,8)
assert __debug__
L=Q('13.8'); H=Q('13.82'); n=10**6
assert expupper(L)<n<T(H,80)
assert (x:=1-Q('.048')/L)>Q('.9965')
assert Q('.85715')*sp(Q(1))<Q('.5')<Q('.8671')*sm(x)
assert Q('.398941')*T(-Q('.5'),9)>Q('.24')
assert 2*Q('.85715')**2*Q('.24')>Q('.34')
assert Q('.30')*Q('.34')*Q('.013')>Q('.0013')
assert Q('.31')**2>Q('.096')
assert (1+6/L)/2<Q('.718')
assert 2*H*(H+6)/n<Q('.024')**2
assert Q('.5')/T(6,20)<Q('.00125')
assert Q('.13')*(Q('.31')+Q('.024'))**2*Q('.718')+Q('.00125')<Q('.012')
assert Q('.205')/2*Q('.343')**2>Q('.012')
assert x-Q('.000343')>Q('.996')
assert Q('.996')/(2-Q('.996'))>Q('.99')
assert Q('.99')/4>Q('.247')
assert Q('.205')/2*Q('.247')*Q('.69')**2>Q('.012')
assert Q('.343')+Q('.69')/Q('1.99')<Q('.69')
assert Q('.69')*H/1000<Q('.010')
assert 1-Q('.058')/L>Q('.995')
assert Q('.025')*Q('1.995')>Q('.049')
assert Q('.15')**2/(2*Q('.049'))<Q('.23')
assert 2*Q('.23')/(1-Q('.23')*H/n)<Q('.47')
assert Q('.49')/2>Q('.012')
print('PASS localization and separation')
assert 2*Q('.69')/Q('.995')<Q('1.39')
assert Q('.15')*Q('1.99')*L/Q('.116')>35
assert 2*Q('.69')*H/(1000*Q('.049'))<Q('.39')
assert Q('1.99')/Q('1.001')>Q('1.98')
assert 2/Q('.999')<Q('2.01')
assert (Q('.5')*1000-Q('1.001'))*Q('.30')>100
assert Q('1.39')*Q('1.001')<Q('1.45')
assert Q('1.98')-Q('1.9')>Q('.05')
assert 5-4>Q('.4') and Q('1.9')-Q('1.45')>Q('.4')
assert Q('2.01')*Q('1.001')<4 and 35-5>Q('.05')
assert Q('.49')*Q('.05')>Q('.02')
print('PASS two block switches')
a=Q('.85815'); b=Q('.85835')
left=1-Q('.048')/H; right=1-Q('.035')/L
assert a*sm(right)>Q('.5') and b*sp(left)<Q('.5')
z=Q('.9975'); y=Q('.9965')
lb=z*(Q('.5')-a*hi(z))-Q('.012')/n
ub=y*(Q('.5')-b*lo(y))+(Q('.5')-b*sm(y))*Q('.001')
assert Q('.5')-b*sm(y)>0
assert 1-Q('.035')/H<z
assert lb>Q('.20707')>Q('.20702')>ub
print('J_F(.85815) lower floor x1e9',int(lb*10**9))
print('J_A(.85835) upper ceiling x1e9',int(ub*10**9)+1)
