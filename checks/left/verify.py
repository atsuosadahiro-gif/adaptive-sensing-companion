"""DM26. Exact rational arithmetic only. Run Python 3 with assertions enabled."""
from fractions import Fraction as Q
from math import comb,factorial
from functools import lru_cache
assert __debug__
@lru_cache(None)
def exp(x):
    x=Q(x)
    assert 0<=x<=30
    r=sum(x**j/factorial(j) for j in range(101))
    return r,r+x**101/factorial(101)/(1-x/102)
def low(x):return exp(x)[0]
def high(x):return exp(x)[1]
def report(key,x):print(key,x.numerator*10**8//x.denominator)
# detour around invalid legacy bound
assert Q('1.53')*high('1.33')<Q('5.8')<Q('1.54')*low('1.33')
l=Q(1000000,999999); lam=Q('.00101')
assert l/1000<lam and l*l<Q('1.00001')
for w,limit in [(4,9),(Q('.56'),Q('.657'))]:
    assert l/2+(w*l)**2/(2-(w*l)**2/10**6)<limit
    assert w*lam<1
t=Q('.56')
atan_lower=sum((-1)**j*t**(2*j+1)/(2*j+1) for j in range(8))
assert (Q(22,7)-2*atan_lower)/t<Q('3.79')
for n,y,b in [(1,'1.39','.15'),(1000,'8.3',5),(17000000,'18.04','15.03')]:
    assert low(y)>4*n and high(b)*(Q(y)+2)<4*n
assert Q('.657')*17+Q('3.79')<Q('15.03')
assert Q('.657')/1000+Q('3.79')<5
assert Q(9,1000)+Q(1,8)<Q('.15')
print('PASS small n, v<=17 and legacy correction')
for n in [1000,1001]:
    assert Q('.797')**2*4**n<n*comb(n,n//2)**2
# central upper from p(2j)*sqrt(2j+1) decreasing
assert 1001*comb(1000,500)**2<Q('.8')**2*4**1000
assert low('2.834')>17>high('2.833')
assert Q('31.41')/1999998<Q('.00002')
assert Q('31.41')*lam<Q('.034')
assert (1-Q('.001')**2)*Q('1.001')>1
assert Q('1.2')-Q('.034')>Q('1.001')
assert Q('.8')*(1+2*lam)<Q('.813')
assert Q('.8')*(Q(7,3)+4*lam)<Q('1.91')
assert Q('.8')**2*Q(1000,999)<Q('.813')**2
assert low(2)>Q('6.75')
J=Q(7,3)-2*lam
assert (1+lam)**2+(Q('16.2')+8*lam)/J+2*lam**2<Q('8.2')
assert Q('.797')*J*(1-lam)**2*2/(2+lam**2)>Q('1.85')*(Q('1.00001')+lam**2/17)**2
# unified D(v)
r=Q('1.5')
assert Q('.5')+(r*Q('2.834')+Q('.45'))/17<Q('.896')
assert Q(17)*(Q('8.5')+r*Q('2.833')+Q('.45'))**2>Q('.896')**2*high('8.2')
assert low(Q('4.1')*Q('.45')/3)*Q('.55')>1
assert r-Q('1.005')/2-Q('1.005')*(3*Q('2.834')+Q('.45'))/17>0
for x in [Q(0),Q(1,17)]:
    product=Q('1.85')*(1-Q('4.1')*x)*(Q('.5')+(r*Q('2.833')+Q('.45'))*x)*(1-Q('1.005')*Q('2.833')*x)
    report('time product lower x1e8',product)
    assert product>Q('.896')
assert Q('1.005')*Q('2.833')>Q('2.4')
assert r*Q('2.834')/17<Q('.251')
assert Q('.813')**2<Q('.67')
assert Q('.813')**2*high(2*Q('.251')*Q('2.4'))<Q('2.4')
assert Q('1.91')**2*high(2*Q('.251')*Q('2.4'))<Q('2.4')**3
assert Q('1.91')**2<Q('.55')**3*low(Q('1.35')*Q('2.833'))
assert Q('.896')/Q('.8')==Q('1.12')
print('PASS kernel and time comparison')
# tilted test
assert high('15.196')<3990000
assert Q('15.196')-Q('26.89')/2-Q('.00002')>Q('1.75')
assert low('1.75')>5
assert low(20)>4*17000000+1
assert 1-Q(20,34000000)>Q('.995')
assert Q('.5')+(r*Q('2.834')+Q('.5')+Q('.00002'))/17<Q('.8')
assert Q('.8')*lam**2+lam<Q('.002')
C=Q('.75')
assert C*high(Q('.002')+Q('.67')*Q('.251'))<1
assert Q('1.91')*C*high('.002')<low('.5')
assert 6*lam/17<Q('.001')
assert 2*(1-Q('.001')**2)>Q('1.999')
assert Q('1.59')*(Q('1.00001')+lam**2/17)<2*Q('.8')
assert Q('.797')**2>4*Q('.398')**2*Q('1.00001')
total=Q(0)
for j in range(24):
    a=Q(j,4); b=a+Q(1,4)
    f=min(a,1/high(max(0,b-1)))
    M=max(abs(a-1),abs(b-1))+lam
    term=f*(1-1/low(Q('1.59')*a))/high(M*M/Q('33.98'))
    total+=Q(term.numerator*10**14//term.denominator,10**14)
bound=Q('.398')*Q('.2479')*total/Q('.8')
assert Q('.2479')<Q('.25')-2*lam
report('J lower x1e8',bound)
assert bound>Q('.47')
ratio=C*low('1.75')*Q('.47')*Q('2.75')/5
report('Y ratio lower x1e8',ratio)
assert ratio>1
print('PASS signed comparison, 24 bins')
# DM24 interface and original DM17 time threshold
assert Q(20)**2/(4*17000000)<Q('.02')
assert Q(22)*(11+r*Q('3.09')-Q('.2'))**2>(64*Q('.896'))**2
assert high('3.09')<22
assert Q('1.85')*(1-Q('4.1')/22)*(Q('.5')+(r*Q('3.09')-Q('.2'))/22)*(1-Q('1.005')*Q('3.09')/22)>Q('.896')
assert Q('1.91')**4*64<22**3
assert high('1.75')<6
assert Q('1.999')*17>Q('33.98')
assert Q('1.2')/17<1
assert Q('1.5')*Q('2.834')<Q('4.26')
print('PASS DM17 threshold and DM24 interface')
