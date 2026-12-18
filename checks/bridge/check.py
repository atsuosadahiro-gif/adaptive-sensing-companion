"""Strict rational comparisons for DM25. No numerical quadrature in this file."""
from fractions import Fraction as Q
from math import factorial,comb
def bounds(t):
    x=Q(t)
    assert 0<=x<100
    a=sum(x**j/factorial(j) for j in range(181))
    return a,a+x**181/factorial(181)/(1-x/182)
def lo(x):return bounds(x)[0]
def hi(x):return bounds(x)[1]
l=Q('.00101'); pi=Q('3.14159')
assert Q('.8')**2*Q('3.14160')/2*Q(1501,1500)*hi(Q(4,4500))<Q('1.004')**2
assert Q('.398943')**2*2*pi>1
assert Q('.8')**2*2*pi>4
assert Q('.797')**2*4**1000<1000*comb(1000,500)**2
assert Q('.797')**2*4**1001<1001*comb(1001,500)**2
# Fourier bound after multiplication by sqrt(m)
assert Q('.799')**2>2/(pi*Q('.999998'))
assert Q('.799')*(1+Q(1,1499))+Q(40)/lo(90)<Q('.801')
assert Q('2.502')*l+Q('2.5')*l*l<Q('.00254')
assert 2*l+2*l*l<Q('.01')
assert Q('.0016')/l**2>1501
assert Q('.007')/l/(1+2*l)>6
assert Q('.4')*Q('1.6')*Q('4.79')/Q('.801')>hi('.51')
assert Q('4.79')**2<23
assert Q('.8')**2*2<(Q('1.5')*Q('.797')*Q('.956'))**2
assert 1-Q('1.00001')/23>Q('.956')
assert Q('.4')*Q('1.6')*Q('.04')/Q('.801')>Q('.03')
assert Q('.03')/(1-1/hi('.03'))>hi('.00202')
assert Q('.000014')*Q('.08')>l*l
assert 2*Q('.399')/(7*lo('24.5'))<Q(5,10**12)
assert 4/lo(64)<Q(1,10**12)
assert hi(2*l*Q('.47'))/(1-Q('.47')**2)<Q('1.29')
s=Q('.47'); p=Q('.74999'); d=Q('.24')
exponent=(s*p-s*s/2)*Q('11.5')+s*(p-d)*Q('9.89')+s*Q('.997')
tail=Q('1.5')*Q('1.29')/lo(exponent)/(s*(p-d))
print('tail ceiling x1e8',-(-tail*10**8//1))
assert tail<Q('.045')
assert Q('.799')*(1+Q(1,999))+Q(40)/lo(90)<Q('.8')
assert Q('.75')*4/Q('.801')>hi('.502')
assert Q('.997')<1-2*l
assert Q('15.21')>0 and lo('15.21')>4000000
assert hi('15.15')*Q('.197')<753000
assert Q('.797')*Q('.956')*Q('.99999')/hi('.00002')>Q('.753')
assert Q('31.41')/1999998<Q('.00002')
assert lo('3.3')>27
assert lo('15.705')*Q('.24975')>800000*Q('2.064')
assert Q('.49')*Q('2.064')>1
rows=[list(map(int,x.split())) for x in open('table.log')]
assert len(rows)==49
assert all(len(row)==12 and row[0]==10*(i+1) and min(row)>0 for i,row in enumerate(rows))
print('global maximum x1000',max(max(row[1:]) for row in rows))
assert max(max(row[1:]) for row in rows)<=2064
limits=[1345,1366,1409,1458,1498,1558,1620,1687,1746,1791,1852]
for j,(a,t,k) in enumerate(zip([23,27,30,35,42,50,65,90,140,250,500],
'3.136 3.296 3.402 3.556 3.738 3.913 4.175 4.5 4.942 5.522 6.215'.split(),limits)):
    observed=max(row[j+1] for row in rows[:43])
    print('a, observed, comparison limit x1000',a,observed,k)
    assert observed<=k
    assert lo(t)>a
    u=Q('.125')+Q('1.00001')*(Q('1.5')*Q(t)+Q('1.06'))/(4*a)
    if j:assert u*k/1000<Q('.24975')
    for r in (Q(0),Q('.43')):
        assert Q('.197')*(1-r*k/1000)>max(u-Q('.24975')*r,Q('1.00001')/(4*a))
print('PASS rational margins')
