"""Rational margin checks, Theorem 15 quantitative refinement. Python 3."""
from fractions import Fraction as F
import math
if not __debug__:raise RuntimeError('Enable assertions')
L,H=F('13.8'),F('13.82')
def expmin(t):return sum(t**k/math.factorial(k) for k in range(30))
assert 71*H<1000 and 70*L>110
assert F('.15')*F('1.99')/F('.116')>F('2.57')
assert F('1.38')/F('.049')+F('1.39')/L<29
assert F('4.02')/L<10
assert 160+15 < F('.49')*1000*F('.30')*1000/H
assert 175/F('2.57')+1<70 and 175/F('3.96')+1/L<46
assert F('1.39')*71<99 and F('1.98')*70>131
assert F('2.01')*71<150 and 110*F('2.57')-71*F('1.39')>161
print('PASS reachable count pairs, old and new decisions')
assert F('.049')*(1-F('.116')/L)>F('.048')
assert F('.499')**2>F('.24')
assert (F('1.38')+70/490)**2/F('.048')<49
assert (1+46*H/490)**2/F('.24')<3*L
assert (F('1.38')**2+F('.00138')+F('.25'))/F('.048')<49
assert F('1.5')**2/F('.24')<3*L
assert 49+3+2==54
assert expmin(F(51,71))*F('.49')>1
assert expmin(51*L/110)*F('.04')>L
assert 51*L>110
assert 54+51==105 and F('.49')*L*1000>1
assert F('.012')/F('.30')==F('.04')
print('PASS prefix exponent 54, continuation exponent 51, gain exponent 106')
