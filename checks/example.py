from fractions import Fraction as Q
from math import comb
b=Q(1,1000)
t=1-b/10
p,q=(1+b*t)/2,(1-b)/2
def gain(k):
    overlap=sum(comb(k,j)*min(t**(2*(3-k))*p**j*(1-p)**(k-j),q**j*(1-q)**(k-j)) for j in range(k+1))
    return t*(1-overlap)/(1+t)
fixed=list(map(gain,range(4)))
assert fixed[3]>max(fixed[:3])
assert p*(1-p)**2<q*(1-q)**2 and p**2*(1-p)>q**2*(1-q)
delta=t*(1-p)**2*(1-t**2)/(1+t)
print(*[int(10**9*x) for x in fixed+[delta]])
