"""Diagnostic only: double precision normal CDF, independent of RC1 routines."""
import numpy as np
from scipy.special import ndtr,log_ndtr
from math import inf
assert __debug__
def survival(x,s,h):
    # P(s*N+Laplace+Exp(h)>x)
    z=x/s
    def term(a):return np.exp(.5*(a*s)**2-a*x+log_ndtr(z-a*s))
    a=ndtr(-z); b=term(1); t=term(h)
    neg=a-np.exp(.5*s*s+x+log_ndtr(-z-s))
    both=a+(t-h*b)/np.where(h==1,1,1-h)
    both=np.where(h==1,a+(1+x-s*s)*b+s*np.exp(-z*z/2)/np.sqrt(2*np.pi),both)
    return (both+(a+t+h*neg)/(1+h))/2
def g(s,w):
    l=w*(2-w)*s/.801
    return np.log(l/(-np.expm1(-l)))/w-.00202
bins=[23,27,30,35,42,50,65,90,140,250,500,inf]
grid=[40000]
while grid[-1]<16000000:grid.append(min(16000000,(grid[-1]*1007+999)//1000))
s=np.array(grid[:-1])/1e6; z=s*s; top=(np.array(grid[1:])/1e6)**2
out=[]
for row in range(1,50):
    r=(row-1)/100; R=row/100; line=[]
    for a,A in zip(bins,bins[1:]):
        w=min(1,max(.4,.1+1.5*R+(.0 if a<=35 else .05 if a<=65 else .10)))
        p=1-w/2-.00001; d=p-R/w
        h=d+0*z if A==inf else (d*A+g(np.sqrt(A),w)+r*z/w-.007)/np.maximum(1,A-z+.0000011)
        h=np.clip(2*h,0,1.25)
        x=p*z+g(s,w)-.00254
        # Replace sqrt((j+1)Delta) by s. Lipschitz constant of h_theta is theta.
        prob=survival(x,s,h)+.000014*h*np.sqrt(2/np.pi)
        scale=1.004*.8/(.797*(1-1.00001/a))*np.sqrt(a/np.maximum(1e-10,a-top))
        q=np.where((top>=a)|(h<=0),1,np.minimum(1,prob*scale))
        assert np.all((q>=0)&(q<=1))
        keep=top<a-1 if row<=25 else np.ones_like(q,dtype=bool)
        line.append(.0016+((top-z)*np.exp(-r*z)*q)[keep].sum()+(.045 if row<=25 else 1e-12))
    out.append(line)
alt=np.array(out)
ref=np.loadtxt('checks/bridge/table.log')[:,1:]/1000
assert ref.shape==alt.shape==(49,11)
print('alt max',alt.max(),'through .43',alt[:43].max(axis=0))
print('min archived minus diagnostic',np.min(ref-alt),'at',np.unravel_index(np.argmin(ref-alt),ref.shape))
assert np.all(alt<ref)
np.savetxt('alt.csv',alt,delimiter=',',fmt='%.10f')
# Independent scalar integration of h against the Laplace law, then Gaussian.
from scipy.integrate import quad
from math import exp, sqrt, pi
def direct(x,s,h):
    def G(y):
        if y<0:return 1-h*exp(y)/(2*(1+h))
        if h==1:return (.75+y/2)*exp(-y)
        return exp(-h*y)/(1-h*h)-h*exp(-y)/(2*(1-h))
    return quad(lambda n:G(x-s*n)*exp(-n*n/2)/sqrt(2*pi),-12,12,
                points=[x/s] if abs(x)<12*s else [],epsabs=2e-13,epsrel=2e-13)[0]
errs=[abs(float(survival(x,s,h))-direct(x,s,h)) for h in (.005,.5,.995,1.,1.005,1.25)
      for x,s in [(-1,.04),(.2,.1),(2,1),(10,4),(110,16)]]
assert max(errs)<1e-10
print('30 scalar integral tests, max abs error',max(errs))
