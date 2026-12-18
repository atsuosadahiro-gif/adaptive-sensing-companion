"""DM25. DM20 time bounds, new closed form for the convolution and new cutoffs."""
from math import isqrt
from functools import lru_cache
import numpy as np
F=10**12
def ceil(a,b):return -(-a//b)
def mul(a,b):return ceil(a*b,F)
def div(a,b):return ceil(a*F,b)
def sqrtup(a):return isqrt(a*F)+1
def expup(x):
    assert x>=0
    q=10**32
    a=ceil(q*F*2**36,F*2**36+x)
    for k in range(36):a=ceil(a*a,q)
    return ceil(a*F,q)
@lru_cache(200000)
def expdown(x):
    q=10**32
    a=q-x*q//(F*2**36)-1
    assert a>0
    for k in range(36):a=a*a//q
    return a*F//q
def shift(L,w):
    mean=div(F-expdown(L),L)
    a,b=0,10000
    while b-a>1:
        j=(a+b)//2
        if expdown(w*j//1000)>=mean:a=j
        else:b=j
    return a*(F//1000)-202*F//100000
G=10**8
N=10**9
M=14000
def table(h):
    # h = rate * F. Direct two-exponential formula, envelopes at scale 10^24.
    Z=10**24
    def powers(t):
        lo=hi=Z
        a,b=expdown(t),expup(t)
        for j in range(M+1):
            yield lo,hi
            lo=lo*a//F
            hi=ceil(hi*b,F)
    minus=[]; plus=[]
    assert h%500==0
    for j,((l,u),(v,w)) in enumerate(zip(powers(F//500),powers(h//500))):
        minus.append(Z-h*l//(2*(F+h)))
        if h==F: y=ceil((750+j)*u,1000)
        elif h<F: y=ceil(F*F*w,F*F-h*h)-h*l//(2*(F-h))
        else: y=ceil(h*u,2*(h-F))-F*F*v//(h*h-F*F)
        assert y>0
        plus.append(min(Z,y))
    return np.array([ceil(x*G,Z) for x in minus[::-1]+plus[1:]],dtype=np.int64)

def tables():
    g=np.stack([table(k*F//200) for k in range(1,251)])
    assert np.max(g)<=G
    return g
@lru_cache(None)
def setup(step,den):
    js=list(range(-7*den+1,7*den+1))
    masses=np.array([ceil(398943*expup((2*j-1)**2*F//(8*den**2))*N,10**6*F*den)+ceil(N,60*den**3) for j in js],dtype=np.int64)
    assert int(masses.sum())<2*N
    s=40000; grid=[]
    while s<16000000:
        b=min(16000000,ceil(s*(1000+step),1000))
        grid.append((s,b))
        s=b
    assert 10**6%den==0
    noise=np.array([[j*(s if j<0 else b+14)*(10**6//den) for j in js] for s,b in grid],dtype=np.int64)
    return grid,noise,masses
@lru_cache(None)
def sh(s,W):
    w=W*F//1000
    L=w*(2*F-w)*s//(F*801000)
    return shift(L,w)
@lru_cache(None)
def inputs(i,j,W,step,den):
    grid,noise,masses=setup(step,den)
    p=F-W*F//2000-F//100000
    tmp=[]; disc=[]
    for s,b in grid:
        t=s*s
        tmp.append(p*t//F+sh(s,W)-254*F//100000)
        disc.append(expup(t*i//1000))
    ix=(np.array(tmp,dtype=np.int64)[:,None]-noise)//(F//500)
    assert ix.min()>=-M
    return np.minimum(ix,M)+M,disc
@lru_cache(None)
def factor(lo,step,den):
    grid,noise,masses=setup(step,den)
    def f(b):
        if b*b>=lo*F:return 0
        return mul(div(800*F,797*F-ceil(797*100001*F,100000*lo)),sqrtup(div(lo*F,lo*F-b*b)))
    return [mul(1004*F//1000,f(b)) for s,b in grid]
def cert(i,j,W,lo,hi,step=7,den=40):
    grid,noise,masses=setup(step,den)
    fac=factor(lo,step,den)
    ix,disc=inputs(i,j,W,step,den)
    w=W*F//1000
    d=F-w//2-F//100000-ceil(j*F,W)
    assert 400<=W<=1000 and d>=-F//5
    gv=0 if hi==0 else sh(isqrt(hi*F),W)
    hs=[]
    for s,b in grid:
        t=s*s
        h=d if hi==0 else ((d*hi+gv+i*t//W-7*F//1000)*F//max(F,hi*F-t+1100000))
        hs.append(min(250,400*h//F))
    idx=np.array(hs,dtype=np.int64)
    means=H[np.maximum(0,idx-1)[:,None],ix]@masses
    total=40000**2+1
    for (s,b),dsc,h,a,m in zip(grid,disc,hs,fac,means):
        if j<=250 and b*b>=(lo-1)*F:
            assert 100*s*s>=93*min(256,lo)*F
            break
        if a: assert lo*F-s*s>F//100
        prob=F
        if a and h>0: prob=min(F,mul(a,ceil(F*int(m),G*N)+5))
        total+=mul(b*b-s*s,mul(dsc,prob))
    return total+(45*F//1000 if j<=250 else 0)
bins=[23,27,30,35,42,50,65,90,140,250,500,0]
