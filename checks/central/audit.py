"""DM24. New directed-enclosure verifier, no DM23 imports. python audit.py [23|26]"""
import sys
from mpmath import iv
iv.dps=35
D,E,H,S=iv.mpf,iv.exp,iv.log,iv.sqrt
assert __debug__
def N(s):return [D(x) for x in s.split()]
def fl(x):return int(x.a)
def require(x,y,name):
    if not x>y: raise ValueError(name,str(x),str(y))
def low(x):return fl(x*10**7)
start=int(sys.argv[1]) if len(sys.argv)>1 else 23
assert start in (23,26)
v=D(start)
c,g,q=N('1.498 .141 .76' if start==23 else '1.51 .131 .7')
def L(x):return 3*H(x)/2
def K(x):return H((D('.5')+(L(x)+D('.45'))/x)/D('.8'))
require(D('1.40')-K(v),c,'delta')
require(g,(L(v)-c)/v,'rate')
require(D('26.89' if start==23 else '30.03'),v+H(v),'window')
require(H(D(3990000))+D('.51'),D('15.70502'),'A')
require(D('.00002'),D('31.41')/1999998,'nh')
C=D('.91')*E(D('.002'))
require(1,C*D('4.9')*E(-c),'end')
stop=[C*E(g*D('.60')),C*E(g*4)*D('4.90')/8]
# independent Gaussian integral: substitution z/sqrt(T), degree 24 in exponent
for i in range(120,800):
    r=D('1.69')/S(D(i)/200)
    z=r*r/D('2.0001')
    u=D(1)/49
    for j in range(23,-1,-1):
        u=1/D(2*j+1)-u*z/(j+1)
    stop.append(C*E(g*(i+1)/200)*D('.801')*r*u)
def ceiling7(x):
    return int((x*10**7).b)+1
print('mesh upper x1e7',max(map(ceiling7,stop)))
stop.append(C*D('4.90')*E(-c))
print('stop including V upper x1e7',max(map(ceiling7,stop)))
if start==23:
    require(D('.9923190'),max(stop[:-1]),'mesh ceiling')
    require(D('.9989252'),max(stop),'full ceiling')
for x in stop:require(1,x,'time')
pars=[N(s) for s in ('1.04 1.041 2.02 .119 .214','1.15 1.156 2.43 .214 .39','1.30 1.322 3.10 .39 .66','1.50 1.558 4.22 .66 1','1.80 1.939 6.53 1 1.4','1.60 1.681 4.90 0 0')]
lam=D('.00101')
for d,l,B,_,_ in pars:
    require(l+H(l),2*d-1,'bend')
    require(B,D('.8')*(l**3/3+l*(l+1)+4*lam*l*l),'moment')
    require(D('.81')*l,D('.8')*(l+2*lam),'mass')
require(D('.797')/(2*S(D('1.00001')+lam**2/v)),D('.398'),'density')
require(2/(D('1.00001')+2*lam**2/v),D('1.999'),'pair')
require(2*E(-lam)/(1+(E(lam)+E(-lam))/2),D('.998'),'N')
# integer lower/upper exp(-x), Horner degree 7 or 8, then eighth squaring power 256
F=10**14
def down(x):
    assert 0<=x<=16*F
    y=(x+255)//256
    a=b=F
    for i in range(7,0,-1):
        a,b=F-(y*b+i*F-1)//(i*F),F-y*a//(i*F)
    for _ in range(8):a=a*a//F
    return a
def up(x):
    assert 0<=x<=16*F
    y=x//256
    a=b=F
    for i in range(8,0,-1):
        a,b=F-(y*b+i*F-1)//(i*F),F-y*a//(i*F)
    for _ in range(8):b=(b*b+F-1)//F
    return b
# independently partition [0,12], width .004
mesh=[]
for j in range(3000):
    x=max(0,400*j-101)*10**9
    z=(400*j+501)*10**9
    fs=[]
    for bend in (108,130,160,200,260,220):
        t=z-bend*F//100
        fs.append(min(x,down(t) if t>=0 else F*F//up(-t)))
    mesh.append((x,fs,*[(max(abs(x-p),abs(z-p))+101*10**9)**2 for p in (F,16*F//10)]))
def moments(a,weights):
    coef=fl(D('1.999')*a*F)
    w=[fl(D('1.999')*t*F) for t in weights]
    acc=[0]*7
    for x,f,r,s in mesh:
        left=down(r//coef+1)*(F-up(x*w[0]//F))
        for j in range(5):acc[j]+=left*f[j]
        right=down(s//coef+1)*f[5]
        for j in (1,2):acc[4+j]+=right*(F-up(x*w[j]//F))
    return [D('.398')*t/(250*F**3) for t in acc]
worst=[(10**12,0)]*7
def record(j,z):
    require(z,1,('ratio',j,index))
    worst[j]=min(worst[j],(low(z),index))
index=0
while True:
    infinite=v>800
    top=v*D('1.025')
    k=H(D('.625')) if infinite else K(top)
    w=[1/v,D('1.6')/v,D('.070001')+(L(v)+D('1.6')-c)/v]
    vals=moments(v,w)
    for j,(d,l,B,alpha,beta) in enumerate(pars[:5]):
        y=d+D('.003')
        logR=H(y)+1-y-D('.501')*(y*y-(1-D('1.2')/v)**2)/v
        require(logR+alpha,H(1+alpha),('alpha',j))
        # strict slack in D fixed independently of v
        D0=H(1+beta)-logR-k+D('.0001')
        G=L(v)-D0
        require(G,-3*H(q)/(1-q),('time ratio',j))
        t=(D('.81')*l)**2
        u=B/S(t)
        require(u,t,'ordered');require(q*v,u,'ordered')
        lower=H(D('.998')*v*vals[j])-D0
        for cost in (t*G/v,u*G/v+H(t/u)/2,q*G+H(B)-L(q*v)):
            record(j,E(lower-cost))
    for j in (5,6):
        record(j,D('.91')*E(k-D('.6'))*v*vals[j]/(v*w[j-4]+1+c-D('1.6')+k))
    if infinite:break
    v=top; index+=1
print('v start, cells, floor(last a)',start,index+1,fl(v))
print('minima (floor x1e7, zero-based cell)',worst)
