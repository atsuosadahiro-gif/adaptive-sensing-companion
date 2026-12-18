"""DM30. Integer lower Darboux sums. No RC1 imports or output data."""
from decimal import Decimal as Dec,getcontext
from mpmath import iv
assert __debug__
iv.dps=45
getcontext().prec=45
D,E,H,S=iv.mpf,iv.exp,iv.ln,iv.sqrt
F=10**13
# For integer x/F, 45 significant decimal digits make the argument exact.
# exp is correctly rounded by Decimal. Move one full ulp down before flooring.
def lower(x):
    assert -20*F <= x <= 4*F
    return int((Dec(x).scaleb(-13).exp().next_minus()).scaleb(13))
def upper(x):
    assert -20*F <= x <= 0
    return int((Dec(x).scaleb(-13).exp().next_plus()).scaleb(13))+1
def floor(x):return int((x*F).a)
rows=[list(map(D,t.split())) for t in ['1.04 1.041 2.02 .119 .214','1.15 1.156 2.43 .214 .39','1.30 1.322 3.10 .39 .66','1.50 1.558 4.22 .66 1','1.80 1.939 6.53 1 1.4']]
def mesh(step):
    # units 10^-5
    for z in range(0,1200000,step):
        x=max(0,z-101); y=z+step+101
        f=[min(x*10**8,lower((b-y)*10**8)) for b in [108000,130000,160000,200000,260000,220000]]
        yield x,f,[(max(abs(x-p),abs(y-p))+101)**2 for p in [100000,160000]]
def sums(a,weights,grid,step):
    den=floor(a*D('1.999'))
    coeff=[floor(w*D('1.999')) for w in weights]
    vals=[0]*7
    for x,f,dist in grid:
        # exponent -M^2/(1.999a), rounded towards minus infinity
        u,v=[lower((-d*10**16)//den) for d in dist]
        h,j,k=[max(0,F-upper(-(x*t//100000))) for t in coeff]
        assert min(h,j,k)>=0
        for i in range(5):vals[i]+=u*h*f[i]
        vals[5]+=v*j*f[5]; vals[6]+=v*k*f[5]
    return [D(t)*398*step/(10**8*F**3) for t in vals]
def run(step,ratio):
    grid=list(mesh(step)); a=D(23); q=D('.76')
    best=[(10**20,-1)]*7
    def check(i,x):
        assert x>1,(a,i,x)
        best[i]=min(best[i],(int((x*10**8).a),n))
    for n in range(300):
        tail=a>800
        end=a*D(ratio)
        k=H(D('.625')) if tail else H((D('.5')+(H(end)*3/2+D('.45'))/end)/D('.8'))
        L=H(a)*3/2
        ws=[1/a,D('1.6')/a,D('.070001')+(L+D('.102'))/a]
        m=sums(a,ws,grid,step)
        for i,(d,l,b,x,y) in enumerate(rows):
            z=d+D('.003')
            R=z*E(1-z-D('.501')*(z*z-(1-D('1.2')/a)**2)/a)
            assert R*E(x)>1+x
            d0=H((1+y)/R)-k+D('.0001')
            g=L-d0
            assert g*(1-q)>-3*H(q)
            t=(D('.81')*l)**2; u=b/(D('.81')*l)
            assert t<u and u<q*a
            rhs=[E(t*g/a),S(t/u)*E(u*g/a),b*E(q*g)/(q*a)**D('1.5')]
            for cost in rhs:check(i,D('.998')*a*m[i]/(E(d0)*cost))
        for i in [5,6]:
            assert D('.898')+k>0 and a*ws[i-4]+D('.898')+k>1
            check(i,D('.91')*E(k-D('.6'))*a*m[i]/(a*ws[i-4]+D('.898')+k))
        if tail:
            print('step',step,'factor',ratio,'cells',n+1,'floor tail start',int(a.a),'lower x1e8 / index',best,flush=True)
            return
        a=end
    raise AssertionError
run(300,'1.02')
