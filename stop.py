"""Independent upper bound for Q0 via erf. Also check RC1 displayed upward rounding."""
from mpmath import iv
assert __debug__
iv.dps=40
D,E,S=iv.mpf,iv.exp,iv.sqrt
C=D('.91')*E(D('.002'))
g=D('.141')
ceil=D('.9923190')
def q(t):
    # Integrate exp(-x^2/2.0001) on [0,1.69/sqrt(t)] by its series.
    x=D('1.69')/S(t)
    z=x*x/D('2.0001')
    p=D(1); u=D(1)
    for k in range(1,41):
        p=-p*z/k
        u+=p/(2*k+1)
        if k==24:orig=u
    return [D('.801')*x*b for b in (orig,u)]
endpoint=[C*E(g*D('.60')),C*E(4*g)*D('4.90')/8,C*D('4.90')*E(D('-1.498'))]
for den in (200,400):
    a=endpoint[:]
    for i in range(3*den//5,4*den):
        a.append(C*E(g*(i+1)/den)*q(D(i)/den)[den==400])
    assert all(v<ceil for v in a[:2]+a[3:])
    assert a[2]>ceil and a[2]<D('.9989252')
    print('finite mesh excluding terminal upper x1e10',max(int((v*10**10).b)+1 for v in a[:2]+a[3:]))
    print('denominator',den,'max upper x1e10',max(int((v*10**10).b)+1 for v in a))
