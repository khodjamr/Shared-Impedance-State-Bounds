"""Certificate using the original Rayleigh power bound on a STRICT subset of port rows.
Run: python verify_port_bound.py. Exact proof on the native published-pattern reduction.
Numbering in displayed messages is CST numbering, 1..11.
"""
from verify_certificate import *
from itertools import combinations
def cin(a):return (a[0],-a[1])
def exterior(Lr,Li):
    k=len(Lr);ij=list(combinations(range(k),2))
    M=[[(Lr[i,j],Li[i,j]) for j in range(k)] for i in range(k)]
    # Negative second exterior power: its quadratic form equals minus det(T^H L T) on unit minors.
    return tuple(objs([[minus(cmul(M[i][l],M[j][k]),cmul(M[i][k],M[j][l])) for k,l in ij] for i,j in ij]).transpose(2,0,1))
def restricted_num(p,x,zr=zr,zi=zi):
    n=len(zr);ij=list(combinations(range(n),2))
    keep=[i for i in range(1,n) if i!=p]
    A=[[(zr[i,j]+(Q*R if i==j else 0),zi[i,j]+(Q*x[k] if i==j else 0)) for j in keep] for k,i in enumerate(keep)]
    vec=[]
    for free,other in ((0,p),(p,0)):
        w=bareiss([row.copy()+[(-zr[i,free],-zi[i,free])] for i,row in zip(keep,A)],True)
        det=w[0];u=[(0,0)]*n;u[free]=det
        for i,wi in zip(keep,w[1:]):u[i]=wi
        vec.append(u)
    v,w=vec
    return objs([cdiv(minus(cmul(v[i],w[j]),cmul(v[j],w[i])),det) for i,j in ij]).T
def inertia(Lr,Li):
    # Sylvester congruence: signs of LDL pivots are signs of consecutive ratios of leading minors.
    n=len(Lr);M=[[(Lr[i,j],Li[i,j]) for j in range(n)] for i in range(n)]
    s=1;pos=neg=0
    for k in range(1,n+1):
        f,g=bareiss([r[:k] for r in M[:k]])
        assert not g and f
        if s*f>0:pos+=1
        else:neg+=1
        s=1 if f>0 else -1
    assert (pos,neg)==(1,n-1);return M
def check_singlerows(M):
    # det([L a^H; a 0])=-det(L) a L^{-1} a^H; det L>0 from inertia (1,10).
    for p in range(1,11):
        def bordered(s):
            a=[(zr[p,j]+(R*Q if p==j else 0),zi[p,j]+(s*Q if p==j else 0)) for j in range(11)]
            d,g=bareiss([r+[cin(x)] for r,x in zip(M,a)]+[a+[(0,0)]])
            assert g==0;return d
        d,u,v=bordered(0),bordered(1),bordered(-1)
        aa=u+v-2*d;bb=u-v;cc=2*d   # twice the determinant polynomial
        assert aa>0 and bb*bb-4*aa*cc<0
def run():
    t=[Fraction('.0778'),Fraction('.0339')]
    B=[tuple(map(objs,k)) for k in O['native']]
    for f,(br,bi) in zip([Fraction('.078'),Fraction('.034')],B):
        Lr=f.denominator*br-f.numerator*D;Li=f.denominator*bi
        check_singlerows(inertia(Lr,Li))
    print("One-row tests: all real reactances pass all twenty separate necessary tests at 7.8% / 3.4%.",flush=True)
    L=[];U=[]
    for p,f,(br,bi) in zip((10,6),t,B):
        Lr=f.denominator*br-f.numerator*D;Li=f.denominator*bi
        inertia(Lr,Li);L.append(exterior(Lr,Li))
        print('Building nine-row restriction omitting CST port',p+1,flush=True)
        U.append(np.stack([restricted_num(p,[100 if (k>>j)&1 else -100 for j in range(9)]) for k in range(512)]))
    by,uni=all_controls(tuple(U),L)
    sums=[0,0]
    for c,y in by.items():
        hits,k=cover(y);sums=[a+b for a,b in zip(sums,hits)];print(' chart',c,'exclusions (A,B)',hits,'depth',k,flush=True)
    print('CERTIFIED: even the nine-row Rayleigh upper bounds exclude a common binary alphabet at',
          list(map(str,t)),'; leaves',sums,flush=True)
if __name__=='__main__':run()
