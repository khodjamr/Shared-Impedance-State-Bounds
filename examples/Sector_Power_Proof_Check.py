"""Independent checker for a sector-power state-count theorem (Python 3.9+).
Run: python Sector_Power_Proof_Check.py

Positions (in wavelengths): feed (0.12,0); four loads at the cardinal points
of the radius-0.62 circle in E,N,W,S order. Each normalized load is 0.20+i*x,
-2 <= x <= 2. The sectors are +/-30 degrees about 0 and 90 degrees.
Every power is divided by supplied power, including dissipation, and the
two modes have independent codewords but use one common set of reactances.

This program reproduces the theorem without an optimizer, binary floating
point, third-party dependencies, or external data. In I(l,h), the true real
number lies in [l/10**30,h/10**30]. Bernstein basis transformations use
exact fractions; caps printed below are upper bounds for the polynomial
sign test, not upper bounds in sector-power units.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import comb, factorial, isqrt

S=10**30
if not __debug__: raise RuntimeError("Run without -O; rigorous checks use assertions.")
def up(x,y): return -((-x)//y)
class I:
    __slots__=('l','h')
    def __init__(self,l,h):self.l,self.h=l,h
    def __add__(a,b):
        b=val(b);return I(a.l+b.l,a.h+b.h)
    __radd__=__add__
    def __neg__(a):return I(-a.h,-a.l)
    def __sub__(a,b):return a+(-val(b))
    def __rsub__(a,b):return val(b)+(-a)
    def __mul__(a,b):
        if isinstance(b,int):return I(min(a.l*b,a.h*b),max(a.l*b,a.h*b))
        b=val(b);v=[a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h]
        return I(min(v)//S,up(max(v),S))
    __rmul__=__mul__
    def __truediv__(a,b):
        if isinstance(b,int) and b>0:return I(a.l//b,up(a.h,b))
        b=val(b);assert b.l>0 or b.h<0
        return a*I((S*S)//b.h,up(S*S,b.l))
    def sqrt(a):
        assert a.l>=0
        k=isqrt(a.h*S)
        return I(isqrt(a.l*S),k+(k*k<a.h*S))
    def pad(a,n):return I(a.l-n,a.h+n)
def val(z):
    if isinstance(z,I):return z
    q=Q(z);return I((q.numerator*S)//q.denominator,up(q.numerator*S,q.denominator))
o=val(1);z0=val(0)
def absup(z):return max(abs(z.l),abs(z.h))
def atan_small_inv(k):
    # Alternating remainder, 0 < 1/k <= 1/5.
    t=val(Q(1,k));v=t;s=z0
    for n in range(32):s+=v/(2*n+1);v=-v*t*t
    return s.pad(absup(v/65))
pi=16*atan_small_inv(5)-4*atan_small_inv(239)
def logpos(x):
    t=(x-1)/(x+1);assert absup(t)*4<=3*S
    v=t;u=t*t;s=z0
    for n in range(110):s+=v/(2*n+1);v=v*u
    return (2*s).pad(5*absup(v/221))
# Composite trapezoid on the tail of 1/t:
# 0 <= gamma-(H_n-log(n)-1/(2n)) <= (n^-3+1/(2n^2))/6.
nE=2**18
H=I(sum(S//k for k in range(1,nE+1)),sum(up(S,k) for k in range(1,nE+1)))
gbase=H-18*logpos(val(2))-val(Q(1,2*nE))
gamma=I(gbase.l,gbase.h+val(Q(1,6*nE**3)+Q(1,12*nE**2)).h)
def sincos(t):
    assert absup(t)<=8*S
    v=-t*t;c=sc=o;s=ss=t
    for n in range(1,36):
        c=c*v/((2*n-1)*(2*n)); sc=sc+c
        s=s*v/((2*n)*(2*n+1)); ss=ss+s
    return ss.pad(val(Q(8**72,factorial(72))).h),sc.pad(val(Q(8**71,factorial(71))).h)
def hankel(t):
    u=t*t/4;term=o;j=o;hs=z0;acc=z0
    for n in range(1,51):
        term=-term*u/(n*n);hs+=o/n;j+=term;acc+=term*hs
    nt=term*u/(51*51)
    assert u.h*4 < S*51*51
    j=j.pad(2*absup(nt));acc=acc.pad(2*absup(nt*(hs+1)))
    return j,(o*2/pi)*((logpos(t/2)+gamma)*j-acc)

# Complex rectangular intervals are pairs of I objects.
zero=(z0,z0);one=(o,z0)
def plus(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[0],-a[1]
def times(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def ccon(a):return a[0],-a[1]
def norm2(a):return a[0]*a[0]+a[1]*a[1]
def ident_diag(n,v):return [[v if i==j else zero for j in range(n)] for i in range(n)]
pts=[(Q('0.12'),0),(Q('0.62'),0),(0,Q('0.62')),(-Q('0.62'),0),(0,-Q('0.62'))]
Z=ident_diag(5,one);D=ident_diag(5,one);Bs=[ident_diag(5,(val(Q(1,6)),z0)) for _ in range(2)]
R=val(Q(1,5));panels=512
def kernels():
    angles=[]
    for m in range(2):
        angles.append([sincos(pi*val(Q(m,2)-Q(1,6)+Q(l,3*panels))) for l in range(panels+1)])
    for i in range(1,5):
        D[i][i]=plus(one,(R,z0))
        for j in range(i):
            dx=pts[i][0]-pts[j][0];dy=pts[i][1]-pts[j][1]
            zz=2*pi*val(dx*dx+dy*dy).sqrt();Sx,Sy=2*pi*val(dx),2*pi*val(dy)
            re,im=hankel(zz);Z[i][j]=Z[j][i]=(re,im);D[i][j]=D[j][i]=(re,z0)
            for m in range(2):
                r=s=z0
                for l,(si,co) in enumerate(angles[m]):
                    v,w=sincos(Sx*co+Sy*si);weight=1 if l in (0,panels) else (4 if l%2 else 2)
                    r+=weight*w;s+=weight*v
                # Componentwise Simpson remainder, using electrical diameter < 8.
                width=pi/3;err=o
                for _ in range(5):err*=width
                err=(err*(8**4+6*8**3+7*8**2+8))/(pi*(360*panels**4))
                v=((r/(18*panels)).pad(err.h),(s/(18*panels)).pad(err.h))
                Bs[m][i][j]=v;Bs[m][j][i]=ccon(v)

# Leibniz determinants, not the elimination algorithm used in the first check.
perm=[(p,(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))) for p in permutations(range(4))]
def det(A):
    d=zero
    for p,sign in perm:
        a=times(times(A[0][p[0]],A[1][p[1]]),times(A[2][p[2]],A[3][p[3]]))
        d=plus(d,a if sign==1 else neg(a))
    return d
@lru_cache(None)
def moments(xs):
    A=[list(r[1:]) for r in Z[1:]]; rhs=[neg(r[0]) for r in Z[1:]]
    for i,x in enumerate(xs):A[i][i]=plus(A[i][i],(R,val(x)))
    w=[det(A)]
    for k in range(4):
        B=[row[:] for row in A]
        for i in range(4):B[i][k]=rhs[i]
        w.append(det(B))
    def qform(M):
        a=z0
        for i in range(5):
            a+=M[i][i][0]*norm2(w[i])
            for j in range(i):a+=2*times(times(ccon(w[i]),M[i][j]),w[j])[0]
        return a
    # Only the optional perturbation check uses element 3: the squared norm
    # of the two determinant-cleared currents on the changed (N,W) loads.
    return qform(D),qform(Bs[0]),qform(Bs[1]),norm2(w[2])+norm2(w[3])

# Exact Lagrange-to-Bernstein transforms for a degree-d polynomial known at j/d.
@lru_cache(None)
def lin(d):
    if not d:return [[Q(1)]]
    B=[[Q(0)]*(d+1) for _ in range(d+1)]
    for j in range(d+1):
        p=[Q(1)]
        for h in range(d+1):
            if h==j:continue
            new=[Q(0)]*(len(p)+1)
            for k,v in enumerate(p):
                new[k]-=v*Q(h,j-h);new[k+1]+=v*Q(d,j-h)
            p=new
        for i in range(d+1):B[i][j]=sum(p[k]*Q(comb(i,k),comb(d,k)) for k in range(i+1))
    return B
def loc(a,b,d,i):return Q(a)+(Q(b)-Q(a))*Q(i,d) if d else Q(a)
def coeff(ampl,vals):
    # Exact rational linear transformation of an interval array.
    l=h=Q(0)
    for c,z in zip(ampl,vals):
        l+=c*(z.l if c>=0 else z.h);h+=c*(z.h if c>=0 else z.l)
    return I(l.numerator//l.denominator,up(h.numerator,h.denominator))
@lru_cache(None)
def restrict(d,i,box,num):
    # Bernstein restriction by the blossom weights; entries >=0, sum 1.
    v=Q(box,num);w=Q(box+1,num); poly=[Q(1)]
    for a in [v]*(d-i)+[w]*i:
        p=[Q(0)]*(len(poly)+1)
        for j,c in enumerate(poly):p[j]+=(1-a)*c;p[j+1]+=a*c
        poly=p
    assert sum(poly)==1 and min(poly)>=0
    return poly
def getupper(bounds,m,tau,boxes,uniform=False):
    records=[];tau=val(tau)
    for word in product((0,1),repeat=4):
        if uniform and word!=(1,1,1,1):continue
        p=2*word.count(0);q=2*word.count(1); vv=[]
        for i in range(p+1):
            a=loc(*bounds[0],p,i);row=[]
            for j in range(q+1):
                b=loc(*bounds[1],q,j);v=moments(tuple(b if k else a for k in word))
                row.append(v[m+1]-tau*v[0])
            vv.append(row)
        st=[[coeff(u,[vv[k][j] for k in range(p+1)]) for j in range(q+1)] for u in lin(p)]
        root=[[coeff(y,row).h for y in lin(q)] for row in st]
        worst=-10**100
        for bx in range(boxes):
            for x in range(p+1):
                w=restrict(p,x,bx,boxes)
                tmp=[sum(vv*r[j] for vv,r in zip(w,root)) for j in range(q+1)]
                for by in range(boxes):
                    for y in range(q+1):
                        worst=max(worst,sum(vv*a for vv,a in zip(restrict(q,y,by,boxes),tmp)))
        worst=Q(worst,S)
        records.append(worst)
    return max(records)
def print_bound(label,value,cap):
    assert value<Q(cap),label
    print(label,': upper <',cap)
if __name__=='__main__':
    kernels()
    for m,x,lb,ub in [(0,(2,0,0,0),'0.4061018','0.4061020'),(1,(-1,2,2,-1),'0.3065729','0.3065732'),(1,(0,2,0,0),'0.2507468','0.2507471')]:
        v=moments(x);h=v[m+1]/v[0];assert h.l>val(lb).h and h.h<val(ub).l
        print('sector',90*m,'word',x,':',lb,'< h <',ub)
    print_bound('binary with a level <= -1/2, sector 0 deg',getupper((('-2','-0.5'),('-2','2')),0,'0.39',2),'-0.0270')
    print_bound('binary with both levels >= -1/2, sector 90 deg',getupper((('-0.5','2'),('-0.5','2')),1,'0.292',4),'-0.0239')
    print_bound('one state, sector 90 deg',getupper((('-2','2'),('-2','2')),1,'0.18',2,True),'-0.0244')
    print_bound('one state, sector 0 deg',getupper((('-2','2'),('-2','2')),0,'0.39',2,True),'-0.2999')
    # Predict whether merging 1.98 into 2 can retain the 30% specification.
    # Gershgorin gives D_PP >= .97 I; do not use any post-merge current here.
    for i in range(1,5):
        assert D[i][i][0].l-sum(absup(D[i][j][0]) for j in range(1,5) if j!=i)>val('0.97').h
    T=Q('1.98');v=moments((-1,T,T,-1))
    h=v[2]/v[0];change=(v[3]/(val('0.97')*v[0])).sqrt()*val(2-T)
    assert h.l>val('0.30658').h and change.h<val('0.0055').l
    print('Optional pre-merge certificate: h_90 > 0.30658; |change in h_90| < 0.0055.')
    print('PASS: exactly 2 at (0.18,0.18), exactly 3 on the stated higher-power rectangle.')
