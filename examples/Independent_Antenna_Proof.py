"""A three-state certificate for two transmitting modes of a published antenna.

Usage: python Independent_Antenna_Proof.py  (Python 3.9+, standard library).
Use --full-sphere to also integrate the complete radiation resistance matrix.
Source model: S. J. Orfanidis, Electromagnetic Waves and Antennas, chapter 25,
Example 25.5.1 and Eqs. (25.5.4),(25.5.8)-(25.5.9):
https://eceweb1.rutgers.edu/~orfanidi/ewa/ch25.pdf
The loads and sector specifications are new; the model is the published
sinusoidal-current description, not measured embedded-element data. Each
parasitic port has a fixed 1 ohm series resistance followed by an arbitrary
passive complex impedance r+i*s, r>=0. States and words may differ between
ports and modes; only the set of available impedances is shared. The two
positive-resistance witnesses have r=0 (total port load = 1+i*s ohms).

All certificate calculations use integer outward rounding. Impedance table
entries include +/-0.005 ohm on each displayed real and imaginary component;
identical entries respect the published antenna symmetry. Eta0 is enclosed
in [376.730,376.731] ohms. Floats are used ONLY in the display of intervals.

Rigorous integration: positive 8-node Gauss-Legendre, separately in each
angle, with panel half-width <=0.1. For a phase difference (dx,dy) of length
at most sqrt(2) in half-wavelength units, the angular kernel without the
constant eta0/(4*pi^2) equals
  sin(t)^3 q(cos(t))^2 exp(i*pi*sin(t)*(dx*cos(p)+dy*sin(p))),
  q(v)=pi^2/8 sinc(pi*(1+v)/4) sinc(pi*(1-v)/4),  sinc(u)=sin(u)/u.
This is entire in either angle. When one angle has imaginary part of modulus
<=1/2 and the other is real, its modulus is bounded by
  (pi^2/8)^2 cosh(1/2)^3 exp(pi*(1+sqrt(2))*sinh(1/2)) < 150
(use sinc(u)=integral from 0 to 1 of cos(s*u) ds). The Taylor remainder
past degree 15 on a panel is <=150*(1/5)^16/(1-1/5), by Cauchy's estimate.
The positive Gauss rule is exact through degree 15, so for the tensor rule
the absolute error is at most four times this remainder times the area and
the normalization. Even on the whole sphere the last two factors multiply
to eta0/2 < 189. We pad each real/imaginary component by 0.000002 ohm.
"""
import sys
from fractions import Fraction as F
from functools import lru_cache
from math import factorial

if not __debug__:
    raise RuntimeError("Run without -O: the certificate uses assertions.")
S = 10**30

def ceildiv(a,b): return -((-a)//b)

class I:
    __slots__ = ("lo","hi")
    def __init__(self,lo,hi):
        self.lo,self.hi=lo,hi
    def __add__(a,b):
        b=iv(b); return I(a.lo+b.lo,a.hi+b.hi)
    __radd__=__add__
    def __neg__(a): return I(-a.hi,-a.lo)
    def __sub__(a,b): return a+(-iv(b))
    def __rsub__(a,b): return iv(b)+(-a)
    def __mul__(a,b):
        if isinstance(b,int):
            return I(min(a.lo*b,a.hi*b),max(a.lo*b,a.hi*b))
        b=iv(b)
        v=(a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi)
        return I(min(v)//S,ceildiv(max(v),S))
    __rmul__=__mul__
    def __truediv__(a,b):
        if isinstance(b,int) and b>0: return I(a.lo//b,ceildiv(a.hi,b))
        b=iv(b)
        assert b.lo>0 or b.hi<0
        return a*I((S*S)//b.hi,ceildiv(S*S,b.lo))
    def pad(a,ticks): return I(a.lo-ticks,a.hi+ticks)
    def mag(a): return max(abs(a.lo),abs(a.hi))
    def __repr__(a): return "[%.10g, %.10g]"%(a.lo/S,a.hi/S)

def iv(x):
    if isinstance(x,I): return x
    f=F(x); return I(f.numerator*S//f.denominator,ceildiv(f.numerator*S,f.denominator))
def box(x,y): return I(iv(x).lo,iv(y).hi)
o,n=iv(1),iv(0)
def ataninv(k):
    h=iv(F(1,k)); v=h; r=n
    for j in range(32):
        r+=v/(2*j+1)
        v=-v*h*h
    return r.pad((v/65).mag())
pi=16*ataninv(5)-4*ataninv(239)
eta=box("376.730","376.731")
trig_pad=iv(F(8**59,factorial(59))).hi
def trig(t):
    # Evaluate at the interval midpoint; the derivatives on the real line
    # are bounded by 1. Degree 58 Taylor for cos, degree 59 for sin.
    assert t.mag()<=8*S
    mid=(t.lo+t.hi)//2
    r=I(mid,mid); v=-r*r
    c=cc=o; s=ss=r
    for j in range(1,30):
        c=c*v/((2*j-1)*(2*j)); cc+=c
        s=s*v/((2*j)*(2*j+1)); ss+=s
    pad=max(t.hi-mid,mid-t.lo)+trig_pad
    return ss.pad(pad),cc.pad(pad)

# Rectangular complex intervals.
zero=(n,n); ii=(n,o)
def cr(x): return (iv(x),n)
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def neg(a): return (-a[0],-a[1])
def sub(a,b): return add(a,neg(b))
def cj(a): return (a[0],-a[1])
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(k,a): return (a[0]*k,a[1]*k)
def cs(v):
    r=zero
    for a in v: r=add(r,a)
    return r
def norm2(a): return a[0]*a[0]+a[1]*a[1]
def sqform(M,v):
    r=n
    for i in range(3):
        r+=M[i][i][0]*norm2(v[i])
        for j in range(i+1,3):
            r+=2*mul(mul(cj(v[i]),M[i][j]),v[j])[0]
    return r
def table(a,b): return (iv(a).pad(S//200),iv(b).pad(S//200))
z,c,d=table("73.08","42.21"),table("-12.52","-29.91"),table("-24.62","0.78")
Z=[[z,c,c],[c,z,d],[c,d,z]]
D=[[cr(Z[i][j][0]+int(i==j and i!=0)) for j in range(3)] for i in range(3)]
assert all(D[i][i][0].lo>sum(D[i][j][0].mag() for j in range(3) if j!=i) for i in range(3))

def p8(x):
    u=x*x
    return ((((6435*u-12012)*u+6930)*u-1260)*u+35)/128
@lru_cache(None)
def nodes():
    out=[]
    for guess in ("0.1834346424956498","0.5255324099163290","0.7966664774136267","0.9602898564975363"):
        mid=F(guess); h=F(2,10**15)
        assert p8(mid-h)*p8(mid+h)<0
        x=box(mid-h,mid+h); u=x*x
        dp=x*(((51480*u-72072)*u+27720)*u-2520)/128
        w=o/((o-u)*dp*dp)  # average on [-1,1], not integral
        assert w.lo>0
        out.extend(((-x,w),(x,w)))
    assert len(out)==8 and sum(w for x,w in out).lo<=S<=sum(w for x,w in out).hi
    return out
def angle_nodes(start,end,panels):
    width=pi*iv(F(end-start,180*panels))
    assert (width/2).hi<=S//10
    first=pi*iv(F(start,180))
    for k in range(panels):
        center=first+(2*k+1)*width/2
        for x,w in nodes():
            yield center+width*x/2,width*w
@lru_cache(None)
def elevations():
    # There are no endpoint singularities at these interior quadrature nodes.
    out=[]
    for th,wt in angle_nodes(0,180,16):
        st,ct=trig(th)
        et=trig(pi*ct/2)[1]
        out.append((pi*st,wt*et*et/st))
    return out
@lru_cache(None)
def gram(p0,p1):
    pp=[(*trig(phi),wp) for phi,wp in angle_nodes(p0,p1,(16*(p1-p0)+179)//180)]
    sd=n; sx=sy=sxy=zero
    for kt,tw in elevations():
        dx=dy=dxy=zero; dd=n
        for sp,cp,pw in pp:
            sn,co=trig(kt*cp); ax=(co,sn)
            sn,co=trig(kt*sp); ay=(co,sn)
            dd+=pw
            dx=add(dx,scale(pw,ax)); dy=add(dy,scale(pw,ay))
            dxy=add(dxy,scale(pw,mul(cj(ax),ay)))
        sd+=tw*dd
        sx=add(sx,scale(tw,dx)); sy=add(sy,scale(tw,dy)); sxy=add(sxy,scale(tw,dxy))
    factor=eta/(4*pi*pi)
    assert F(4*150*189)*F(1,5)**16/(1-F(1,5))<F(2,10**6)
    def pad(t): return (factor*t).pad(2*S//10**6)
    diag=cr(pad(sd)); x,y,xy=[(pad(t[0]),pad(t[1])) for t in (sx,sy,sxy)]
    return [[diag,x,y],[cj(x),diag,xy],[cj(y),cj(xy),diag]]

def adj(M):
    def elem(i,j):
        a,b=[k for k in range(3) if k!=j]
        c0,d0=[k for k in range(3) if k!=i]
        e=sub(mul(M[a][c0],M[b][d0]),mul(M[a][d0],M[b][c0]))
        return e if (i+j)%2==0 else neg(e)
    return [[elem(i,j) for j in range(3)] for i in range(3)]
def rowconj(p,x,r=0):
    v=Z[p].copy()
    v[p]=add(v[p],(o+iv(r),iv(x)))
    return list(map(cj,v))
def port_polynomial(H,p,x,r=0):
    return sqform(H,rowconj(p,x,r))
def current(s,t):
    # Cramer's rule with the common denominator cancelled in the ratio.
    x=add(z,(o,iv(s))); y=add(z,(o,iv(t)))
    return [sub(mul(x,y),mul(d,d)),mul(neg(c),sub(y,d)),mul(neg(c),sub(x,d))]
def fits_in(value,a,b):
    return value.lo>iv(a).hi and value.hi<iv(b).lo

def run():
    for title,start,end,tau in (("A",20,200,"0.53"),("B",230,290,"0.35")):
        print("Integrating sector",title,flush=True)
        B=gram(start,end)
        L=[[sub(B[i][j],scale(iv(tau),D[i][j])) for j in range(3)] for i in range(3)]
        H=adj(L); det=cs(mul(L[0][j],H[j][0]) for j in range(3))[0]
        print("  L00:",L[0][0][0],"det(L):",det)
        assert L[0][0][0].hi<0 and det.lo>0  # inertia (1 positive, 2 negative)
        for p in ([2] if title=="A" else [1,2]):
            # Q(r,s)=a*(r^2+s^2)+b*r+c1*s+d1. D already includes the
            # 1-ohm floor on both loads. Extra port losses only weaken
            # performance: B-tau*D is a necessary-condition relaxation.
            v=rowconj(p,0)
            k=cs(mul(H[p][j],v[j]) for j in range(3))
            a=H[p][p][0]; b=2*k[0]; c1=-2*k[1]; d1=sqform(H,v)
            def Qrs(r,s): return port_polynomial(H,p,s,r)
            print("  port",("0","x","y")[p],"Q coefficients:",a,b,c1,d1)
            if title=="A":
                assert a.hi<0  # concavity: positive on the box if positive at all vertices
                for rr in (0,400):
                    for ss in (-650,60):
                        q=Qrs(rr,ss); print("    Q at corner",rr,ss,q)
                        assert q.lo>0
                continue
            assert a.lo>0
            # Even after minimizing over all real s, Q is positive for
            # r>=400, since this quadratic is positive and increasing there.
            r400=4*a*Qrs(400,0)-c1*c1
            assert r400.lo>0 and (800*a+b).lo>0
            print("    r=400, scaled minimum over s:",r400)
            if p==1:
                assert b.lo>0  # Q increases with r>=0.
                # The necessary set for s is strictly inside (-27,60).
                vals=[Qrs(0,ss) for ss in (-27,0,60)]
            else:
                # 4*a*min_r Q(r,s), minimizing even over r<0.
                # The necessary set for s is strictly inside (-650,-27).
                vals=[4*a*Qrs(0,ss)-b*b for ss in (-650,-95,-27)]
            print("    sign tests for s:",*vals)
            assert vals[0].lo>0 and vals[1].hi<0 and vals[2].lo>0
        if title=="A":
            # Uniform-load current = v0 + (r+i*s)*(1,0,0), up to scale.
            v0=[add(add(z,cr(1)),d),neg(c),neg(c)]
            k=cs(mul(L[0][j],v0[j]) for j in range(3))
            a=L[0][0][0]; b=2*k[1]; br=2*k[0]
            cc=sqform(L,v0); disc=b*b-4*a*cc
            print("  uniform load: r coefficient",br,"; s discriminant at r=0",disc)
            assert a.hi<0 and br.hi<0 and disc.hi<0
        w=current(0,200 if title=="A" else -95)
        power=sqform(B,w)/sqform(D,w)
        print("  witness sector / accepted power:",power)
        assert fits_in(power,*(("0.531","0.534") if title=="A" else ("0.351","0.354")))
    if "--full-sphere" in sys.argv:
        print("Integrating the whole sphere for the normalization check.",flush=True)
        G=gram(0,360)
        for i,j in ((0,0),(0,1),(0,2),(1,2)):
            print("  radiation resistance",i,j,G[i][j])
            assert Z[i][j][0].lo<G[i][j][0].lo<=G[i][j][0].hi<Z[i][j][0].hi
            assert G[i][j][1].lo<=0<=G[i][j][1].hi
    print("PASS: minimum separate counts 2,2; minimum shared count 3.")
if __name__=="__main__":
    run()
