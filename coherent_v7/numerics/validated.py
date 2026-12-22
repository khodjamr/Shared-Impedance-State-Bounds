"""Outward-rounded enclosures for the continuous-angle finite-port model.
Uses mpmath interval endpoints throughout; floating point selects pivots only.
The two Bessel series have explicit tail bounds. No SciPy values enter a proof."""
from functools import lru_cache
from mpmath import iv,libmp
iv.dps=55
I=iv.mpc(0,1); one=iv.mpf(1);zero=iv.mpf(0); R=one/5
def ivr(x):return iv.mpf(str(x))
def conj(z):return iv.mpc(z.real,-z.imag)
def sq(z):return z.real**2+z.imag**2
def fl(x):return float(x.mid)
def lo(x,scale):return int(libmp.to_int((x*scale)._mpi_[0],rnd=libmp.round_floor))
def hi(x,scale):return int(libmp.to_int((x*scale)._mpi_[1],rnd=libmp.round_ceiling))
def Czero():return iv.mpc(0,0)
def dot(a,b):return sum((conj(x)*y for x,y in zip(a,b)),Czero())
def mul(A,u):return [sum((v*y for v,y in zip(r,u)),Czero()) for r in A]
def quad(u,A):return dot(u,mul(A,u)).real
def widen(e):return iv.mpf([-1,1])*e
def bessel(z):
    v=z**2/4;t=one;h=zero;j=one;y=zero;n=0
    # Stop only when the next signed-series tails are both absolutely small.
    while True:
        n+=1;t= -t*v/(n*n);h+=one/n;j+=t;y+=h*t
        tn=abs(t)*v/(n+1)**2
        if v/(n+1)**2<one/4 and tn*(h+1)<ivr('1e-38'):break
        if n>450:raise ArithmeticError("Series precision: reduce aperture or raise precision")
    j=j+widen(2*tn);y=y+widen(2*tn*(h+1))
    return j,(2/iv.pi)*((iv.ln(z/2)+iv.euler)*j-y)
def solve(A,b):
    n=len(b);q=[list(A[i])+[b[i]] for i in range(n)];det=iv.mpc(1)
    for i in range(n):
        p=max(range(i,n),key=lambda s:fl(sq(q[s][i])))
        if not sq(q[p][i]).a>0:raise ArithmeticError("pivot may vanish")
        if i!=p:q[i],q[p]=q[p],q[i];det=-det
        d=q[i][i];det=det*d
        for j in range(i+1,n):
            x=q[j][i]/d
            for k in range(i+1,n+1):q[j][k]=q[j][k]-x*q[i][k]
    u=[Czero() for _ in b]
    for i in range(n-1,-1,-1):
        u[i]=(q[i][-1]-sum((q[i][j]*u[j] for j in range(i+1,n)),Czero()))/q[i][i]
    return det,u

def cholesky(A):
    n=len(A);L=[[zero]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1):
            v=A[i][j]-sum((L[i][k]*L[j][k] for k in range(j)),zero)
            if i==j:
                if not v.a>0:raise ArithmeticError("Gram positivity not certified")
                L[i][i]=iv.sqrt(v)
            else:L[i][j]=v/L[j][j]
    return L
def lower(L,v):
    u=[]
    for i,t in enumerate(v):u.append((t-sum((L[i][j]*u[j] for j in range(i)),Czero()))/L[i][i])
    return u
def inner(a,b):return dot(a,b).real

class Aperture:
    def __init__(self,n,a,b,feed):
        self.n=n; a=ivr(a);b=ivr(b);f=ivr(feed)
        self.pts=[(f,zero)]+[(a*iv.cos(2*iv.pi*j/n),b*iv.sin(2*iv.pi*j/n)) for j in range(n)]
        G=[[one]*(n+1) for j in range(n+1)];Z=[[iv.mpc(1)]*(n+1) for j in range(n+1)]
        # For electrically large apertures cancellation in Taylor series loses
        # digits. The caller increases working precision before constructing them.
        for i,(x,y) in enumerate(self.pts):
            for j,(xx,yy) in enumerate(self.pts[:i]):
                d=2*iv.pi*iv.sqrt((x-xx)**2+(y-yy)**2);jr,yr=bessel(d)
                G[i][j]=G[j][i]=jr;Z[i][j]=Z[j][i]=iv.mpc(jr,yr)
        self.G=G;self.Z=Z;self.L=cholesky(G)
        self.B={};self.rows=None
    def state(self,x):
        A=[list(v[1:]) for v in self.Z[1:]]
        for i,v in enumerate(x):A[i][i]=A[i][i]+R+I*v
        d,j=solve(A,[-r[0] for r in self.Z[1:]])
        return d,[iv.mpc(1)]+j
    def sector(self,angle,panels=64):
        key=angle,panels
        if key in self.B:return self.B[key]
        w=iv.pi/3;start=ivr(angle)*iv.pi/180-w/2
        th=[start+w*j/panels for j in range(panels+1)]
        vec=[(iv.cos(t),iv.sin(t)) for t in th];wt=[1 if j in (0,panels) else (4 if j%2 else 2) for j in range(panels+1)]
        n=self.n+1;B=[[iv.mpc(one/6) for _ in range(n)] for _ in range(n)]
        for i,(x,y) in enumerate(self.pts):
            for j,(xx,yy) in enumerate(self.pts[:i]):
                dx=2*iv.pi*(x-xx);dy=2*iv.pi*(y-yy);v=iv.sqrt(dx**2+dy**2)
                err=w**5/(180*panels**4*2*iv.pi)*(v**4+6*v**3+7*v**2+v)
                vals=[dx*c+dy*s for c,s in vec]
                rr=sum((c*iv.cos(t) for c,t in zip(wt,vals)),zero)/(18*panels)
                ri=sum((c*iv.sin(t) for c,t in zip(wt,vals)),zero)/(18*panels)
                B[i][j]=iv.mpc(rr+widen(err),ri+widen(err)); B[j][i]=conj(B[i][j])
        self.B[key]=B;return B
    def supplied(self,u):return quad(u,self.G)+R*sum((sq(z) for z in u[1:]),zero)
    def h(self,u,angle):return quad(u,self.sector(angle))/self.supplied(u)
    def h_direct(self,u,angle,panels):
        if panels%2:raise ValueError("Simpson needs even panel count")
        w=iv.pi/3;start=ivr(angle)*iv.pi/180-w/2
        out=zero
        for j in range(panels+1):
            th=start+w*j/panels;c=iv.cos(th);s=iv.sin(th);f=Czero()
            for (x,y),v in zip(self.pts,u):
                t=2*iv.pi*(x*c+y*s);f+=v*iv.mpc(iv.cos(t),-iv.sin(t))
            out+=(1 if j in (0,panels) else (4 if j%2 else 2))*sq(f)
        D=2*max((iv.sqrt(x**2+y**2).b for x,y in self.pts))*2*iv.pi
        err=w**5/(180*panels**4*2*iv.pi)*(D**4+6*D**3+7*D**2+D)*sum((abs(v) for v in u),zero)**2
        return (out/(18*panels)+widen(err))/self.supplied(u)
    def row_norms(self):
        if self.rows is not None:return self.rows
        self.rows=[]
        for i in range(self.n):
            row=list(self.Z[i+1]);row[i+1]+=R
            e=[Czero()]*(self.n+1);e[i+1]=I
            a=lower(self.L,row);b=lower(self.L,e)
            self.rows.append((inner(a,a),2*inner(a,b),inner(b,b)))
        return self.rows
    def cert_shape(self,t,u):
        g=dot(u,mul(self.G,t))/quad(u,self.G)
        d=[v-g*w for v,w in zip(t,u)];p=quad(d,self.G)/quad(t,self.G)
        return iv.sqrt(iv.mpf([max(0,p.a),max(0,p.b)]))
def planted(ap,word,m,gap):
    x=[ivr('0.45')+m*ivr(gap) if v=='1' else ivr('-1.30') for v in word]
    return x,ap.state(x)[1]
