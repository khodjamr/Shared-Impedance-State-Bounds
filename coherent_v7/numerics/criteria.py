"""Geometry-independent row certificate and projective first-variation prediction."""
from fractions import Fraction
from scipy.optimize import minimize_scalar
import numpy as np
from validated import *

def radius_cert(ap,words,gap):
    beta={}; normdata=ap.row_norms();active=1.e99
    for m,w in enumerate(words):
        xx,u=planted(ap,w,m,gap); nt=iv.sqrt(quad(u,ap.G))
        for i,x in enumerate(xx):
            jj=abs(u[i+1]);active=min(active,float(jj.a))
            if not jj.a>0:continue
            aa,bb,cc=normdata[i]; end=max((aa+bb*y+cc*y*y).b for y in (-2,2))
            radius=hi(nt*iv.sqrt(end)/jj,10**8)
            val=Fraction('-1.30') if w[i]=='0' else Fraction('.45')+m*Fraction(gap)
            if val not in beta or radius<beta[val][0]:beta[val]=(radius,m,i+1)
    lev=sorted(beta);seps=[(v-u)*10**8/(beta[v][0]+beta[u][0]) for u,v in zip(lev,lev[1:])]
    trigger=min(seps) if seps else Fraction(0)
    return (trigger.numerator*10**7)//trigger.denominator,beta,active

def metric(ap,w):
    x,u=planted(ap,w,0,'0');g=quad(u,ap.G);gu=mul(ap.G,u)
    A=[list(z[1:]) for z in ap.Z[1:]]
    for j,v in enumerate(x):A[j][j]+=R+I*v
    grad=[]
    for lab in '01':
        _,j=solve(A,[-I*u[i+1] if word==lab else Czero() for i,word in enumerate(w)])
        v=[Czero()]+j;coeff=dot(gu,v)/g
        grad.append([c-a*coeff for c,a in zip(v,u)])
    return [[dot(v,mul(ap.G,w1)).real/g for w1 in grad] for v in grad]

def slope(ap,words):
    H1,H2=[metric(ap,w) for w in words]
    A,B=(np.array([[fl(x) for x in r] for r in h]) for h in (H1,H2))
    e=np.array([0.,1.])
    def at(s):
        p=np.linalg.solve(s*A+(1-s)*B,(1-s)*(B@e))
        return s*p@A@p+(1-s)*(p-e)@B@(p-e),p
    res=minimize_scalar(lambda t:-at(t)[0],bounds=(0,1),method='bounded',options={'xatol':2e-14})
    s=ivr(format(res.x,'.13f'));p=[ivr(format(z,'.13f')) for z in at(res.x)[1]];q=[p[0],p[1]-1]
    f=lambda M,v: sum((v[i]*M[i][j]*v[j] for i in range(2) for j in range(2)),zero)
    ub=max(f(H1,p).b,f(H2,q).b);W=[[s*H1[i][j]+(1-s)*H2[i][j] for j in range(2)] for i in range(2)]
    for h in (H1,H2,W): assert h[0][0].a>0 and (h[0][0]*h[1][1]-h[0][1]*h[1][0]).a>0
    v=[(1-s)*h[1] for h in H2];det=W[0][0]*W[1][1]-W[0][1]*W[1][0]
    lb=(1-s)*H2[1][1]-(v[0]**2*W[1][1]-2*v[0]*v[1]*W[0][1]+v[1]**2*W[0][0])/det
    return lo(iv.sqrt(lb),10**9),hi(iv.sqrt(ub),10**9),float(s.mid)
