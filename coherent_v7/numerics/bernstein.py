"""Certified continuous binary-alphabet verifier for the four-port benchmarks.
The rational Bernstein interpolation and the final integer de Casteljau bounds
cover the whole square, not its sample grid. Floating search cannot reject a box."""
from functools import lru_cache
from fractions import Fraction as F
from math import comb
from itertools import product
import numpy as np
from validated import iv,ivr,one,zero,R,quad,dot,mul,sq,fl,lo,hi

@lru_cache(None)
def transform(d):
    if d==0:return [[one]]
    A=[]
    for i in range(d+1):
        t=F(i,d)
        A.append([comb(d,k)*t**k*(1-t)**(d-k) for k in range(d+1)]+[F(int(i==k)) for k in range(d+1)])
    for i in range(d+1):
        p=next(p for p in range(i,d+1) if A[p][i]); A[i],A[p]=A[p],A[i]
        h=A[i][i]; A[i]=[c/h for c in A[i]]
        for j in range(d+1):
            if j!=i:
                h=A[j][i]; A[j]=[a-h*b for a,b in zip(A[j],A[i])]
    return [[iv.mpf(v.numerator)/v.denominator for v in r[d+1:]] for r in A]
def bern(vals):
    p=len(vals)-1;q=len(vals[0])-1;P=transform(p);Q=transform(q)
    tmp=[[sum((P[i][l]*vals[l][j] for l in range(p+1)),zero) for j in range(q+1)] for i in range(p+1)]
    return [[sum((Q[j][l]*tmp[i][l] for l in range(q+1)),zero) for j in range(q+1)] for i in range(p+1)]
def raw_tables(ap):
    n=ap.n;Bs=[ap.sector(0),ap.sector(90)];out={};cache={}
    for q in product((0,1),repeat=n):
        p=2*q.count(0);v=2*q.count(1)
        tab=[]
        for a in range(p+1):
            row=[]
            for b in range(v+1):
                x=(F(-2)+F(4*a,p) if p else F(-2),F(-2)+F(4*b,v) if v else F(-2))
                key=tuple(x[i] for i in q)
                if key not in cache:
                    det,u=ap.state([iv.mpf(x.numerator)/x.denominator for x in key])
                    w=[det*y for y in u]; gw=mul(ap.G,w);A=dot(w,gw).real
                    power=A+R*sum((sq(z) for z in w[1:]),zero)
                    mar=[quad(w,B)-ivr('0.18')*power for B in Bs]
                    cache[key]=(gw,A,mar)
                row.append(cache[key])
            tab.append(row)
        out[''.join(map(str,q))]=tab
    return out
def net(ap,raw,ts):
    ans={};nor=[quad(t,ap.G) for t in ts]
    for q,tab in raw.items():
        A=bern([[x[1] for x in row] for row in tab]);res=[]
        for i,t in enumerate(ts):
            # E numerator is orthogonal residual energy, with det^2 clearing denominators.
            E=bern([[x[1]-sq(dot(t,x[0]))/nor[i] for x in row] for row in tab])
            H=bern([[x[2][i] for x in row] for row in tab])
            # Common positive scale; sign certificates use outward integer endpoints only.
            factor=1
            while any(abs(v).b>factor for M in [A,E,H] for row in M for v in row):factor*=2
            scale=one*(2**45)/factor
            scaled=lambda X,fn:[[fn(z*scale,1) for z in row] for row in X]
            res.append([scaled(A,hi),scaled(E,lo),scaled(H,hi)])
        ans[q]=res
    return ans

DEN=100000
def risepoly(A,E,t):
    a=np.asarray(A,dtype=object);e=np.asarray(E,dtype=object)
    return np.array((t*t*a+DEN*DEN-1)//(DEN*DEN)-e,dtype=np.int64)
def halfsplit(v,axis):
    x=v if axis==0 else v.T;n=x.shape[0];a=x.copy();b=x.copy();d=x
    for j in range(1,n):
        d=(d[:-1]+d[1:]+1)//2;a[j]=d[0];b[n-1-j]=d[-1]
    return (a,b) if axis==0 else (a.T,b.T)
def prove(net,t,depthlim=32,cap=60000):
    """Returns True iff every leaf is rigorously excluded (no sampling shortcut)."""
    first=[[] for _ in range(2)]
    for data in net.values():
        for m,(A,E,H) in enumerate(data):first[m].append((risepoly(A,E,t),np.asarray(H,dtype=np.int64)))
    stack=[(0,first)];nodes=0;deep=0;leaves=0
    while stack:
        depth,pair=stack.pop();nodes+=1;deep=max(deep,depth)
        keep=[[z for z in group if z[0].max()>=0 and z[1].max()>=0] for group in pair]
        if not all(keep):leaves+=1;continue
        if depth>=depthlim or nodes>=cap:return False,nodes,deep,leaves
        children=[[[],[]],[[],[]]];axis=depth%2
        for m,grp in enumerate(keep):
            for g,h in grp:
                x,y=halfsplit(g,axis);s,t1=halfsplit(h,axis)
                children[0][m].append((x,s));children[1][m].append((y,t1))
        stack.append((depth+1,children[1]));stack.append((depth+1,children[0]))
    assert nodes==2*leaves-1
    return True,nodes,deep,leaves
