"""Exact all-port sector-power certificate. Usage: python verify_certificate.py [native|header_scaled|four_degree|all].
Only NumPy and the included reduced_model.json are needed. No optimizer, external EM solver or floating point is used for certificate decisions.
"""
import sys,json,time,math
from fractions import Fraction
from pathlib import Path
from functools import lru_cache
from itertools import product
import numpy as np
if not __debug__: raise RuntimeError("Run without -O")
HERE=Path(__file__).resolve().parent
O=json.loads((HERE/'reduced_model.json').read_text());Q=O['scale'];n=10
def objs(a): return np.asarray(a,dtype=object)
zr,zi=map(objs,O['Z'])
assert (zr==zr.T).all() and (zi==zi.T).all()
R=5;D=zr+np.diag(objs([0]+[Q*R]*n));bits=np.arange(1<<n)
def cmul(a,b): return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def minus(a,b):return a[0]-b[0],a[1]-b[1]
def cdiv(a,b):
    x,y=a;u,v=b;d=u*u+v*v
    q,r=divmod(x*u+y*v,d);s,t=divmod(y*u-x*v,d)
    assert r==t==0
    return q,s
def bareiss(A,solve=False):
    """Exact fraction-free elimination on Gaussian integers. No pivots vanish: strictly positive real part."""
    k=len(A);last=(1,0)
    for i in range(k-1):
        p=A[i][i];assert p!=(0,0)
        for j in range(i+1,k):
            f=A[j][i]
            for l in range(i+1,k+int(solve)):
                x=minus(cmul(p,A[j][l]),cmul(f,A[i][l]))
                A[j][l]=cdiv(x,last) if i else x
        last=p
    det=A[-1][k-1]
    if not solve:return det
    assert det!=(0,0);y=[(0,0)]*k
    for i in reversed(range(k)):
        v=cmul(det,A[i][k])
        for j in range(i+1,k):v=minus(v,cmul(A[i][j],y[j]))
        y[i]=cdiv(v,A[i][i])
    return [det]+y
for k in range(1,n+2):
    assert bareiss([[(int(zr[i,j]),0) for j in range(k)] for i in range(k)])[0]>0
def numerator(x):
    A=[[(zr[i+1,j+1]+(Q*R if i==j else 0),zi[i+1,j+1]+(Q*x[i] if i==j else 0)) for j in range(n)]
       +[(-zr[i+1,0],-zi[i+1,0])] for i in range(n)]
    return objs(bareiss(A,True)).T
def qform(cr,ci,M,N):
    pr=M@cr-N@ci;pi=N@cr+M@ci
    return cr@pr+ci@pi
def C(d,j): return math.comb(d,j) if 0<=j<=d else 0
@lru_cache(None)
def transforms(d):
    # Homogeneous original endpoints (-100,1),(100,1); projective open endpoint (+/-200,0).
    # Charts: negative tail, central segment, positive tail. Here d is always even.
    neg=objs([[C(d-k,j)*(-1)**j for j in range(d+1)] for k in range(d+1)])
    pos=objs([[C(k,d-j)*(-1)**(d-j) for j in range(d+1)] for k in range(d+1)])
    return neg,np.eye(d+1,dtype=object),pos
@lru_cache(None)
def controls(a,b):
    d,e=2*a,2*b; I,J=np.indices((a+1,b+1)).reshape(2,-1)
    bins=(np.add.outer(I,I)*(e+1)+np.add.outer(J,J)).ravel()
    mul=math.lcm(*(C(d,k) for k in range(d+1)))*math.lcm(*(C(e,k) for k in range(e+1)))
    mult=objs([[mul//(C(d,i)*C(e,j)) for j in range(e+1)] for i in range(d+1)])
    return bins,mult
def gram_controls(Tr,Ti,Lr,Li,a,b):
    U=Tr@Lr.T-Ti@Li.T;V=Ti@Lr.T+Tr@Li.T
    W=Tr@U.T+Ti@V.T
    bins,mult=controls(a,b)
    ar=np.zeros(mult.size,dtype=object);np.add.at(ar,bins,W.ravel())
    return ar.reshape(mult.shape)*mult
def upper_tick(b):
    scale=max(abs(k) for k in b.flat)
    if not scale:return np.zeros(b.shape,dtype='int64')
    return np.asarray(-((-b*(1<<46))//scale),dtype='int64')
def all_controls(num,M):
    per_mode=isinstance(num,tuple);tabs=num if per_mode else (num,num)
    total=len(tabs[0]);N=total.bit_length()-1;assert 2**N==total
    idx=np.arange(total);pc=np.array([int(i).bit_count() for i in idx])
    charts=[(i,j) for i in range(3) for j in range(i,3)]
    by={c:[[[] for a in range(N+1)] for m in range(2)] for c in charts}
    uniform=[{} for m in range(2)]
    for mask in idx:
        a=mask.bit_count();b=N-a
        inds=pc[idx&mask]*(b+1)+pc[idx&((total-1)^mask)]
        for m,l in enumerate(M):
            if m==0 or per_mode:
                tab=tabs[m]
                T=np.zeros(((a+1)*(b+1),2,tab.shape[-1]),dtype=object);np.add.at(T,inds,tab)
            P=gram_controls(T[:,0,:],T[:,1,:],*l,a,b)
            for i,j in charts:
                E=P
                if i!=1:E=transforms(2*a)[i]@E
                if j!=1:E=E@transforms(2*b)[j].T
                up=upper_tick(E);by[i,j][m][a].append(up)
                if mask==0 and i==j:uniform[m][i]=up[0]
    for c in by:
        by[c]=[[np.stack(x) for x in chan] for chan in by[c]]
    return by,uniform
def split(p,axis):
    # Midpoint de Casteljau, always rounding UP. Bound propagation uses int64;
    # initial values at most 2^46 in absolute value, averages preserve that bound.
    x=np.moveaxis(p,axis,-1);deg=x.shape[-1]-1
    lo=np.empty_like(x);hi=np.empty_like(x);buf=x
    lo[...,0]=buf[...,0];hi[...,deg]=buf[...,-1]
    for k in range(1,deg+1):
        buf=(buf[...,:-1]+buf[...,1:]+1)//2
        lo[...,k]=buf[...,0];hi[...,deg-k]=buf[...,-1]
    return np.moveaxis(lo,-1,axis),np.moveaxis(hi,-1,axis)
def uniform_test(x,depth=0):
    if x.max()<0:return 1
    if depth>=24:raise AssertionError("Unresolved uniform interval")
    a,b=split(x,0);return uniform_test(a,depth+1)+uniform_test(b,depth+1)
def cover(node):
    counts=[0,0];deep=0
    def visit(ob,k):
        nonlocal deep;deep=max(deep,k);live=[]
        for m,channel in enumerate(ob):
            c=[]
            for a in channel:
                f=a[np.max(a,axis=(1,2))>=0] if len(a) else a
                if len(f):c.append(f)
            if not c:counts[m]+=1;return
            live.append(c)
        if k>=32:raise AssertionError("No certificate at this depth: possible passing alphabet")
        left=[];right=[]
        for c in live:
            v=[split(a,1+k%2) for a in c];left.append([p[0] for p in v]);right.append([p[1] for p in v])
        visit(left,k+1);visit(right,k+1)
    visit(node,0);return counts,deep
def solve(kind,vertices):
    B=[tuple(map(objs,k)) for k in O[kind]]
    for br,bi in B:assert (br==br.T).all() and (bi==-bi.T).all()
    t=[Fraction('0.074'),Fraction('0.032')] if kind!='header_scaled' else [Fraction('0.077'),Fraction('0.0335')]
    witness=[[30,30,70,30,70,30,30,70,30,30],[-100,-100,30,30,30,30,30,30,-100,-100]]
    for x,(br,bi),tlo,thi in zip(witness,B,[Fraction('.078'),Fraction('.034')], [Fraction('.0781'),Fraction('.0341')]):
        cr,ci=numerator(x);h=Fraction(qform(cr,ci,br,bi),qform(cr,ci,D,np.zeros_like(D)))
        assert h>thi>tlo
        print(' witness percent:',float(100*h),'; exact integer Rayleigh ratio exceeds',str(thi),flush=True)
    L=[(p.denominator*br-p.numerator*D,p.denominator*bi) for p,(br,bi) in zip(t,B)]
    by,uni=all_controls(vertices,L)
    for m,co in enumerate(uni): print(' uniform exclusions, mode','AB'[m], [uniform_test(co[j]) for j in range(3)],flush=True)
    print(' chart pair | certified leaves excluding A or B | max binary-tree depth',flush=True)
    totals=[0,0]
    for c,node in by.items():
        hits,k=cover(node);totals=[a+b for a,b in zip(totals,hits)]
        print(' ',c,hits,k,flush=True)
    print('CERTIFIED',kind,'binary exclusion at',list(map(str,t)),'total leaves',totals,'and three-state witness at .078/.034.',flush=True)
if __name__=='__main__':
    kinds=sys.argv[1:] or ['native']
    if kinds==['all']:kinds=['native','four_degree','header_scaled']
    assert all(k in ('native','four_degree','header_scaled') for k in kinds)
    v=np.stack([numerator([100 if (k>>j)&1 else -100 for j in range(n)]) for k in bits])
    for k in kinds:print('Starting',k,flush=True);solve(k,v)
