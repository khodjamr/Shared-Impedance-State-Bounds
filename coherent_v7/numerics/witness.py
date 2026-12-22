"""Candidate construction only. No failure of this search is used in a proof."""
import numpy as np
from scipy.optimize import minimize
from model import matrices,sector,state_vector,binary_vectors,flux,shape,R

def words(s): return np.array([int(a) for a in s])
def bitstring(q): return ''.join(str(int(x)) for x in q)
def primary_cases():
    out=[]
    for d in ('0','0.04','0.08','0.12'):
        for g in ('0','0.30','0.60','0.90'):
            out.append(('ring',4,'0.62','0.62',d,g,'1101','1110'))
    out.append(('ellipse',4,'0.59','0.67','0.04','0.60','1101','1110'))
    return out

def setup(case):
    tag,n,a,b,feed,gap,s1,s2=case
    xy,G,Z=matrices(n,float(a),float(b),float(feed))
    ts=[state_vector(Z,np.where(words(w),.45+i*float(gap),-1.30)) for i,w in enumerate([s1,s2])]
    Bs=[sector(xy,0),sector(xy,90)]
    return xy,G,Z,ts,Bs

def candidate(case,floor=.18):
    _,G,Z,ts,Bs=setup(case);n=case[1];gap=float(case[5])
    q=((np.arange(2**n)[:,None]>>np.arange(n))&1)
    M0=np.broadcast_to(Z[1:,1:],(len(q),n,n)).copy(); diag=np.arange(n)
    targets=np.stack(ts); T=np.array([np.vdot(u,G@u).real for u in ts]);Gs=targets.conj()@G
    def run(ab,ret=False):
        a,b=sorted(ab);M=M0.copy();M[:,diag,diag]+=R+1j*(a+(b-a)*q)
        V=np.linalg.solve(M,np.broadcast_to(-Z[1:,0],(len(q),n))[...,None])[...,0]
        U=np.column_stack((np.ones(len(V)),V));pr=np.sum(U.conj()*(U@G.T),axis=1).real
        pin=pr+R*np.sum(abs(V)**2,axis=1)
        h=np.stack([np.sum(U.conj()*(U@B.T),axis=1).real/pin for B in Bs])
        # Small safety guard for forward-verified lower limits, not part of the model.
        e=np.sqrt(np.maximum(0.,1.-abs(Gs@U.T)**2/(T[:,None]*pr)))
        score=np.where(h>=floor+2e-5,e,3+10*np.maximum(floor+2e-5-h,0)+e)
        ix=np.argmin(score,axis=1)
        if ret:return a,b,[bitstring(q[i]) for i in ix],e[[0,1],ix],h[[0,1],ix]
        return float(max(score[[0,1],ix]))
    pts=np.linspace(-2,2,29);starts=[(run((a,b)),a,b) for i,a in enumerate(pts) for b in pts[i:]]
    seeds=[(-1.3,.45),(-1.3,.45+gap/2)]+[(a,b) for _,a,b in sorted(starts)[:8]]
    opts=[run((a,b),True) for a,b in seeds]
    for ab in seeds:
        z=minimize(run,ab,method='Nelder-Mead',bounds=[(-2,2)]*2,options={'maxiter':210,'xatol':2e-9,'fatol':5e-10})
        opts.append(run(np.round(z.x,7),True))
    best=min((s for s in opts if min(s[4])>=floor),key=lambda v:max(v[3]))
    if gap==0:best=run((-1.30,.45),True)
    return format(best[0],'.7f'),format(best[1],'.7f'),best[2]

def larger_word(n,a,b,d,gap):
    xy,G,Z=matrices(n,a,b,d); labels=[]; hs=[]
    for m in range(2):
        B=sector(xy,m*90);hi=.45+m*gap
        def sc(q):return flux(state_vector(Z,np.where(q,hi,-1.3)),G,B)[0]
        rng=np.random.default_rng(7000+n*10+m)
        # Deterministic coordinate search for transmitter sector power. Its final
        # words alone enter the certified statement and are included in the CSV.
        best=(-1.,None)
        for start in range(6):
            bit=rng.integers(0,2,n);old=sc(bit)
            for sweep in range(4):
                for j in rng.permutation(n):
                    bit[j]^=1;val=sc(bit)
                    if val>old+1e-12:old=val
                    else:bit[j]^=1
            if old>best[0]:best=old,bit.copy()
        hs.append(best[0]);labels.append(bitstring(best[1]))
    return labels,hs
