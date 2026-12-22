"""Five-element, 55-port published array: excitation is the normalized broadside feed mode."""
from pathlib import Path
from itertools import combinations_with_replacement
import numpy as np
from scipy.linalg import eigvalsh
here=Path(__file__).resolve().parent/'array55'
ports=[1,2,3,4,5,51,52,53,54,55]
def source():
    amp=np.fromstring((here/'S_at_5_GHz.txt').read_text(),sep=' ')
    assert len(amp)==6051 and amp[0]==5
    f=amp[1:].reshape(55,55,2);S0=f[:,:,0]*np.exp(1j*np.deg2rad(f[:,:,1]))
    assert np.max(abs(S0-S0.T))<1.e-12
    u=np.zeros((10,6));u[:5,0]=1/np.sqrt(5);u[5:,1:]=np.eye(5)
    ids=np.array(ports)-1
    S=u.T@S0[np.ix_(ids,ids)]@u
    data=[];angles=None
    for p in ports:
        tab=np.loadtxt(here/f'source_port_{p}.txt')
        if angles is None:angles=tab[:,:2]
        assert np.array_equal(angles,tab[:,:2])
        data.append([tab[:,2]+1j*tab[:,3],tab[:,4]+1j*tab[:,5]])
    E=np.asarray(data).transpose(1,2,0)@u
    return S,E.reshape(2,2,25,181,6),S0
def grams(E,side,t0,t1,step=1):
    th=np.arange(t0,t1+1,step);pf=np.arange(0,25,step)
    def wt(length):
        w=np.ones(length);assert length%2;w[1:-1:2]=4;w[2:-1:2]=2
        return np.deg2rad(step)*w/3
    w=(wt(len(pf))[:,None]*(wt(len(th))*np.sin(np.deg2rad(th)))[None,:]).ravel()
    a=E[:,side,:,:,:][:,pf,:,:][:,:,th,:].reshape(2,-1,6)
    return sum(x.conj().T@(w[:,None]*x) for x in a)/377
def current(S,br):
    I=np.eye(6);C=np.sqrt(50)*np.linalg.inv(I-S);Z=50*(I+S)@np.linalg.inv(I-S)
    D=(Z+Z.conj().T)/2+np.diag([0,5,5,5,5,5]);return Z,D,C.conj().T@br@C
def af(S,z):
    g=(z*1j+5-50)/(z*1j+5+50);I=np.eye(5)
    ap=np.linalg.solve(I[None,:,:]-g[:,:,None]*S[1:,1:],(g*S[None,1:,0])[:,:,None])[:,:,0]
    a=np.column_stack((np.ones(len(g)),ap));return a,1-abs(a@S[0])**2
def pilot():
    S,E,S0=source();spec=[(p,t,t+dt) for dt in [16,28,40,60] for t in range(0,181-dt,8) for p in [0,1]]
    B=np.stack([grams(E,*v) for v in spec]);word=(np.arange(32)[:,None]>>np.arange(5))&1
    vals=[-10000,-250,-150,*range(-100,121,10),160,250,10000]
    pairs=np.array(list(combinations_with_replacement(vals,2)));H=[];idx=[]
    for x,y in pairs:
        a,d=af(S,np.where(word,y,x))
        h=(((a.conj()[:,:,None]*a[:,None,:]).reshape(-1,36)/d[:,None])@B.reshape(len(B),36).T).real
        H.append(h.max(axis=0));idx.append(h.argmax(axis=0))
    H=np.asarray(H);idx=np.asarray(idx)
    # Pairs with the same sign at the common broadside direction may simply be redundant.
    own=H.max(axis=0); candidates=[]
    for i in range(len(spec)):
        for j in range(i):
            (a,lo,hi),(b,LO,HI)=spec[i],spec[j]
            if a==b and min(hi,HI)>max(lo,LO):continue
            for fact in [.85,1,1.15]:
                r=fact*own[j]/own[i];roof=np.minimum(H[:,i],H[:,j]/r).max()
                g=(-1,None)
                for x in vals:
                    ids=np.where((pairs==x).any(axis=1)&(abs(pairs).max(axis=1)<=250))[0]
                    if not len(ids):continue
                    u,v=ids[H[ids,i].argmax()],ids[H[ids,j].argmax()]
                    mm=min(H[u,i],H[v,j]/r)
                    if mm>g[0]:g=(mm,(u,v))
                margin=(g[0]-roof)/g[0]
                if margin>.001:candidates.append((margin,i,j,g[1][0],g[1][1],roof,r))
    candidates.sort(reverse=True);seen=set()
    for c in candidates:
        m,i,j,u,v,roo,r=c
        if (i,j) in seen:continue
        seen.add((i,j))
        print('gap',round(m,3),spec[i],spec[j],'powers',H[u,i],H[v,j],'binary',roo,roo*r,
              'reactance pairs',pairs[u].tolist(),pairs[v].tolist(),'words',idx[u,i],idx[v,j],flush=True)
        if len(seen)>=8:break
    np.savez('p55.npz',spec=spec,B=B,S=S,H=H,ind=idx,pairs=pairs,cand=candidates)
if __name__=='__main__':pilot()
