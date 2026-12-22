from pathlib import Path
from itertools import product
import numpy as np
from scipy.linalg import eigvalsh
from numpy.polynomial.legendre import leggauss
dat=Path(__file__).resolve().parent/"source11"

def getmodel():
    with (dat/"MWS-run-0001.s11p").open() as f:
        number=np.fromstring(" ".join(l for l in f if l.strip() and l.lstrip()[0] not in "!#"),sep=" ")
    tab=number.reshape(-1,243)
    sr=tab[np.where(tab[:,0]==5)[0][0],1:].reshape(11,11,2)
    S=sr[:,:,0]*np.exp(1j*np.deg2rad(sr[:,:,1]))
    fields=[];meta=[]
    for i in range(1,12):
        p=dat/f"farfield_source_(f=5)_[{i}].ffs"
        with p.open() as f:
            header=[next(f) for _ in range(31)]
            a=np.loadtxt(f)
        meta.append([float(z) for z in header[21:25]])
        fields.append((a[:,2]+1j*a[:,3],a[:,4]+1j*a[:,5]))
    e=np.asarray(fields).transpose(1,2,0).reshape(2,181,91,11)
    assert np.array_equal(a[:,0],np.repeat(np.arange(0,361,2),91))
    assert np.array_equal(a[:,1],np.tile(np.arange(0,181,2),181))
    return S,e,np.array(meta)
def gram(e,t0,t1,p0,span,h=2,rule="simp"):
    # Degrees align with each native 2-degree sample (periodic azimuth).
    th=np.arange(t0,t1+1,h); ph=np.arange(p0,p0+span+1,h)
    def weights(a):
        w=np.ones(len(a))
        if rule=="simp":
            assert len(a)%2==1
            w[1:-1:2]=4;w[2:-1:2]=2
            return w*np.deg2rad(h)/3
        w[[0,-1]]=.5; return w*np.deg2rad(h)
    w=(weights(ph)[:,None]*(weights(th)*np.sin(np.deg2rad(th)))[None,:]).ravel()
    g=e[:,(ph%360)//2,:,:][:,:,th//2,:].reshape(2,len(w),11)
    return sum(a.conj().T@(w[:,None]*a) for a in g)/377.
def current_basis(S,B,R):
    J=np.eye(11)-S; C=np.sqrt(50)*np.linalg.inv(J)
    Z=50*(np.eye(11)+S)@np.linalg.inv(J)
    D=(Z+Z.conj().T)/2+np.diag([0]+[R]*10)
    return Z,D,C.conj().T@B@C
def waves(S,words,R=1.):
    xx=np.atleast_2d(words); g=(R+1j*xx-50)/(R+1j*xx+50)
    p=np.linalg.solve(np.eye(10)[None,:,:]-g[:,:,None]*S[None,1:,1:],
                    (g*S[None,1:,0])[:,:,None])[:,:,0]
    a=np.column_stack((np.ones(len(p)),p))
    supply=1-abs(a@S[0,:])**2
    return a,supply
def powers(B,a,dp):
    return np.einsum("wi,wi->w",a.conj(),a@B.T).real/dp
if __name__=="__main__":
    S,e,m=getmodel();ball=gram(e,0,180,0,360)
    acc=np.eye(11)-S.conj().T@S
    print(m,flush=True)
    print("source sphere/2",np.diag(ball).real/2,"acc input/2",(1-abs(S.diagonal())**2)/2,"acc network/2",acc.diagonal().real/2)
    print("reciprocity",np.linalg.norm(S-S.T), "passivity",eigvalsh(acc)[[0,-1]],"dissipation",eigvalsh(acc-ball)[[0,-1]])
