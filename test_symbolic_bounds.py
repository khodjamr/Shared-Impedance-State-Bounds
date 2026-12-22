"""Independent regression tests for formulas in the manuscript, including equality and loss.
Tests are falsification attempts on known passive matrices, not a substitute for the proofs."""
import numpy as np
from scipy.linalg import eigvalsh,null_space,solve,sqrtm
from itertools import combinations
rng=np.random.default_rng(19782025)
def ray(u,B,D):return float((u.conj()@B@u).real/(u.conj()@D@u).real)
def bound(C,B,D):
    V=null_space(C)
    return eigvalsh(V.conj().T@B@V,V.conj().T@D@V)[-1]
def run():
    for n in (3,4,7):
        for repeat in range(16):
            A=rng.normal(size=(n,n));H=A.T@A+np.eye(n)*.35
            A=rng.normal(size=(n,n));Z=H+1j*(A+A.T)
            R=.4;P=np.arange(1,n);D=H+np.diag([0]+[R]*(n-1));W=D[1:,1:]
            sH=np.asarray(sqrtm(H),dtype=float)
            A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
            C=A.conj().T@A
            B=sH@C@sH/(2*eigvalsh(C)[-1])
            def system(x):
                full=Z.copy();full[P,P]+=R+1j*x
                u=np.r_[1,solve(full[1:,1:],-full[1:,0],assume_a='gen')]
                assert np.linalg.norm(full[1:,:]@u)<1e-10
                return u,full[1:,:]
            x=rng.uniform(-5,5,n-1);y=x+rng.uniform(-.1,.1,n-1)
            u,U=system(x);v,V=system(y)
            h=ray(u,B,D);j=u[1:];new=ray(v,B,D)
            # Network loss: the model cannot identify the denominator with radiation.
            assert np.allclose((u.conj()@D@u).real,(Z@u)[0].real)
            vals=eigvalsh(B,D);spread=vals[-1]-vals[0]
            dj=(y-x)*j
            limit=spread*min(1,np.sqrt((dj.conj()@solve(W,dj,assume_a='pos')).real/(u.conj()@D@u).real))
            assert abs(h-new)<=limit+1e-11
            assert limit<=spread*min(1,np.max(abs(y-x))/R)+1e-11
            assert bound(U[:1],B,D)+1e-10>=bound(U[:-1],B,D)>=h-1e-10
            assert abs(bound(U,B,D)-h)<1e-10
            t=(vals[-2]+vals[-1])/2;L=B-t*D;a=U[:1]
            q=(a@solve(L,a.conj().T,assume_a='her')).item().real
            assert (q<=0)==(bound(a,B,D)>=t)
            Q=null_space(U[:-1]);plane=Q.conj().T@L@Q
            ij=list(combinations(range(n),2));w=np.array([np.linalg.det(Q[[i,j],:]) for i,j in ij])
            comp=np.array([[L[i,k]*L[j,l]-L[i,l]*L[j,k] for k,l in ij] for i,j in ij])
            assert np.allclose(np.linalg.det(plane),w.conj()@comp@w)
            assert (np.linalg.det(plane).real>0)==(bound(U[:-1],B,D)<t)
    # Exact q=0 yields attainment, NOT strict rejection.
    L=np.diag([1.,-1.,-1.]);a=np.array([[1.,1.,0.]])
    assert (a@solve(L,a.T)).item()==0
    assert abs(bound(a,L,np.eye(3)))<1e-14
    print('PASS: 48 deterministic passive lossy cases; port bound hierarchy, equality case, compound determinant, accepted-power balance and finite merging bound.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Do not disable assertions.')
    run()

