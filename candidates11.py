"""Optional floating-point search for new candidates; never used as a proof.

python -B candidates11.py --continuous   # estimate multipliers and ten free loads
python -B candidates11.py --task EF      # enumerate and refine trials for E/F
python -B candidates11.py --task GH      # same for the two specified directions

The exact inputs retained for the paper live in inputs11/ and loss11.py.
A rerun of the heuristics may find other good loads. It does not overwrite them.
"""
import argparse
import os
from itertools import product
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
import scipy.linalg as la
from scipy.optimize import minimize
import loss11 as m

A=(m.R.astype(float)+1j*m.I.astype(float))/m.Q
Da=A.real
f=A[0].copy()
f[0]-=50
Di=Da+np.outer(f.conj(),f)/200
bs=[(r.astype(float)+1j*i.astype(float))/m.Q for r,i in m.B]
P=np.array([float(row['upper']) for row in m.params])
Bnorm=np.array(bs+bs)/P[:,None,None]
Ds=np.array([Da]*4+[Di]*4)

# The gradient follows by differentiating M j = -Z_P0.
def obj(x,B,D):
    x=np.asarray(x)
    M=A[1:,1:]+1j*np.diag(x)
    j=np.linalg.solve(M,-A[1:,0])
    v=np.r_[1,j]
    den=(v.conj()@D@v).real
    h=(v.conj()@B@v).real/den
    g=2*np.real(np.linalg.solve(M.T,((B-h*D)@v)[1:].conj())*(-1j*j))/den
    return h,g
def dual(B,D):
    def eig(y):
        P=np.r_[0,y][:,None]*A
        e,U=la.eigh(B+(P+P.T.conj())/2,D)
        v=U[:,-1]
        return e[-1],(v.conj()*(A@v)).real[1:],v,e
    opt=minimize(lambda y:eig(y)[:2],np.zeros(10),method='BFGS',jac=True,tol=1e-11,options={'maxiter':500})
    l,g,v,e=eig(opt.x)
    xx=-((A@v)[1:]/v[1:]).imag
    return l,np.rint(opt.x*1e8).astype(int).tolist(),xx
def search(k):
    D=[Da,Di][k//4];B=bs[k%4]
    ub,y,xx=dual(B,D)
    def fun(a):
        h,g=obj(60*np.tan(a),B,D)
        return -h/ub,-60*g/np.cos(a)**2/ub
    rng=np.random.default_rng(33)
    best=0
    for val in [np.arctan(xx/60)]+list(rng.uniform(-1.56,1.56,(16,10))):
        out=minimize(fun,val,jac=True,method='BFGS',tol=1e-9)
        if -out.fun>best:best=-out.fun;cx=np.tan(out.x)*60
    X=np.rint(cx).astype(int).tolist()
    print(k,"approx. upper",ub,"candidate score",obj(X,B,D)[0], "loads",X, "multipliers x 1e8", y,flush=True)
    return ub, X,y

# Batch scoring in the rational snapshot converted to double precision.
def scores(x):
    M=np.broadcast_to(A[1:,1:],(len(x),10,10)).copy()
    M[:,np.arange(10),np.arange(10)]+=1j*x
    j=np.linalg.solve(M,np.broadcast_to(-A[1:,0],(len(x),10))[...,None])[...,0]
    u=np.column_stack([np.ones(len(x)),j])
    def q(G):return np.array([((u@H.T)*u.conj()).real.sum(1) for H in G])
    return q(Bnorm)/q(Ds)

def refine(levels, indices, assignments):
    # Maximize a common normalized power by an epigraph variable. Only the
    # exploratory search limits reactances to +/-600 ohms, not the exclusion.
    width=len(levels)
    def val(z):
        lev=z[:-1]*60
        a=np.empty(len(indices))
        g=np.zeros((len(indices),width+1))
        g[:,-1]=-1
        for k,(i,row) in enumerate(zip(indices,assignments)):
            a[k],grad=obj(lev[row],Bnorm[i],Ds[i])
            g[k,:width]=np.bincount(row,weights=60*grad,minlength=width)
        return a-z[-1],g
    z0=np.r_[np.array(levels)/60,0]
    res=minimize(lambda z:-z[-1],z0,method='SLSQP',
                 constraints=dict(type='ineq',fun=lambda z:val(z)[0],jac=lambda z:val(z)[1]),
                 options={'maxiter':80,'ftol':1e-10},bounds=[(-10,10)]*width+[(0,1)])
    return res.x[:-1]*60,min(val(res.x)[0])+res.x[-1]

def propose(task):
    i=0 if task=='EF' else 2
    for size in (2,3):
        words=np.array(list(product(range(size),repeat=10)))
        seeds=([[-50,48],[-10,50],[0,40],[-100,30]] if size==2 else
               [[-55,32,67],[-60,35,70],[-110,-5,68],[20,60,500],[12,57,230]])
        for values in seeds:
            # Only a proposed alphabet is enumerated here. The certificate
            # engine covers all alphabets without relying on this search.
            raw=np.hstack([scores(np.array(values)[sl]) for sl in np.array_split(words,1+len(words)//4096)])
            modes=([i,i+1],[i+4,i+5]) if size==2 else ([i,i+1,i+4,i+5],)
            for js in modes:
                if size==2:
                    w=words[raw[js].argmax(1)]
                else:
                    w=words[np.minimum(raw[js[:2]],raw[js[2:]]).argmax(1)]
                    w=np.vstack([w,w])
                levels,merit=refine(values,js,w)
                print(task,js,'trial',values,'refined',np.round(levels,3),
                      'word indices (one-based)',(w[:2]+1).tolist(),
                      'estimated loss dB',round(-10*np.log10(merit),5),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--continuous',action='store_true')
    p.add_argument('--task',choices=['EF','GH'])
    a=p.parse_args()
    if not a.continuous and not a.task:p.error('select --continuous or --task EF or --task GH')
    if a.continuous:
        for j in range(8):search(j)
    if a.task:propose(a.task)
