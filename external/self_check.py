"""Identity tests independent of the interval-cover decisions, on all three projective charts."""
from verify_55 import *
from math import comb
from fractions import Fraction as F
def basis(d,t):return [F(comb(d,i))*t**i*(1-t)**(d-i) for i in range(d+1)]
def eval_ctrl(C,u,v):
    return sum(w*C[i,j]*z for i,w in enumerate(basis(len(C)-1,u)) for j,z in enumerate(basis(len(C[0])-1,v)))
def ab(chart,t):return [(F(1),t-1),(1-t,t),(-t,F(1))][chart]
def check():
    f=F('.001635');br,bi=map(objs,ob['1'][2])
    L=(f.denominator*br-f.numerator*DD,f.denominator*bi);om=5
    L2=exterior(*L);N=4;word=[0,1,1,0];a=word.count(0);b=N-a
    # Integer numerator vertices are separately multi-affine; reconstruct their control polynomial.
    T=np.zeros(((a+1)*(b+1),2,15),dtype=object);n0=sum(1<<j for j in range(N) if word[j]==0);n1=(1<<N)-1-n0
    for mask in range(1<<N):
        w=restricted_num(om,[100 if mask>>j&1 else -100 for j in range(N)],zr55,zi55)
        T[(mask&n0).bit_count()*(b+1)+(mask&n1).bit_count()]+=w
    P=gram_controls(T[:,0,:],T[:,1,:],*L2,a,b);M=math.lcm(*(comb(2*a,k) for k in range(2*a+1)))*math.lcm(*(comb(2*b,k) for k in range(2*b+1)))
    for cx,cy in product(range(3),repeat=2):
        t,u=F(1,2),F(1,5);alpha=ab(cx,t);beta=ab(cy,u)
        z=[100*(x[1]-x[0])/sum(x) for x in (alpha,beta)]
        assert all(k.denominator==1 for k in z)
        xx=[int(z[k]) for k in word];v=restricted_num(om,xx,zr55,zi55)
        Qval=qform(*v,*L2)
        c=transforms(2*a)[cx]@P@transforms(2*b)[cy].T
        assert eval_ctrl(c,t,u)==M*Qval*sum(alpha)**(2*a)*sum(beta)**(2*b)
    # Direct two-dimensional kernel determinant against its exterior-power form.
    x=[-62,17,83,20];keep=[1,2,3,4];free=[0,5];Uc=[]
    for p in free:
        A=[[(zr55[i,j]+(Q*R if i==j else 0),zi55[i,j]+(Q*x[k] if i==j else 0)) for j in keep]
           +[(-zr55[i,p],-zi55[i,p])] for k,i in enumerate(keep)]
        r=bareiss(A,True);det=r[0];u=[(0,0)]*6;u[p]=det
        for j,wi in zip(keep,r[1:]):u[j]=wi
        Uc.append(objs(u).T)
    (xr,xi),(yr,yi)=Uc;ar,ai=L
    vv=qform(xr,xi,ar,ai);ww=qform(yr,yi,ar,ai)
    zreal=xr@(ar@yr-ai@yi)+xi@(ar@yi+ai@yr);zim=xr@(ar@yi+ai@yr)-xi@(ar@yr-ai@yi)
    cr,ci=restricted_num(5,x,zr55,zi55)
    assert vv*ww-zreal*zreal-zim*zim==-(det[0]**2+det[1]**2)*qform(cr,ci,*L2)
    print('PASS: exact Bernstein evaluation vs direct port solves on all nine chart orientations; direct compressed determinant vs exterior-power test.')
if __name__=='__main__':check()
