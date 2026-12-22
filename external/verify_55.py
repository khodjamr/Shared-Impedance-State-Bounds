"""Five-element 55-port array; certify K*=2 and K*=3 for two different pairs of sectors."""
from verify_port_bound import *
ob=json.loads((HERE/'array55_model.json').read_text())
zr55,zi55=map(objs,ob['Z']);assert (zr55==zr55.T).all() and (zi55==zi55.T).all()
DD=zr55+np.diag(objs([0,5*Q,5*Q,5*Q,5*Q,5*Q]))
def v55(x):
    a=[[(zr55[i,j]+(5*Q if i==j else 0),zi55[i,j]+(Q*x[i-1] if i==j else 0)) for j in range(1,6)]+[(-zr55[i,0],-zi55[i,0])] for i in range(1,6)]
    return objs(bareiss(a,True)).T
def qs(M,p):
    d0,i0=bareiss([r.copy() for r in M]);assert i0==0 and d0!=0
    def quad(x):
        a=[(zr55[p,j]+(5*Q if p==j else 0),zi55[p,j]+(x*Q if p==j else 0)) for j in range(6)]
        d,i=bareiss([r+[cin(z)] for r,z in zip(M,a)]+[a+[(0,0)]])
        assert i==0;return -d if d0>0 else d
    v=quad(0);u=quad(1);w=quad(-1)
    return u+w-2*v,u-w,2*v
def verify(step):
    bb=[tuple(map(objs,z)) for z in ob[step]]
    words=[[250]*5,[-20]*5,[250,-100,250,250,-100],[-20,-20,-100,-100,-100]]
    targets=list(map(Fraction,('.0108','.0032','.00164','.00066')))
    for i,((r,s),x,t) in enumerate(zip(bb,words,targets)):
        cr,ci=v55(x);v=Fraction(qform(cr,ci,r,s),qform(cr,ci,DD,np.zeros_like(DD)))
        assert v>t+Fraction(2,10**6)
        print('sector','ABCD'[i], 'witness percent',100*float(v))
    relaxed=[Fraction('.01079'),Fraction('.00319'),Fraction('.001635'),Fraction('.000655')]
    pencils=[]
    for i,(t,(r,s)) in enumerate(zip(relaxed,bb)):
        l=(t.denominator*r-t.numerator*DD,t.denominator*s);pencils.append(l)
        M=inertia(*l)
        if i<2:
            a,b,c=qs(M,5);q=lambda x:a*x*x+b*x+c
            assert q(-150)>0 and q(80)>0
            if i==0:assert a<0
            else:assert a>0 and -300*a+b<0 and 160*a+b>0
    print('Single published port row 55: A requires x outside [-150,80] ohms, B requires x strictly inside. One common state is impossible; two uniform witnesses meet the two floors.',flush=True)
    polys=[];vs=[]
    for k,lr in zip([5,2],pencils[2:]):
        polys.append(exterior(*lr));vs.append(np.stack([restricted_num(k,[100 if b>>j&1 else -100 for j in range(4)],zr55,zi55) for b in range(16)]))
    by,uni=all_controls(tuple(vs),polys);hits=[0,0]
    for ch,v in by.items():
        h,deep=cover(v);hits=[a+b for a,b in zip(hits,h)];print(' chart',ch,h,deep)
    # Check each selected mode separately really needs TWO. For a uniform assignment a complete current line is physically required.
    for (r,s) in pencils[2:]:
        d=5;num=np.stack([v55([100 if b>>j&1 else -100 for j in range(d)]) for b in range(1<<d)])
        T=np.zeros((d+1,2,6),dtype=object);np.add.at(T,[i.bit_count() for i in range(1<<d)],num)
        P=gram_controls(T[:,0,:],T[:,1,:],r,s,0,d)
        for J in transforms(2*d):uniform_test(upper_tick(P@J.T)[0])
    print('CERTIFIED K_C=K_D=2, K_shared=3: four-row upper bounds, excluding C or D respectively on',hits,'leaves (grid step',step,'deg).',flush=True)
if __name__=='__main__':
    for step in ('1','2'):
        print('55-port array, sector integration at',step,'degree spacing',flush=True);verify(step)
