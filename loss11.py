"""Certified version 11 data. All certificate decisions use integers or fractions.
Directions G,H: total two-polarization power density divided by the feed power;
the 4*pi factor in gain cancels. Mode index 0..3 = E F G H, accepted;
4..7 = same order, incident. Code uses zero-based indices internally.
"""
import sys,csv,math,json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root/'external'))
import verify_certificate as v
from readmodel import getmodel,current_basis,gram,waves,powers
Q=v.Q
R=v.D
I=v.zi
ff=v.zr[0].copy()
ff[0]-=50*Q
fi=I[0]
S=200*Q
di=(R*S+np.outer(ff,ff)+np.outer(fi,fi),np.outer(ff,fi)-np.outer(fi,ff))
da=(R,np.zeros_like(R))
def point_inputs():
    net,e,_=getmodel()
    for theta in (0,20):
        field=e[:,0,theta//2,:]
        b=current_basis(net,field.conj().T@field/377.,5)[2]
        yield tuple(np.rint(u*Q).astype('int64').astype(object) for u in (b.real,b.imag))
B=[tuple(map(v.objs,z)) for z in v.O['native']]+list(point_inputs())
def denom(k):
    return (da,1) if k<4 else (di,S)
def pencil(k,t):
    d,s=denom(k)
    return tuple(t.denominator*s*b-t.numerator*e for b,e in zip(B[k%4],d))
def vertices():
    return np.stack([v.numerator([100 if mask>>j&1 else -100 for j in range(10)]) for mask in range(1024)])
# Joint cuts for the four two-mode tests, on the rational snapshot.
CUT=list(map(F,('0.0696','0.0297','0.254','0.224','0.065','0.0245','0.250','0.217')))
def replay(k,num,solo=False):
    by,uni=v.all_controls(num,[pencil(j,CUT[j]) for j in (k,k+1)])
    counts=[0,0];depth=0
    for c,box in by.items():
        h,d=v.cover(box)
        counts=[a+b for a,b in zip(h,counts)];depth=max(d,depth)
    print('Joint',k,counts,'depth',depth,flush=True)
    for m in range(2):
        for j in range(3):v.uniform_test(uni[m][j])
    if solo:
        count=sum(v.cover([a[0],a[0]])[0][0] for a in by.values())
        print('individual binary excluded',k,count,flush=True)
    else:count=0
    return counts,depth,count

# Proof inputs for complete continuous-tuning, reduced-alphabet and detuning tests.
params=json.loads((root/'inputs11'/'dual_witnesses.json').read_text())
eye=np.eye(11,dtype=object)
load_eye=np.diag(v.objs([0]+[1]*10))
zero=np.zeros_like(R)
# Ternary assignments are the same for the two power references, within each task.
THREE=[([-56,32,67],"2232331321","1113223111"),
       ([15,71,587],"2321222321","1231221111")]
TWO=[([-6,49],"2122221221","1112222111"),
     ([-31,48],"1112222111","2212222211"),
     ([-13,57],"1222221221","1112222111"),
     ([-25,47],"1112222111","2212222211")]
ORIGINAL=([-100,30,70],"2232322322","1122222211")
LAMBDA=list(map(F,['.10','.008','.055','.20','.107','.032','.14','.21']))
EPS=[F(11,10**7)]*4+[F(14,10**7)]*4
LIM=list(map(F,['.15','.06','.56','.52']*2))
def word(design,k):
    return [design[0][int(a)-1] for a in design[1+k%2]]
def pd(r,i):
    # Exact Hermitian Sylvester test; no floating eigenvalue enters a proof.
    assert (r==r.T).all() and (i==-i.T).all()
    for size in range(1,len(r)+1):
        x,y=v.bareiss([[(int(r[a,b]),int(i[a,b])) for b in range(size)] for a in range(size)])
        assert x>0 and y==0,(size,x,y)
def exact(k,x):
    cr,ci=v.numerator(x)
    ai=I+np.diag(v.objs([0]+[Q*q for q in x]))
    assert not np.any((R@cr-ai@ci)[1:]) and not np.any((ai@cr+R@ci)[1:])
    d,s=denom(k)
    return F(s*v.qform(cr,ci,*B[k%4]),v.qform(cr,ci,*d))
def ceiling(k):
    rec=params[k]
    assert rec['mode']=='EFGH'[k%4] and rec['power']==('accepted' if k<4 else 'incident')
    U=F(rec['upper'])
    y=v.objs([0]+rec['mu_numerator'])[:,None]
    # U D_p - B - Herm(diag(0,mu) A), scaled by 2 Q s times the lattice scale.
    d,s=denom(k)
    assert Q%U.denominator==0 and Q==10**8
    u=int(U*Q)
    pd(2*u*d[0]-s*(2*Q*B[k%4][0]+(y+y.T)*R),
       2*u*d[1]-s*(2*Q*B[k%4][1]+(y-y.T)*I))
    lo=exact(k,rec['free_ohm'])
    assert lo<U
    return lo-EPS[k],U+EPS[k]
def detune(k,x,U):
    # Matrix proof on the rounded network for every real symmetric series
    # perturbation of spectral norm <= 0.4 ohm; compare to NOMINAL optimum.
    t=F(79433,100000)*U+EPS[k]
    d,s=denom(k)
    lr,li=pencil(k,t)
    ar=R[1:]
    ai=(I+np.diag(v.objs([0]+[Q*q for q in x])))[1:]
    nr=ar.T@ar+ai.T@ai-(4*Q*Q//25)*load_eye
    ni=ar.T@ai-ai.T@ar
    lam=LAMBDA[k]
    u=lam.denominator*Q
    w=lam.numerator*t.denominator*s
    pd(u*lr+w*nr,u*li+w*ni)

def source_bridge():
    # The original interval verifier encloses the complete CST port transform,
    # the two sector forms and the 11-port network. Reuse its interval T.
    import verify_source as src
    for m,t in enumerate((0,20),2):
        g=src.iv.zeros(2,11)
        for j,tab in enumerate(src.samples):
            az,el,a,b,c,d=tab[t//2].split()
            assert F(az)==0 and F(el)==t
            g[0,j]=src.iv.mpc(a,b)
            g[1,j]=src.iv.mpc(c,d)
        fields=g*src.T
        err=src.check_components(src.adj(fields)*fields/377,*B[m])
        print('Point',t,'degrees: maximum component error < 1e-8; observed',err)
    assert ff@ff+fi@fi < (95*Q)**2 and np.trace(di[0])<328*Q*S
    # Margins 1e-6 exceed spectral errors under transfer, including D_i.
    pd(4*S*R[1:,1:]-di[0][1:,1:]-100*S*eye[1:,1:],-di[1][1:,1:])
    for k in range(4):
        a,b=pencil(k,LIM[k])
        pd(-a-100*LIM[k].denominator*eye,-b)
    ez=F(2,10**7)
    assert 2*ez+17*ez/5 < EPS[0] and 3*ez+19*ez/5 < EPS[4]
    assert F(79432,100000)**10 < F(1,10) < F(79433,100000)**10
    print('PASS: 11-port directions, feed loss, transfer and stability constants.')

def bounds(k):
    l,u=ceiling(k)
    t=word(THREE[k%4//2],k)
    b=word(TWO[k//2],k)
    w=exact(k,t)-EPS[k]
    q=exact(k,b)-EPS[k]
    c=CUT[k]+EPS[k]
    assert w<=u and q<=u
    # Recalibrated robustness: 0.01 ohm plus +/-0.5% pattern power.
    a=LIM[k]*(1 if k<4 else 2)/600
    assert (l-a)*F(79432,100000)*199 > (c+a)*201
    assert (w-a)*199 > (u+a)*F(79433,100000)*201
    detune(k,t,u)
    if k in (0,1):
        # Individual two-level subwords of the earlier three-state design.
        h=exact(k,word(ORIGINAL,k))-EPS[k]
        assert (l/c)**1000>10**125
        assert (u/h)**1000<10**97
    if k==5:
        assert exact(k,[-46]*3+[44]*4+[-46]*3)-EPS[k] > F(79433,100000)*u
    return l,u,c,q,w

def directed_db(r,upper):
    # The logarithm only proposes an integer centidecibel; exact exponent
    # comparison decides whether that outward rounding is valid.
    x=1000*math.log10(float(r))
    n=math.ceil(x) if upper else math.floor(x)
    assert n>0
    if upper:assert r**1000 < 10**n
    else:assert r**1000 > 10**n
    return f'{n//100}.{n%100:02d}'

def direct():
    # Independent check in incident-wave coordinates on unrounded fields.
    net,e,_=getmodel()
    forms=[gram(e,40,80,p,60) for p in (150,240)]
    for theta in (0,20):
        f=e[:,0,theta//2,:]
        forms.append(f.conj().T@f/377)
    out=[]
    for k in range(4):
        plans=[('continuous_accepted',params[k]['free_ohm']),
               ('continuous_incident',params[k+4]['free_ohm']),
               ('binary_accepted',word(TWO[k//2],k)),
               ('binary_incident',word(TWO[k//2+2],k)),
               ('ternary_both',word(THREE[k//2],k))]
        if k<2:plans.append(('original',word(ORIGINAL,k)))
        if k==1:plans.append(('F_binary_incident',[-46]*3+[44]*4+[-46]*3))
        for name,x in plans:
            a,d=waves(net,[x],R=5)
            ha=powers(forms[k],a,d)[0]
            hi=ha*d[0]
            assert 0<d[0]<=1 and 0<ha
            for j,y in ((k,ha),(k+4,hi)):
                assert abs(float(exact(j,x))-y)<float(EPS[j])
            out.append(['EFGH'[k],name,';'.join(map(str,x)),*[f'{v:.8f}' for v in (d[0],ha,hi)],f'{-10*math.log10(d[0]):.5f}'])
    return out

def outdec(x,up=False):
    y=-((-x*10**8)//1) if up else x*10**8//1
    return f'{y//10**8}.{y%10**8:08d}'
def evaluate(dst,full=False):
    if not __debug__: raise SystemExit('Enable assertions.')
    dst=Path(dst)
    if dst.exists(): raise FileExistsError('Use a fresh output path.')
    source_bridge()
    rows=[bounds(k) for k in range(8)]
    results=[];details=[];cases=[]
    verts=vertices() if full else None
    for k in (0,4,2,6):
        a=params[k]['power']
        pair='EF' if k%4==0 else 'GH'
        lo,hi,h3=[],[],[]
        for j in (k,k+1):
            l,u,c,q,w=rows[j]
            lo.append(l/c);hi.append(u/q);h3.append(u/w)
            details.append([params[j]['mode'],a,outdec(l),outdec(u,True),outdec(c,True),outdec(q),outdec(w),str(LAMBDA[j])])
        result=[pair,a,directed_db(min(lo),False),directed_db(max(hi),True),directed_db(max(h3),True)]
        assert 1<float(result[2])<=float(result[3]) and float(result[4])<1
        print('Loss (dB), pair, reference, binary lower/upper, ternary upper:',*result,flush=True)
        results.append(result)
        if full:
            counts,depth,solo=replay(k,verts,solo=(k%4==2))
            cases.append([pair,a,*counts,depth,solo])
    if full:
        # A different cutoff tests E alone in the incident-power problem.
        t=F('.073')
        by,_=v.all_controls(verts,[pencil(4,t)]*2)
        hits=sum(v.cover([a[0],a[0]])[0][0] for a in by.values())
        assert t+EPS[4]<F(79432,100000)*rows[4][0]
        print('Incident E alone: binary excluded, leaves',hits)
        cases.append(['E','incident',hits,0,'',hits])
    wave=direct()
    dst.mkdir()
    def save(name,header,r):
        with (dst/name).open('w',encoding='ascii',newline='') as fp:
            w=csv.writer(fp,lineterminator='\n')
            w.writerow(header.split());w.writerows(r)
    save('fig2_loss_bounds.csv','task power_reference binary_loss_lower_dB binary_loss_upper_dB ternary_feasible_upper_dB',results)
    save('power_enclosures.csv','mode reference continuous_lower continuous_upper cut_upper binary_witness_lower ternary_witness_lower detuning_multiplier',details)
    save('wave_checks.csv','mode design reactances_ohm_port2_to11 accepted_over_incident accepted_score incident_score mismatch_loss_dB',wave)
    if full:save('covers.csv','task reference first_exclusions second_exclusions max_depth individual_first_exclusions',cases)
    print('PASS: witness and dual inequalities, independent wave solves, robust radius and exact dB rounding.')
    if not full:print('Quick check: assumes archived binary exclusions; --full replays every cover.')

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('destination')
    p.add_argument('--full',action='store_true')
    a=p.parse_args()
    evaluate(a.destination,a.full)
