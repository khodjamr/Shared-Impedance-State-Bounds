"""Open neighborhoods of targets, plus a smooth non-realizable target in each mode.
Inputs are the printed, conservative exclusion endpoints. The paper proves the
angular triangle inequality makes the transfers independent of the perturbation."""
import csv
from pathlib import Path
from validated import *

def bounds(dst):
    out=[]
    for case,l,u,d,e in [('circle4','.13224','.13227','.03','.08'),
                          ('ellipse64','.0176998',None,'.004','.010')]:
        L=ivr(l);D=ivr(d);E=ivr(e)
        # L is strict for circle4, non-strict for ellipse64. Use strict tests in both.
        low=L*iv.sqrt(1-D**2)-D*iv.sqrt(1-L**2)
        assert D.b<E.a and E.b<low.a
        up='' if u is None else hi(ivr(u)*iv.sqrt(1-D**2)+D*iv.sqrt(1-ivr(u)**2),10**7)/10**7
        out.append((case,l,u or '',d,lo(low,10**7)/10**7,up,e,3))
    with (dst/'neighborhoods.csv').open('x',newline='') as f:
        w=csv.writer(f);w.writerow('geometry,anchor_lower,anchor_upper,ball_radius,new_shared_binary_lower,new_shared_binary_upper,test_tolerance,exact_states_in_entire_ball_at_test_tolerance'.split(','));w.writerows(out)
def tapered(dst):
    ap=Aperture(4,'.62','.62','0');kap=ivr('.03');n=768
    cs=[(iv.cos(2*iv.pi*j/n),iv.sin(2*iv.pi*j/n),1 if j in (0,n) else (4 if j%2 else 2)) for j in range(n+1)]
    powers=[[[[iv.mpc(1 if p==1 else 1+kap**2/2) for i in range(5)] for j in range(5)] for p in (1,2)] for m in (0,1)]
    for i,(x,y) in enumerate(ap.pts):
        for j,(xx,yy) in enumerate(ap.pts[:i]):
            dx=2*iv.pi*(x-xx);dy=2*iv.pi*(y-yy);D=iv.sqrt(dx**2+dy**2)
            sm=[[Czero(),Czero()] for m in (0,1)]
            for c,s,w in cs:
                t=dx*c+dy*s;ph=w*iv.mpc(iv.cos(t),iv.sin(t))
                for m,ct in enumerate((c,s)):
                    f=1+kap*ct;sm[m][0]+=ph*f;sm[m][1]+=ph*f**2
            for m in (0,1):
                for p in (1,2):
                    B=D+p
                    err=(2*iv.pi/n)**4/180*(1+kap)**p*(B**4+6*B**3+7*B**2+B)
                    v=sm[m][p-1]/(3*n)+iv.mpc(widen(err),widen(err))
                    M=powers[m][p-1];M[i][j]=v;M[j][i]=conj(v)
    rows=[]
    for m,w in enumerate(('1101','1110')):
        u=planted(ap,w,m,'.60')[1];Q,S=powers[m];c=mul(Q,u);T=quad(u,S)
        v=solve(ap.G,c)[1];rad=quad(u,ap.G)
        residual=1-dot(c,v).real/T;angle=1-sq(dot(u,c))/(T*rad)
        assert residual.a>0 and angle.a>0
        er=iv.sqrt(angle); rr=iv.sqrt(residual);assert er.b<kap.a
        rows.append([m+1,w,lo(rr,10**7)/10**7,hi(rr,10**7)/10**7,lo(er,10**7)/10**7,hi(er,10**7)/10**7,n])
    with (dst/'unplanted_examples.csv').open('x',newline='') as f:
        w=csv.writer(f);w.writerow('mode,reference_word,out_of_range_fractional_norm_lower,out_of_range_fractional_norm_upper,reference_shape_error_lower,reference_shape_error_upper,Simpson_panels'.split(','));w.writerows(rows)
def run(dst):
    iv.dps=55
    bounds(dst);tapered(dst)
if __name__=='__main__':
    import sys
    run(Path(sys.argv[1]))
