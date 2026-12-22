"""Vary K on the same two-sector 64-port aperture. All state spacings are rational."""
import csv
from fractions import Fraction as Q
from pathlib import Path
from validated import iv,ivr,Aperture,quad,hi,lo

def floor7(q):return ((q.numerator*10**7)//q.denominator)/10**7
def pack(d):
    levels=sorted(d);return floor7(min((y-x)*10**8/(d[x]+d[y]) for x,y in zip(levels,levels[1:])))
def sweep(dst,ap,geom):
    rn=ap.row_norms()
    result=[]; assigned=[]
    for K in (2,4,8,16):
        p=K//2
        lows=[Q('-1.30')] if p==1 else [Q('-1.50')+Q('.40')*i/(p-1) for i in range(p)]
        highs=[Q('.45')] if p==1 else [Q('.35')+Q('.45')*i/(p-1) for i in range(p)]
        union={}; separate=[]; hs=[]
        for m,w in enumerate(geom[-2:]):
            levels=lows+highs
            if m:levels[-1]=Q('1.20')
            ids=[];counters=[0,0]
            for raw in w:
                v=int(raw);ids.append(p*v+counters[v]%p);counters[v]+=1
            assert set(ids)==set(range(K))
            x=[levels[i] for i in ids];vv=[iv.mpf(z.numerator)/z.denominator for z in x]
            u=ap.state(vv)[1];nt=iv.sqrt(quad(u,ap.G));h=ap.h_direct(u,90*m,512)
            assert h.a>ivr('.18').b;hs.append(lo(h,10**7)/10**7);D={}
            for i,(lev,j) in enumerate(zip(x,u[1:])):
                assert abs(j).a>0
                a,b,c=rn[i];en=max((a+b*v+c*v*v).b for v in (-2,2))
                beta=hi(nt*iv.sqrt(en)/abs(j),10**8)
                D[lev]=min(D.get(lev,beta),beta);union[lev]=min(union.get(lev,beta),beta)
                assigned.append([K,m+1,i+1,ids[i]+1,str(lev),beta/10**8])
            separate.append(pack(D))
        assert len(union)==K+1
        result.append([K,len(union),*separate,pack(union),min(*separate,pack(union)),*hs])
        print('K',K,'common-count range',result[-1][4:6],flush=True)
    for name,header,rows in [('state_counts_64.csv','separate_K,exact_common_K_plus_one,mode1_radius,mode2_radius,common_radius,all_counts_radius,h1_lower,h2_lower',result),
       ('state_assignments_64.csv','separate_K,mode,port,level_index,reactance_exact_fraction,row_beta_upper',assigned)]:
        with (dst/name).open('x',newline='') as f:
            out=csv.writer(f);out.writerow(header.split(','));out.writerows(rows)
if __name__=='__main__':
    import sys
    from run_v7 import LARGE
    c=LARGE[-1];iv.dps=110;sweep(Path(sys.argv[1]),Aperture(c[1],*c[2:5]),c)
