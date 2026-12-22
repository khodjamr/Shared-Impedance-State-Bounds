"""Reproduce the version-7 transmission certificates, tables and data for the Wolfram plots.
Usage: python numerics/run_v7.py NEW_FOLDER [--part small|large|all]"""
import argparse,csv,gzip,json,itertools,time,os
from pathlib import Path
import numpy as np
from validated import iv,ivr,Aperture,planted,quad,conj,fl,lo,hi,dot,mul,R,zero
from criteria import radius_cert,slope
from witness import primary_cases,candidate,setup,bitstring
from model import state_vector,steering,shape,flux,sector,matrices
from bernstein import raw_tables,net,prove,DEN
from atlas import atlas
from neighborhoods import run as neighborhoods
from alphabet_sizes import sweep as sweep_sizes

LARGE=[
 ('circle8',8,'0.82','0.82','0.06','0.75','00101010','10001010'),
 ('ellipse12',12,'1.30','1.05','0.10','0.75','000110101100','010000101111'),
 ('ellipse16',16,'2.15','1.70','0.14','0.75','0001111010111100','0100100101110100'),
 ('ellipse32',32,'3.70','3.05','0.16','0.75','00000110111010101010101110110000','10010000000001010101000111110010'),
 ('ellipse64',64,'7.40','6.05','0.18','0.75','0000000010110110111100110100111111111001011001111011011010000000','1010100100111111000000010011001010101101111110011110001010000101')]
def write(d,name,head,rows):
    with (d/name).open('x',newline='',encoding='utf8') as f:
        w=csv.writer(f);w.writerow(head.split(','));w.writerows(rows)
def writegz(path,obj):
    with path.open('xb') as f:
        with gzip.GzipFile(fileobj=f,mode='wb',mtime=0) as g:g.write(json.dumps(obj,separators=(',',':'),sort_keys=True).encode())
def enclosure_h(ap,u,ang):return ap.h(u,ang) if ap.n<=4 else ap.h_direct(u,ang,256 if ap.n<=16 else 512)
def fixedcase(ap,c):
    ts=[planted(ap,c[6+i],i,c[5])[1] for i in range(2)]
    hh=[enclosure_h(ap,t,i*90) for i,t in enumerate(ts)]
    assert all(h.a>=ivr('.18').b for h in hh),'premise: floor not proved'
    for t in ts:
        p=(sum((v*a for v,a in zip(t,ap.Z[0])),0)).real
        b=ap.supplied(t)-p
        assert b.a<=0<=b.b and float((b.b-b.a).b)<1e-13,'power/work mismatch'
    return ts,hh
def packed(ap,c,rows):
    T,beta,mj=radius_cert(ap,c[6:8],c[5])
    for k,(rad,m,i) in beta.items(): rows.append([c[0],c[1],c[4],c[5],float(k),m+1,i,rad/10**8])
    assert mj>0
    return T/10**7,mj
def small(dst):
    iv.dps=55
    cases=primary_cases(); targets=[]; certified=[]; slopes=[]; preds=[]; groups=[]; patterns=[]; maps=[]; audits=[]
    (dst/'certificates').mkdir()
    for base in [cases[0],cases[8],cases[-1]]:
        for gap in ('0.015','0.03','0.06','0.12'):cases.append(base[:5]+(gap,)+base[6:])
    groupkey=lambda c:(c[0],c[1],c[2],c[3],c[4])
    for geom,group in itertools.groupby(sorted(cases,key=groupkey),key=groupkey):
        tag,n,a,b,d=geom;ap=Aperture(n,a,b,d);raw=raw_tables(ap);ss=None
        for c in group:
            gap=c[5]; identifying=f'{tag}_d{d}_g{gap}';ts,hs=fixedcase(ap,c)
            if ss is None:
                ss=slope(ap,c[6:8]);slopes.append([tag,d,ss[0]/10**9,ss[1]/10**9,ss[2]])
            pack,active=packed(ap,c,groups)
            al,be,qs=candidate(c);us=[ap.state([ivr(be if w=='1' else al) for w in s])[1] for s in qs]
            es=[ap.cert_shape(t,u) for t,u in zip(ts,us)]; pows=[ap.h(u,m*90) for m,u in enumerate(us)]
            assert all(x.a>=ivr('.18').b for x in pows)
            top=max(hi(e,DEN) for e in es)
            if float(gap)==0:
                assert qs==list(c[6:8]) and abs(float(al)+1.3)<1e-12 and abs(float(be)-.45)<1e-12
                top=bot=0;ct=dep=leaf=0
            else:
                N=net(ap,raw,ts); bot=0;ct=dep=leaf=0
                for delta in (3,6,12,25,60,120,250,500,1000,2000,5000):
                    test=top-delta
                    if test<=0:break
                    ok,cc,dd,ll=prove(N,test)
                    if ok:bot,ct,dep,leaf=test,cc,dd,ll;break
                assert bot>0,'continuous-cover proof inconclusive: '+identifying
                writegz(dst/'certificates'/(identifying+'.json.gz'),{'case':list(c),'den':DEN,'lower_t':bot,'upper_t':top,'net':N,'nodes':ct,'depth':dep,'leaves':leaf})
            certified.append([tag,n,a,b,d,gap,bot/DEN,top/DEN,(top-bot)/DEN,ct,dep,leaf,pack,al,be,qs[0],qs[1],lo(pows[0],10**7)/10**7,lo(pows[1],10**7)/10**7])
            xy,G,Z,tt,Bs=setup(c)
            for m in range(2):
                ref=tt[m];u=state_vector(Z,[float(be if e=='1' else al) for e in qs[m]])
                C=steering(xy,np.arange(4096)*360/4096)
                e=shape(ref,u,G);pf=C@ref;wf=C@u
                cf=np.vdot(wf,pf)/np.vdot(wf,wf);sampleerr=np.linalg.norm(pf-cf*wf)/np.linalg.norm(pf)
                h,p=flux(u,G,Bs[m]);pwork=(Z[0]@u).real;res=abs(pwork-(np.vdot(u,G@u).real+.2*np.linalg.norm(u[1:])**2))
                assert abs(e-sampleerr)<2e-12 and e<=top/DEN+1e-10 and float(pows[m].a)-1e-11<=h<=float(pows[m].b)+1e-11
                assert abs(shape(ref,2.4j*u,G)-e)<1e-12 and res<1e-12
                targets.append([tag,d,gap,m+1,m*90,c[6+m],lo(hs[m],10**7)/10**7,hi(hs[m],10**7)/10**7,lo(pows[m],10**7)/10**7,hi(pows[m],10**7)/10**7,e,fl(es[m]),p])
                audits.append([identifying,m+1,abs(e-sampleerr),res,abs((np.mean(abs(wf)**2)/np.vdot(u,G@u).real)-1),'PASS'])
                if tag=='ring' and d=='0' and gap=='0.60':
                    z=steering(xy,np.arange(-180,181,2));nf=np.max(abs(pf)**2)
                    for ang,x,y in zip(range(-180,181,2),abs(z@ref)**2/nf,abs(z@u)**2/nf):
                        patterns.append([m+1,ang,x,y])
            if float(gap)>0:
                predlo=float(gap)*ss[0]/10**9;predhi=float(gap)*ss[1]/10**9
                preds.append([tag,d,gap,predlo,predhi,bot/DEN,top/DEN,max(abs(predhi-bot/DEN),abs(predlo-top/DEN))/(bot/DEN)])
            if (tag=='ring' and gap in ['0','0.30','0.60','0.90']) or (tag=='ellipse' and gap=='0.60'):
                for step in range(0,26):
                    tau=step/100
                    mark=('sufficient' if step*DEN>=100*top else ('insufficient' if bot and step*DEN<=100*bot else 'undecided'))
                    maps.append([tag,d,gap,tau,mark])
            print(identifying,'threshold',bot/DEN,top/DEN,'boxes',ct,'row',pack,flush=True)
    write(dst,'thresholds.csv','geometry,N,a,b,feed_x,gap,lower_e,upper_e,width,nodes,max_depth,rejected_leaves,packing_radius,shared_level_lo,shared_level_hi,word0,word90,h0_lower,h90_lower',certified)
    write(dst,'targets.csv','geometry,feed_x,gap,mode,sector_deg,planted_word,planted_h_lower,planted_h_upper,witness_h_lower,witness_h_upper,float_error,interval_error_mid,float_eta_rad',targets)
    write(dst,'slopes.csv','geometry,feed_x,lambda_lower,lambda_upper,dual_weight',slopes)
    write(dst,'prediction.csv','geometry,feed_x,gap,pred_lower,pred_upper,threshold_lower,threshold_upper,relative_discrepancy_upper',preds)
    write(dst,'packing_small.csv','geometry,N,feed_x,gap,level,mode,cell,radius_per_e_upper',groups)
    write(dst,'patterns.csv','mode,theta_deg,target_power_over_target_peak,witness_power_over_target_peak',patterns)
    write(dst,'decisions.csv','geometry,feed_x,gap,tolerance,binary_decision',maps)
    write(dst,'checks_small.csv','case,mode,angular_error_difference,power_balance_residual,angular_gram_relative_discrepancy,status',audits)
def large(dst):
    rows=[];groups=[]
    for c in LARGE:
        tag,n,a,b,d,gap,w1,w2=c;iv.dps=110 if n>=32 else 65
        print('Certifying',tag,flush=True)
        ap=Aperture(n,a,b,d);ts,hs=fixedcase(ap,c);pack,mj=packed(ap,c,groups)
        xy,G,Z=matrices(n,float(a),float(b),float(d));fh=[]
        for m,w in enumerate((w1,w2)):
            v=state_vector(Z,[.45+m*float(gap) if e=='1' else -1.3 for e in w]);hv,_=flux(v,G,sector(xy,m*90))
            # Direct high-order reference integration (Gauss 36 can lose some accuracy for the largest aperture).
            x,z=np.polynomial.legendre.leggauss(160);f=steering(xy,90*m+30*x)@v
            hv=(z@abs(f)**2/12)/(np.vdot(v,G@v).real+.2*np.linalg.norm(v[1:])**2)
            assert float(hs[m].a)<=hv<=float(hs[m].b);fh.append(hv)
        rows.append([tag,n,a,b,d,gap,w1,w2,pack,lo(hs[0],10**7)/10**7,lo(hs[1],10**7)/10**7,fh[0],fh[1],mj])
        print(tag,'strict tolerance',pack,'sector witnesses',fh,flush=True)
    write(dst,'larger_cases.csv','geometry,N,a,b,feed_x,gap,word0,word90,packing_radius,planted_h0_lower,planted_h90_lower,h0_check,h90_check,min_active_current_estimate',rows)
    write(dst,'packing_large.csv','geometry,N,feed_x,gap,level,mode,cell,radius_per_e_upper',groups)
    sweep_sizes(dst,ap,LARGE[-1])
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('output',type=Path);p.add_argument('--part',choices=['small','large','all'],default='all');args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=False);t=time.monotonic()
    if args.part in ('small','all'):small(args.output);atlas(args.output);neighborhoods(args.output)
    if args.part in ('large','all'):large(args.output)
    print('Completed in %.1f seconds'%(time.monotonic()-t))
if __name__=='__main__':main()
