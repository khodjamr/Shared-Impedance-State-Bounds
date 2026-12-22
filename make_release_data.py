"""Regenerate the data used in the v10 figure and external witness table. No plotting.
Trace the same certified boxes as the independent verifier; export exact dyadic bounds.
Usage: python make_release_data.py NEW_OUTPUT_DIRECTORY  (never overwrites files)."""
import sys,csv,io
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from itertools import combinations
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE/'external'))
import verify_55 as g
import verify_certificate as c
import numpy as np

def trace(root):
    leaves=[]
    def visit(channels, bounds, depth):
        live=[]
        for m,channel in enumerate(channels):
            keep=[]
            for block in channel:
                k=block[np.max(block,axis=(1,2))>=0]
                if len(k): keep.append(k)
            if not keep:
                leaves.append((*bounds,m));return
            live.append(keep)
        assert depth<32
        ax=depth%2
        halves=[[c.split(block,1+ax) for block in one] for one in live]
        mid=(bounds[2*ax]+bounds[2*ax+1])/2
        for side in (0,1):
            new=list(bounds);new[2*ax+1-side]=mid
            visit([[pair[side] for pair in mode] for mode in halves],new,depth+1)
    visit(root,[F(0),F(1),F(0),F(1)],0)
    assert sum((b-a)*(d-l) for a,b,l,d,m in leaves)==1
    for (a,b,l,d,m),(e,f,h,i,n) in combinations(leaves,2):
        assert min(b,f)<=max(a,e) or min(d,i)<=max(l,h)
    return leaves

def save(p,header,rows):
    with p.open('x',encoding='ascii',newline='') as stream:
        out=csv.writer(stream,lineterminator='\n');out.writerow(header);out.writerows(rows)

def main(out):
    if not __debug__:raise RuntimeError('Python -O is not supported.')
    out.mkdir(exist_ok=False,parents=True)
    targets=list(map(F,('.0108','.0032','.00164','.00066','.078','.034')))
    words=[[250]*5,[-20]*5,[250,-100,250,250,-100],[-20,-20,-100,-100,-100],
           [30,30,70,30,70,30,30,70,30,30],[-100,-100,30,30,30,30,30,30,-100,-100]]
    mats=[tuple(map(g.objs,p)) for p in g.ob['1']]
    mats += [tuple(map(g.objs,p)) for p in c.O['native']]
    sectors=[(112,140,156,180),(8,48,0,24),(104,120,0,24),(48,64,156,180),
             (40,80,150,210),(40,80,240,300)]
    rows=[];coverpol=[];values=[]
    for m,((r,s),t,w,sect) in enumerate(zip(mats,targets,words,sectors)):
        cr,ci=(g.v55(w) if m<4 else c.numerator(w));D=g.DD if m<4 else c.D
        h=F(c.qform(cr,ci,r,s),c.qform(cr,ci,D,np.zeros_like(D)))
        assert h>t+(F(6,10000000) if m<4 else F(11,10000000))
        rows.append(['ABCDEF'[m],55 if m<4 else 11,*sect,str(t),';'.join(map(str,w)),str(h.numerator),str(h.denominator),f'{100*float(h):.8f}'])
        if m in (2,3):
            floor=F('.001635') if m==2 else F('.000655');p=5 if m==2 else 2
            lr=floor.denominator*r-floor.numerator*D;li=floor.denominator*s
            g.inertia(lr,li);coverpol.append(g.exterior(lr,li))
            values.append(np.stack([g.restricted_num(p,[100 if k>>j&1 else -100 for j in range(4)],g.zr55,g.zi55) for k in range(16)]))
    save(out/'external_witnesses.csv',['sector','physical_ports','theta_min_deg','theta_max_deg','phi_min_deg','phi_max_deg','floor_fraction_exact','reactances_ohm_in_port_order','snapshot_h_numerator','snapshot_h_denominator','snapshot_h_percent'],rows)
    by,_=g.all_controls(tuple(values),coverpol);rows=[];cnt=Counter()
    for (i,j),v in by.items():
        cells=trace(v);hit,_=g.cover(v);assert hit==[sum(x[-1]==m for x in cells) for m in (0,1)]
        for a,b,l,d,m in cells:
            cnt[m]+=1
            rows.append([i,j,float(a+i),float(b+i),float(l+j),float(d+j),'CD'[m]])
    assert cnt=={0:16,1:10}
    save(out/'fig1_certified_boxes.csv',['x_chart','y_chart','x_left','x_right','y_bottom','y_top','excluded_mode'],rows)
    print('PASS: six exact witness quotients, 26 disjoint terminal boxes, six complete charts.')
if __name__=='__main__':
    if len(sys.argv)!=2:raise SystemExit(__doc__)
    main(Path(sys.argv[1]).resolve())

