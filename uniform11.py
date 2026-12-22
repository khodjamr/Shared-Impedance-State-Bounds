"""One common state: proof on the entire real axis, not just the trial loads.
Run after loss11.py. The continuous bounds and source transfer are checked there.
"""
import csv
import sys
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import loss11 as m
v=m.v
# Proposal reactance, two rational snapshot cuts in mode order.
cases=[(0,'31.009','0.034310','0.014660'),(4,'32.278','0.019856','0.007495'),
       (2,'20.932','0.130920','0.114850'),(6,'20.148','0.069215','0.059880')]

def halve(x):
    # Exact midpoint subdivision in Python integers; both child polygons
    # are multiplied by 2**degree. Only their signs matter.
    d=len(x)-1
    y=x*(1<<d)
    l=[y[0]];r=[y[-1]]
    for n in range(d):
        y=(y[:-1]+y[1:])//2
        l.append(y[0]);r.append(y[-1])
    return v.objs(l),v.objs(r[::-1])

def visit(a,b,depth=0):
    if a.max()<0:return 1,0
    if b.max()<0:return 0,1
    if depth>=28:raise AssertionError('Undecided one-state interval')
    l,r=zip(halve(a),halve(b))
    return tuple(sum(s) for s in zip(visit(*l,depth+1),visit(*r,depth+1)))

def build(dest):
    # For a single variable the coefficients of the current numerator group by
    # Hamming weight. Each bin is a sum, not an average; gram_controls divides
    # by the degree-20 binomial coefficients up to one common positive scale.
    T=np.zeros((11,2,11),dtype=object)
    for i,x in enumerate(m.vertices()):T[i.bit_count()]+=x
    net,e,_=m.getmodel()
    forms=[m.gram(e,40,80,p,60) for p in (150,240)]
    for t in (0,20):
        f=e[:,0,t//2,:]
        forms.append(f.conj().T@f/377)
    rows=[]
    for i,x,c1,c2 in cases:
        cuts=[F(c1),F(c2)]
        p=[v.gram_controls(T[:,0,:],T[:,1,:],*m.pencil(i+j,cuts[j]),10,0)[:,0] for j in range(2)]
        counts=[visit(*(mat@z for z in p)) for mat in v.transforms(20)]
        n,n2=map(sum,zip(*counts))
        lo=[];hi=[]
        a,d=m.waves(net,[[float(x)]*10],R=5)
        for j in range(2):
            k=i+j
            l,u=m.ceiling(k)
            h=m.exact(k,[F(x)]*10)
            direct=m.powers(forms[k%4],a,d)[0]*(1 if k<4 else d[0])
            assert abs(float(h)-direct)<float(m.EPS[k])
            lo.append(l/(cuts[j]+m.EPS[k]))
            hi.append(u/(h-m.EPS[k]))
        ref=m.params[i]['power']
        task='EF' if i%4==0 else 'GH'
        rows.append([task,ref,x,c1,c2,n,n2,m.directed_db(min(lo),False),m.directed_db(max(hi),True)])
        print(*rows[-1])
    with Path(dest).open('x',encoding='ascii',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('task reference uniform_ohm first_snapshot_cut second_snapshot_cut first_exclusions second_exclusions one_loss_lower_dB one_loss_upper_dB'.split())
        w.writerows(rows)
if __name__=='__main__':build(sys.argv[1])
