"""Independent replay of all saved negative certificates using unbounded Python integers.
No SciPy, interval package or generation routine is imported. It checks the box-cover
logic from the stored outward nets. Regenerate the nets to check the model-to-net step.
Usage: python numerics/replay.py reference
"""
import gzip,json,csv,sys,itertools
from pathlib import Path
from decimal import Decimal
from functools import lru_cache

def cut(a,axis):
    if axis:
        a=tuple(zip(*a))
    line=a; left=[a[0]]; right=[a[-1]]
    while len(line)>1:
        line=tuple(tuple((x+y+1)//2 for x,y in zip(p,q)) for p,q in zip(line,line[1:]))
        left.append(line[0]);right.append(line[-1])
    flip=lambda t:tuple(zip(*t)) if axis else tuple(t)
    return flip(left),flip(right[::-1])
def alive(x): return any(any(v>=0 for v in row) for row in x)
def cover(obj):
    # Alternate visitation order relative to the generator. Never infer exclusion
    # from reaching a depth or work limit, or from failure of an optimizer.
    n=obj['case'][1];k=obj['lower_t'];den=obj['den']; assert den==100000 and 0<k<den
    cachecut=lru_cache(8192)(cut); words=obj['net']; g=[[],[]]
    assert set(words)==set(''.join(w) for w in itertools.product('01',repeat=n))
    for w,modes in words.items():
        assert len(modes)==2
        for m,(A,E,H) in enumerate(modes):
            for P in (A,E,H):
                assert len(P)==2*w.count('0')+1 and all(len(r)==2*w.count('1')+1 for r in P)
                assert all(type(v) is int and abs(v)<=2**46 for row in P for v in row)
            U=tuple(tuple(-((-k*k*a)//(den**2))-e for a,e in zip(ar,er)) for ar,er in zip(A,E))
            g[m].append((U,tuple(map(tuple,H))))
    todo=[(g,0)];nodes=leaves=deep=0
    while todo:
        group,d=todo.pop();nodes+=1;deep=max(d,deep)
        good=[[(u,h) for u,h in v if alive(u) and alive(h)] for v in group]
        if not all(good):leaves+=1;continue
        assert d<33,"unproved box"
        sons=[[[],[]],[[],[]]]
        for m,terms in enumerate(good):
            for u,h in terms:
                uv=cachecut(u,d%2);hv=cachecut(h,d%2)
                for j in (0,1):sons[j][m].append((uv[j],hv[j]))
        todo.extend((s,d+1) for s in sons)
    assert (nodes,deep,leaves)==(obj['nodes'],obj['depth'],obj['leaves'])
    assert nodes==2*leaves-1
    return nodes
def main(d):
    with (d/'thresholds.csv').open() as f: rows=list(csv.DictReader(f))
    certs={p.name[:-8]:p for p in (d/'certificates').glob('*.json.gz')}
    wanted={r['geometry']+'_d'+r['feed_x']+'_g'+r['gap']:r for r in rows if Decimal(r['gap'])>0}
    assert len(rows)==29 and len(certs)==len(wanted)==25 and set(certs)==set(wanted)
    total=0
    for name,p in sorted(certs.items()):
        with gzip.open(p,'rt') as f:o=json.load(f)
        r=wanted[name];case=o['case'];assert (case[0],case[4],case[5])==(r['geometry'],r['feed_x'],r['gap'])
        assert all(Decimal(r[k])*o['den']==o[t] for k,t in [('lower_e','lower_t'),('upper_e','upper_t')])
        total+=cover(o)
    print('PASS:',len(certs),'complete continuous-alphabet exclusion trees;',total,'boxes checked with Python integers.')
if __name__=='__main__':main(Path(sys.argv[1]))
