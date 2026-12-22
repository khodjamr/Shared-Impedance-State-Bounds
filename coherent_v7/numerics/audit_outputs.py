"""Fast consistency audit of the released CSVs. Python standard library only.
Usage: python numerics/audit_outputs.py reference. Use replay.py for proof replay."""
from pathlib import Path
import csv,sys,math
from fractions import Fraction as F
from decimal import Decimal as D
def tab(d,n):
    with (d/(n+'.csv')).open() as f:return list(csv.DictReader(f))
def run(d):
    th=tab(d,'thresholds'); tt=tab(d,'targets'); fl=tab(d,'checks_small')
    key=lambda r:(r['geometry'],D(r['feed_x']),D(r['gap']))
    lookup={key(r):r for r in th}
    assert len(lookup)==len(th)==29 and len(tt)==len(fl)==58
    for k,r in lookup.items():
        l,u,w=map(D,(r['lower_e'],r['upper_e'],r['width']))
        assert u-l==w==(D('.00003') if k[2] else 0)
        assert all(len(r[z])==4 and len(set(r[z]))==2 for z in ('word0','word90'))
        assert min(D(r[z]) for z in ('h0_lower','h90_lower'))>=D('.18')
        if k[2]:assert 0<D(r['packing_radius'])<=u and int(r['nodes'])==2*int(r['rejected_leaves'])-1
    for r in tt:
        assert min(D(r[z]) for z in ('witness_h_lower','planted_h_lower'))>=D('.18')
        assert float(r['float_error'])<=float(lookup[key(r)]['upper_e'])+1e-12
    assert all(r['status']=='PASS' and max(float(r[k]) for k in ('angular_error_difference','angular_gram_relative_discrepancy','power_balance_residual'))<1e-12 for r in fl)
    dec=tab(d,'decisions');assert len(dec)==442
    for r in dec:
        t=D(r['tolerance']);z=lookup[key(r)];l=D(z['lower_e']);u=D(z['upper_e'])
        assert r['binary_decision']==('sufficient' if t>=u else 'insufficient' if t<=l else 'undecided')
    s={(r['geometry'],D(r['feed_x'])):r for r in tab(d,'slopes')};p=tab(d,'prediction')
    assert len(s)==5 and len(p)==25
    for r in p:
        k=key(r);sl=s[k[:2]]
        assert abs(float(r['pred_lower'])-float(k[2])*float(sl['lambda_lower']))<2e-15
        assert abs(float(r['pred_upper'])-float(k[2])*float(sl['lambda_upper']))<2e-15
        assert D(r['threshold_lower'])==D(lookup[k]['lower_e']) and D(r['threshold_upper'])==D(lookup[k]['upper_e'])
    for r in tab(d,'larger_cases'):
        assert int(r['N'])==len(r['word0'])==len(r['word90']) and D(r['packing_radius'])>0
        assert all(D(r[low])<=D(r[check]) and D(r[low])>=D('.18') for low,check in [('planted_h0_lower','h0_check'),('planted_h90_lower','h90_check')])
    levels=tab(d,'state_assignments_64');counts=tab(d,'state_counts_64')
    assert len(levels)==512 and [int(r['separate_K']) for r in counts]==[2,4,8,16]
    def rad(dd):
        v=sorted(dd);z=min((b-a)/(dd[b]+dd[a]) for a,b in zip(v,v[1:]));return F(int(z*10**7),10**7)
    for r in counts:
        K=int(r['separate_K']);ds=[{},{}];allv={}
        for rr in levels:
            if int(rr['separate_K'])!=K:continue
            m=int(rr['mode'])-1;v=F(rr['reactance_exact_fraction']);be=F(rr['row_beta_upper'])
            for grp in (ds[m],allv):grp[v]=min(be,grp.get(v,be))
        assert len(ds[0])==len(ds[1])==K and len(allv)==K+1
        rr=[rad(z) for z in ds+[allv]];assert rr==[F(r[n]) for n in ('mode1_radius','mode2_radius','common_radius')]
        assert min(rr)==F(r['all_counts_radius'])>0
    nb=tab(d,'neighborhoods');assert len(nb)==2
    for r in nb:
        case=r['geometry'];lower=D(lookup[('ring',D(0),D('.60'))]['lower_e']) if case=='circle4' else D(counts[0]['common_radius'])
        assert lower==D(r['anchor_lower']);d0=D(r['ball_radius']);tol=D(r['test_tolerance'])
        assert d0<tol<D(r['new_shared_binary_lower'])
        assert float(r['new_shared_binary_lower'])<=math.sin(math.asin(float(lower))-math.asin(float(d0)))+1e-15
    for r in tab(d,'unplanted_examples'):
        assert 0<D(r['out_of_range_fractional_norm_lower'])<=D(r['out_of_range_fractional_norm_upper'])<D(r['reference_shape_error_upper'])<D('.03')
    grid=tab(d,'alphabet_landscape');runs=tab(d,'alphabet_runs');assert len(grid)==41**2
    for tau in (D('.10'),D('.16')):
        rowmap={}
        for r in runs:
            if D(r['tolerance'])!=tau:continue
            for j in range(int(r['first_x_index']),int(r['last_x_index'])+1):
                ij=(int(r['y_index']),j);assert ij not in rowmap
                rowmap[ij]=int(r['class_0_neither_1_first_2_second_3_both'])
        assert len(rowmap)==len(grid)
        for i,r in enumerate(grid):
            code=sum(bit for bit,name in [(1,'best_error_mode1_with_floor'),(2,'best_error_mode2_with_floor')] if r[name]!='NA' and D(r[name])<=tau)
            assert rowmap[divmod(i,41)]==code
        assert (3 in rowmap.values())==(tau==D('.16'))
    assert len(tab(d,'patterns'))==362
    print('PASS: CSV endpoints, witnesses, powers, curves, working-alphabet samples, all 442 decisions, target perturbations and four state-count tables agree.')
if __name__=='__main__':run(Path(sys.argv[1]))
