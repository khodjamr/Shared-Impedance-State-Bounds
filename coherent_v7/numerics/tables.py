"""Typeset table bodies from source CSVs. No plotting. Usage: python numerics/tables.py reference fresh_tables"""
import csv,sys
from pathlib import Path
from decimal import Decimal as D, ROUND_FLOOR
def down(x,k):return f'{D(str(x)).quantize(D(1).scaleb(-k),rounding=ROUND_FLOOR):.{k}f}'
def read(d,n):
    with (d/n).open() as f:return list(csv.DictReader(f))
def run(d,out):
    out.mkdir(exist_ok=False,parents=True)
    def rows(name,arr):
        macro=''.join(w.title() for w in name.split('_'))
        (out/(name+'.tex')).write_text('% Generated from version-7 CSV data.\n'+'\\newcommand{\\'+macro+'}{%\n'+''.join(' & '.join(seq)+r' \\%'+'\n' for seq in arr)+'}\n',encoding='ascii')
    th=read(d,'thresholds.csv'); pred=read(d,'prediction.csv'); ss=read(d,'slopes.csv')
    tab=[]
    for disp in ('0','0.04','0.08','0.12'):
        tab.append([disp]+[f'{D(next(r["lower_e"] for r in th if r["geometry"]=="ring" and r["feed_x"]==disp and D(r["gap"])==g)):.5f}' for g in map(D,('.30','.60','.90'))])
    rows('threshold_rows',tab)
    tab=[]
    for geom,disp,lab in [('ring','0','Circle, 0'),('ring','0.08','Circle, 0.08'),('ellipse','0.04','Ellipse, 0.04')]:
        lam=next(r for r in ss if r['geometry']==geom and r['feed_x']==disp)
        p=[r for r in pred if r['geometry']==geom and r['feed_x']==disp and D(r['gap'])<=D('.12')]
        worst=max(D(r['relative_discrepancy_upper'])*100 for r in p)
        tab.append([lab,f'{D(lam["lambda_lower"]):.6f}',f'{worst.quantize(D(".01"),rounding="ROUND_CEILING"):.2f}'])
    rows('slope_rows',tab)
    rows('large_rows',[[r['N'],r['a']+', '+r['b'],r['feed_x'],down(r['packing_radius'],7),down(min(D(r['planted_h0_lower']),D(r['planted_h90_lower'])),3)] for r in read(d,'larger_cases.csv')])
    rows('count_rows',[[r['separate_K'],r['exact_common_K_plus_one'],down(r['common_radius'],7),down(r['all_counts_radius'],7),down(min(D(r['h1_lower']),D(r['h2_lower'])),3)] for r in read(d,'state_counts_64.csv')])
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]))
