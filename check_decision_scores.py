"""Exact normalized guaranteed-performance comparison from the certified floors.
Run after verifying the covers; this corollary consumes, not replaces, their proofs."""
from fractions import Fraction as Q
from pathlib import Path
import csv
root=Path(__file__).resolve().parent
def check_scores(data):
    ws={r['sector']:r for r in csv.DictReader((data/'external_witnesses.csv').open())}
    for letters,cut,eps,expected in [('CD',('.001635','.000655'),'.0000006',('.998','1.017')),
                                   ('EF',('.074','.032'),'.0000011',('.949','1.021'))]:
        # One of the two cuts fails for any binary alphabet. The three-state
        # witnesses need different words, not the same word in both modes.
        cap=[];witness=[]
        for k,c in zip(letters,cut):
            row=ws[k];t=Q(row['floor_fraction_exact'])
            h=Q(int(row['snapshot_h_numerator']),int(row['snapshot_h_denominator']))
            cap.append((Q(c)+Q(eps))/t);witness.append((h-Q(eps))/t)
        upper,lower=max(cap),min(witness)
        assert upper<Q(expected[0]) and lower>Q(expected[1])
        print(letters,': best binary normalized margin <=',float(upper),
              '; three-state feasible margin >=',float(lower))
    print('PASS: both comparisons use source-data margins and exact rational arithmetic.')
if __name__=='__main__':check_scores(root/'reference10')

