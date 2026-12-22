"""Numerical samples of the working-alphabet sets for Figure 2; not proof inputs."""
import csv
from pathlib import Path
import numpy as np
from witness import setup
from model import binary_vectors, R

def atlas(dst):
    c=('ring',4,'0.62','0.62','0','0.60','1101','1110')
    _,G,Z,targets,Bs=setup(c)
    with (dst/'alphabet_landscape.csv').open('x',newline='') as f, (dst/'alphabet_runs.csv').open('x',newline='') as rf:
        wr=csv.writer(f);runs=csv.writer(rf)
        wr.writerow(('low_state','high_state','best_error_mode1_with_floor','best_error_mode2_with_floor'))
        runs.writerow(('tolerance','y_index','first_x_index','last_x_index','class_0_neither_1_first_2_second_3_both'))
        for iy,b in enumerate(np.linspace(.15,1.35,41)):
            classes=[[],[]]
            for a in np.linspace(-1.9,-.7,41):
                _,V=binary_vectors(Z,a,b); rad=np.sum(V.conj()*(V@G.T),axis=1).real
                sup=rad+R*np.sum(abs(V[:,1:])**2,axis=1)
                es=[]
                for t,B in zip(targets,Bs):
                    h=np.sum(V.conj()*(V@B.T),axis=1).real/sup
                    ev=np.sqrt(np.maximum(0,1.-abs(V.conj()@(G@t))**2/(rad*np.vdot(t,G@t).real)))
                    es.append(np.min(ev[h>=.18]) if np.any(h>=.18) else np.inf)
                wr.writerow((round(a,5),round(b,5),*('NA' if not np.isfinite(e) else float(e) for e in es)))
                for arr,tau in zip(classes,(.10,.16)):arr.append(int(es[0]<=tau)+2*int(es[1]<=tau))
            for arr,tau in zip(classes,(.10,.16)):
                first=0
                for i in range(1,len(arr)+1):
                    if i==len(arr) or arr[i]!=arr[first]:
                        runs.writerow((tau,iy,first,i-1,arr[first]));first=i
if __name__=='__main__':
    import sys
    atlas(Path(sys.argv[1]))
