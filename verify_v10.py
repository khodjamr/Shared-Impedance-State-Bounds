"""Offline version-10 verifier. python verify_v10.py [--full] [--regenerate-v7]
Default: run the new algebra and provenance-independent checks, replay the archived v7 trees,
verify exact five-element decisions, rebuild the paper CSVs and compare bytes. --full also
runs the ten-load covers, source-decimal interval bridge and both independent ideal examples.
--regenerate-v7 additionally rebuilds all v7 data and proofs in a fresh temporary directory.
"""
import argparse,hashlib,os,subprocess,sys,tempfile
from pathlib import Path
def main():
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):raise SystemExit('Enable Python assertions.')
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--full',action='store_true')
    p.add_argument('--regenerate-v7',action='store_true');a=p.parse_args()
    base=Path(__file__).resolve().parent;v7=base/'coherent_v7';ext=base/'external'
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    def go(folder,*args):
        print('RUN',folder.name,*args,flush=True)
        subprocess.run([sys.executable,'-u',*map(str,args)],cwd=folder,env=env,check=True)
    go(base,'test_symbolic_bounds.py');go(base,'check_decision_scores.py')
    go(v7,'numerics/audit_outputs.py','reference');go(v7,'numerics/replay.py','reference')
    if a.full:
        go(ext,'run_all.py')
        go(base/'examples','Sector_Power_Proof_Check.py');go(base/'examples','Independent_Antenna_Proof.py','--full-sphere')
    else:
        go(ext,'self_check.py');go(ext,'verify_55.py')
    with tempfile.TemporaryDirectory(prefix='shared_states_') as t:
        d=Path(t)/'release';go(base,'make_release_data.py',d)
        for f in (base/'reference10').glob('*.csv'):
            if (d/f.name).read_bytes()!=f.read_bytes():raise ValueError('Different CSV: '+f.name)
        if a.regenerate_v7:
            g=Path(t)/'new_v7';go(v7,'numerics/run_v7.py',g)
            go(v7,'numerics/audit_outputs.py',g);go(v7,'numerics/replay.py',g)
            # Enclosed decisions and the 64-port count radii must match the release.
            import csv
            for name,keys in [('thresholds.csv',['geometry','feed_x','gap','lower_e','upper_e']),('state_counts_64.csv',['separate_K','exact_common_K_plus_one','common_radius','all_counts_radius'])]:
                def take(p):
                    with p.open() as f:return sorted(tuple(r[k] for k in keys) for r in csv.DictReader(f))
                if take(g/name)!=take(v7/'reference'/name):raise ValueError('Changed certified results: '+name)
    print('PASS: selected v10 checks and byte-identical regenerated figure/witness CSVs.')
if __name__=='__main__':main()

