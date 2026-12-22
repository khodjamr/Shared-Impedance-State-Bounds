"""Verify the version 11 release offline. Run with --full --regenerate-v7 for all checks."""
import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path

def main():
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        raise SystemExit('Run with assertions enabled.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--full',action='store_true',help='rebuild all exclusion covers and verify source intervals')
    p.add_argument('--regenerate-v7',action='store_true',help='regenerate the earlier coherent-field references')
    p.add_argument('--new-only',action='store_true',help='skip the earlier studies')
    args=p.parse_args()
    if args.new_only and args.regenerate_v7:p.error('cannot regenerate v7 with --new-only')
    root=Path(__file__).resolve().parent
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1')
    flags=['--full'] if args.full else []
    def run(*a):
        subprocess.run([sys.executable,'-B','-u',*a],cwd=root,check=True,env=env)
    if not args.new_only:
        run('verify_v10.py',*flags,*(['--regenerate-v7'] if args.regenerate_v7 else []))
    with tempfile.TemporaryDirectory(prefix='loss_v11_') as tmp:
        out=Path(tmp)/'regenerated'
        run('loss11.py',str(out),*flags)
        run('uniform11.py',str(out/'uniform.csv'))
        names={'uniform.csv','power_enclosures.csv','fig2_loss_bounds.csv','wave_checks.csv'}
        if args.full:names.add('covers.csv')
        assert {f.name for f in out.iterdir()}==names
        for name in sorted(names):
            if (out/name).read_bytes()!=(root/'reference11'/name).read_bytes():
                raise ValueError('Different output: '+name)
    print('PASS: version 11, '+('all new exclusion covers and ' if args.full else 'quick checks and ')+str(len(names))+' byte-identical regenerated CSV files.')
if __name__=='__main__':main()
