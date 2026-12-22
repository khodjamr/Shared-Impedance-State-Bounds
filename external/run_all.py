"""Re-run all proof checks. No regeneration or internet access. Python >= 3.10."""
import subprocess,sys,os
from pathlib import Path
if not __debug__:raise SystemExit("Run without -O.")
base=Path(__file__).resolve().parent
env=os.environ.copy();env['OPENBLAS_NUM_THREADS']='1'
for args in [['self_check.py'],['verify_55.py'],['verify_port_bound.py'],['verify_certificate.py','all'],['verify_55_source.py']]:
    print('\nVERIFY:',*args,flush=True)
    subprocess.run([sys.executable,'-u',*args],cwd=base,env=env,check=True)
print('\nALL STATE-COUNT AND SOURCE CHECKS PASSED.')
