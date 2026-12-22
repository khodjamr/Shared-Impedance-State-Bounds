"""Optional: authenticate the 55-port excerpts against a local checkout of the pinned upstream Git revision.
python check_upstream55.py /path/to/optimization-of-embedded-element-patterns-of-reactively-loaded-antenna-arrays
"""
import sys,hashlib,json
from pathlib import Path
if not __debug__:raise RuntimeError('Run without -O')
h=Path(__file__).resolve().parent/'array55';root=Path(sys.argv[1]);manifest=json.loads((h/'source_manifest.json').read_text())
def normalized(b):return b.replace(b'\r\n',b'\n')
for item in manifest['files']:
    p=root/item['path'];raw=p.read_bytes()
    # Accept local Git's optional checkout line-ending conversion, not different contents.
    for b in (raw,normalized(raw),normalized(raw).replace(b'\n',b'\r\n')):
        hdr=b'blob '+str(len(b)).encode()+b'\0'
        if len(b)==item['size'] and hashlib.sha1(hdr+b).hexdigest()==item['sha']:break
    else:raise ValueError('Different upstream blob: '+str(p))
    lines=b.decode().splitlines()
    if p.suffix=='.s55p':
        assert ' '.join(lines[38563:39333]).split()==(h/'S_at_5_GHz.txt').read_text().split()
    else:
        port=int(p.stem.split('[')[-1].split(']')[0])
        selected=[lines[31+2*phi*361+2*t].strip() for phi in [*range(25),*range(156,181)] for t in range(181)]
        assert selected==(h/f'source_port_{port}.txt').read_text().splitlines()
    print('MATCH',p.name)
