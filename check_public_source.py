"""Optional provenance audit (network required, about 235 MB). Does not modify the package.
python check_public_source.py
Retrieves exactly eleven complete files at the public revision, authenticates their Git
blob IDs, then compares the released excerpts to the original network and pattern lines.
"""
import hashlib,json,shutil,sys,tempfile,subprocess,urllib.parse,urllib.request
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
ext=Path(__file__).resolve().parent/'external'
def main():
    m=json.loads((ext/'array55/source_manifest.json').read_text())
    commit='d7688299930dfdc96039058296db4d16bc413f60'
    assert commit in m.values()
    prefix='https://raw.githubusercontent.com/asalm1/optimization-of-embedded-element-patterns-of-reactively-loaded-antenna-arrays/'+commit+'/'
    with tempfile.TemporaryDirectory(prefix='salmi_public_') as tmp:
        root=Path(tmp)
        def one(item):
            p=root/item['path'];p.parent.mkdir(parents=True,exist_ok=True)
            with urllib.request.urlopen(prefix+urllib.parse.quote(item['path'],safe='/'),timeout=70) as h,p.open('xb') as f:shutil.copyfileobj(h,f,length=2**20)
            h=hashlib.sha1(b'blob '+str(item['size']).encode()+b'\0')
            with p.open('rb') as f:
                for chunk in iter(lambda:f.read(2**20),b''):h.update(chunk)
            if p.stat().st_size!=item['size'] or h.hexdigest()!=item['sha']:raise ValueError('Source hash mismatch: '+str(p))
            return item['sha']
        with ThreadPoolExecutor(max_workers=2) as jobs:
            for sha in jobs.map(one,m['files']):print('Upstream blob:',sha,flush=True)
        subprocess.run([sys.executable,str(ext/'check_upstream55.py'),str(root)],check=True)
if __name__=='__main__':main()

