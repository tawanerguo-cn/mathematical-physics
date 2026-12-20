"""Prepare a standalone CPU job without credentials. Run in a clean working directory."""
from pathlib import Path
import tarfile,base64,sys,hashlib,textwrap
root=Path(__file__).resolve().parents[1]
def prepare(kind):
    assert kind in ['fix','remote','repeat']
    stem={'fix':'v5fix','remote':'v5input','repeat':'v5b'}[kind]
    out={'fix':'v5fix','remote':'v5out','repeat':'v5b'}[kind]
    src=root/f'src/v5{kind}.py'
    inputs=['src/exch.cpp','src/v4b_geom.hpp','src/v5d4.hpp','src/v5d4_moment.cpp','build/v5d4/tree.inc','build/v5d4/uc12.inc']
    if kind!='fix':inputs+=['src/v5uv.cpp','src/v5d4.cpp','build/v5uv.hpp']
    dst=root/'build'/'v5jobs'/kind;dst.mkdir(parents=True,exist_ok=True)
    p=dst/(stem+'.tgz')
    with tarfile.open(p,'w:gz') as tar:
        for name in inputs:tar.add(root/name,arcname=name,recursive=False)
    code=src.read_text()
    assert 'import' in code
    blob=base64.b64encode(p.read_bytes()).decode()
    key=hashlib.sha256((blob+code).encode()).hexdigest()[:12]
    (dst/'start.py').write_text(f"""import os,subprocess as sp,sys,base64
from pathlib import Path
base=Path('eec5_{key}');base.mkdir(exist_ok=True)
os.chdir(base)
if not Path('started').exists():
    Path('{stem}.tgz').write_bytes(base64.b64decode({blob!r}))
    Path('runner.py').write_text({code!r})
    with open('job.log','w') as lg:
        proc=sp.Popen([sys.executable,'-u','runner.py'],stdout=lg,stderr=lg,start_new_session=True)
    Path('started').write_text(str(proc.pid))
print(base,Path('started').read_text(),os.cpu_count())
""")
    (dst/'read.py').write_text(f"""import base64,zlib,json
from pathlib import Path
base=Path('eec5_{key}')
print((base/'job.log').read_text()[-900:])
p=base/'{out}.json'
if p.exists():
    rows=json.loads(p.read_text())
    print('records',len(rows))
    print('RESULT:',base64.b64encode(zlib.compress(p.read_bytes())).decode())
""")
    print(dst,'expected',dict(remote=24,repeat=10,fix=9)[kind])
if __name__=='__main__':
    if len(sys.argv)==2:prepare(sys.argv[1])
    elif len(sys.argv)==3:
        from base64 import b64decode
        import zlib,json,math
        part,path=sys.argv[1:]
        st=Path(path).read_text().split('RESULT: ')[-1].splitlines()[0]
        data=json.loads(zlib.decompress(b64decode(st)))
        assert len(data)==dict(remote=24,repeat=10,fix=9)[part]
        for r in data:
            assert not r.get('status',0) and len(r['result'])==dict(quad=4,moment=3,uvld=64)[r['task'][0]]
            assert all(map(math.isfinite,r['result']))
        dst=root/f'build/v5jobs/{part}/validated.json'
        dst.write_text(json.dumps(data,indent=1)+'\n')
        print(dst)
