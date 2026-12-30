from pathlib import Path
import zipfile,hashlib
import sys
assert len(sys.argv)==2 and sys.argv[1].isdigit()
base=Path.cwd()
assert (base/'EEC_NNLO_Codex_Prompt.md').exists()
files=[]
for d in ('data','src','tests','results','derivations'):
    files.extend(p for p in Path(d).rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.suffix not in {'.pyc','.tmp','.so'} and not p.is_symlink())
files.extend(Path(x) for x in ['README.md','STATUS.md','requirements.txt','report.md','EEC_NNLO_Codex_Prompt.md',*sorted(Path('.').glob('report_v*.md')),'refs/mcfm/Wbb/fsl.f','refs/reference/eerad.tar.gz','refs/NOTICE.md','refs/mcfm/LICENSE','refs/mcfm/gpl-3.0.txt','refs/mcfm/Wbb/fpp.f','refs/mcfm/Wbb/fpm.f'] if Path(x).is_file())
name=base.parent/('EEC_NNLO_research_v'+sys.argv[1]+'.zip')
assert not name.exists(), 'Select an unused version number or explicitly move the old output first'
with zipfile.ZipFile(name,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=7) as f:
    rows=[]
    for p in sorted(files):
        data=p.read_bytes()
        f.writestr('eec_nnlo/'+p.as_posix(),data)
        rows.append(hashlib.sha256(data).hexdigest()+'  '+p.as_posix())
    f.writestr('eec_nnlo/SHA256SUMS','\n'.join(rows)+'\n')
print(len(files),name.stat().st_size)
with zipfile.ZipFile(name,'r') as f:assert f.testzip()==None
