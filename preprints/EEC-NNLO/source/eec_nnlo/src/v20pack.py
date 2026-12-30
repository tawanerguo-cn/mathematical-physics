"""Create or verify the v20 project archive. Pure Python, checked SHA-256 and ZIP CRC."""
from pathlib import Path
from zipfile import ZipFile, ZIP_STORED, ZIP_DEFLATED
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json, os, sys, time

ROOT=Path(__file__).resolve().parents[1]
TARGET=ROOT.parent/'EEC_NNLO_research_v20.zip'
WORK=ROOT/'build'/'v20release'
PART=WORK/'pending.zip'
META=WORK/'files.json'
BASE='eec_nnlo/'
SUM='SHA256SUMS'
OLD='SHA256SUMS_v19'

def scan():
    out={}
    def visit(path,rel):
        with os.scandir(path) as stream:
            for f in stream:
                if f.name in {'__pycache__','.pytest_cache','.git','.tmp','build','.cache','.venv'}:continue
                if f.is_symlink() or (hasattr(f,'is_junction') and f.is_junction()):raise ValueError(f.path)
                if f.is_dir():visit(f.path,rel+f.name+'/')
                elif f.is_file():
                    k=rel+f.name
                    if k==SUM or f.name.endswith(('.tmp','.pyo','.pyc','.part')):continue
                    v=f.stat()
                    out[k]=[v.st_size,v.st_mtime_ns]
    visit(ROOT,'')
    assert len(out)==len(set(k.casefold() for k in out))
    return out
def old_table(p):
    return {k:h for line in p.strip().splitlines() for h,k in [line.split('  ',1)]}
def read1(name):
    b=(ROOT/name).read_bytes()
    return name,b,sha256(b).hexdigest()
def check1(f):
    d=sha256()
    while v:=f.read(1<<20):d.update(v)
    return d.hexdigest()
def emit(f,names,sums):
    tm=time.perf_counter()
    with ThreadPoolExecutor(10) as ex:
        for j in range(0,len(names),12):
            for name,b,h in ex.map(read1,names[j:j+12]):
                flag=ZIP_STORED if name.endswith(('.gz','.npz','.zip','.png','.pdf','.jpg')) else ZIP_DEFLATED
                f.writestr(BASE+name,b,compress_type=flag,compresslevel=3 if flag else None)
                sums[name]=h
            if j and j%1200==0:print(j,len(names),round(time.perf_counter()-tm,2),flush=True)
def package(mode):
    WORK.mkdir(parents=True,exist_ok=True)
    now=scan()
    sums={}
    if mode=='stage':
        if PART.exists():raise FileExistsError(PART)
        with ZipFile(PART,'x',allowZip64=True) as f:emit(f,sorted(now),sums)
        META.write_text(json.dumps([now,sums]),encoding='utf8')
        print('staged',len(sums),PART.stat().st_size)
        return
    if TARGET.exists():raise FileExistsError(TARGET)
    if mode=='finish':
        prev,sums=json.loads(META.read_text(encoding='utf8'))
        names=sorted(k for k in now if prev.get(k)!=now[k])
        stale={BASE+k for k in prev if now.get(k)!=prev[k]}
        for k in stale:sums.pop(k[len(BASE):])
    else:
        names=sorted(now);stale=set()
    with ZipFile(PART,'a' if mode=='finish' else 'x',allowZip64=True) as f:
        if stale:
            f.filelist[:]=[e for e in f.filelist if e.filename not in stale]
            for name in stale:f.NameToInfo.pop(name)
        emit(f,names,sums)
        assert set(now)==set(sums)
        v19=old_table((ROOT/OLD).read_text(encoding='utf8'))
        assert len(v19)==3053 and all(sums[k]==h for k,h in v19.items())
        out=''.join(f'{sums[k]}  {k}\n'for k in sorted(sums)).encode()
        f.writestr(BASE+SUM,out,compress_type=ZIP_DEFLATED)
    assert scan()==now,'inputs changed during final pass'
    with (WORK/'SHA256SUMS.new').open('wb')as w:w.write(out)
    os.replace(WORK/'SHA256SUMS.new',ROOT/SUM)
    verify(PART)
    PART.rename(TARGET)
    with TARGET.open('rb')as s:check=check1(s)
    note=dict(archive=TARGET.name,bytes=TARGET.stat().st_size,sha256=check,
              files_in_zip=len(sums)+1,sha256_matched=len(sums),original_files=3053,
              uncompressed_bytes=sum(e[0]for e in now.values())+len(out),crc='all matched')
    TARGET.with_suffix('.zip.sha256').write_bytes((check+'  '+TARGET.name+'\n').encode())
    TARGET.with_suffix('.verification.json').write_text(json.dumps(note,indent=2)+'\n',encoding='utf8')
    print(note)
def verify(p):
    with ZipFile(p)as f:
        names=f.namelist()
        raw=f.read(BASE+SUM)
        assert raw==(ROOT/SUM).read_bytes()
        table=old_table(raw.decode())
        assert len(names)==len(set(names))==len(table)+1
        assert set(names)=={BASE+SUM}|{BASE+k for k in table}
        for k,h in table.items():
            with f.open(BASE+k)as r:assert check1(r)==h,k
        assert all(table[k]==h for k,h in old_table(f.read(BASE+OLD).decode()).items())
        print('verified CRC and content hashes',len(table),flush=True)
if __name__=='__main__':
    mode=sys.argv[1]if len(sys.argv)>1 else'verify'
    if mode=='verify':verify(TARGET)
    elif mode in ('stage','finish','package'):package(mode)
    else:raise ValueError(mode)
