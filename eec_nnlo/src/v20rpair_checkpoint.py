"""Archive or restore completed N=5 three-gluon groups, without computing more."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rpair_run5 import build,results,group
import os,sys,hashlib,json,zipfile,re
manifest=results/'v20rpair_resume5.json'
archive=manifest.with_suffix('.zip')
def sha(x):return hashlib.sha256(x).hexdigest()
def save():
    srcmeta=json.loads((results/'v20rpair_multi5.json').read_text(encoding='utf8'))
    todo=[];done=0;written=0;total=0;files={}
    def add(p):
        data=p.read_bytes();files[p.name]=sha(data)
        Z.writestr(p.name,data)
        return data
    assert 'V20RPAIR_COST_CAP' not in os.environ
    tmp=archive.with_suffix('.part')
    with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=3)as Z:
        add(build/'v20rpair_axis.txt')
        for row in srcmeta['rows']:
            c=row['id'];f=build/f'v20rpair_src5_{c}.txt'
            assert sha(add(f))==row['source']
            record=dict(id=c,direction=row['direction'],expected=row['groups'],complete=[],missing=[])
            for i,q,h in group(c,f):
                key=sha(''.join(q).encode())[:16]
                base=f'v20rpair_job5_{c}_{i}_{key}'
                paths=list(build.glob(base+'*.out'))
                total+=1
                if not paths:
                    record['missing'].append(i)
                    continue
                assert len(paths)==1
                p=paths[0];text=add(p).decode('ascii')
                lines=text.splitlines()
                scale=list(map(int,lines[0].split()))
                assert len(scale)==2 and all(x>0 for x in scale)
                assert all(len(x.split())==10 for x in lines[1:])
                for x in lines[1:]:
                    a=list(map(int,x.split()));assert a[0]in (0,1)
                log=results/(p.stem+'.log')
                data=log.read_bytes()
                pat=rf'{c} n=5 records (\d+) candidates (\d+) written (\d+)'
                m=re.search(pat,data.decode('utf8'));assert m and int(m[1])==len(q)
                done+=1;written+=len(q)
                record['complete'].append(dict(group=i,rows=len(q),out=p.name,terminal=len(lines)-1,log=log.name,
                                              log_sha256=sha(data),candidates=int(m[2]),accepted=int(m[3])))
            assert len(record['complete'])+len(record['missing'])==row['groups']
            todo.append(record)
    tmp.replace(archive)
    obj=dict(scheme='N=5 RR m=2, b=-epsilon; three-gluon directions only, no unfinished group is included.',
             complete=done,total=total,missing=total-done,rows=written,
             other_colours=['FFf','FAf','Fff','S'],groups=todo,files=files,sha256=sha(archive.read_bytes()))
    manifest.write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
    print('archived',done,'/',total,written,archive.stat().st_size)
def restore(write=False):
    obj=json.loads(manifest.read_text(encoding='utf8'))
    assert sha(archive.read_bytes())==obj['sha256']
    if write:build.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(archive)as Z:
        assert set(Z.namelist())==set(obj['files'])
        for k,h in obj['files'].items():
            assert re.fullmatch('v20rpair_[0-9a-z_]+[.](out|txt)',k)
            p=build/k;data=Z.read(k)
            assert sha(data)==h
            if write:
                if p.exists():assert sha(p.read_bytes())==h,p
                else:
                    with p.open('xb')as f:f.write(data)
    for row in obj['groups']:
        for q in row['complete']:
            assert sha((results/q['log']).read_bytes())==q['log_sha256']
    print('archive checked',obj['complete'],'groups',len(obj['files']),'files','restore'if write else 'no writes')
if __name__=='__main__':
    if '--save' in sys.argv:save()
    restore('--restore'in sys.argv)
