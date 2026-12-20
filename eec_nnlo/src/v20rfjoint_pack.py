"""Combine a two-sector radial integral and its unsplit analytic face."""
from v20rfjoint import *
def attach(i,c=0):
    path=fname(i,c)
    d=json.loads(path.read_text(encoding='utf8'))if path.exists()else dict(id=i,c=c,ids=[i],rows=len(select(i,c)[3]),phases={})
    if 'b'in d:return d
    H=json.loads(jointpath(i,c).read_text(encoding='utf8'))
    assert H['joint'] and H['i']==i and H['c']==c and H['div']=={}
    for I,g,sec,w in chosen(i,c):
        key=str((g,sec))
        r=workpath(i,c,g,sec)
        if key not in d['phases']:
            assert r.exists(),r
            d['phases'][key]=json.loads(r.read_text(encoding='utf8'))
        v=d['phases'][key]
        if g!=(12,):continue
        assert tuple(v['I'])==I and tuple(v['J'])==g and v['sector']==sec
        v.update(joint=jointpath(i,c).name,done=True,div={},correction=(H['correction'] if sec==0 else {}))
        v['b']=total([v['raw'],v['correction']])
    d['joint_face_note']='One unpartitioned face shared by the two J=12 sectors. Its correction is recorded once under sector 0.'
    write(path,d)
    return group(i,c,engine=memory)
if __name__=='__main__':
    from v20rfseven_guard import install
    install(1050)
    for a in sys.argv[1:]:attach(int(a))
