"""Cross-check all nonempty unshifted faces by a second projective gauge."""
from v20jetdbl_gram_tree import *
from v20jetdbl_over_euler import delta

def verify():
    bank=json.loads((results/'v20jetdbl_gram_tree.json').read_text(encoding='utf8'))
    ctx.cap=16
    out={}
    for c in [1,2]:
        for i,(k,L)in enumerate(forest(c).items()):
            if i not in (3,8):continue
            F,D,E,path,bad=inspect(k,L)
            choice={3:3,8:22}[i]
            alt=F.paths(D)[choice][1]
            rays=audit(D,E,alt,False)
            faces=[t for t in rays if not t[1]and t[2]<=0]
            info,corr=match(D,E,F.vars,alt,dict(bad=faces))
            print(c,i,k,alt,faces,info['last'],flush=True)
            assert info['zero']
            if i==8:assert not corr
            unit=evaltree(k,c,data=L,choice=choice,kind=method(k))
            answer={str(i):str(v)for i,v in combine(unit['b'],corr).items()}
            ref=bank[str((c,i))]
            diff=delta(answer,ref['b'])
            print('difference',diff,flush=True)
            out[str((c,i))]=dict(I=k[0],p=k[1],old=path,alternate=alt,before=unit['b'],match=info,difference=diff)
            (results/'v20jetdbl_gram_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    assert all(not t['difference']for t in out.values())
if __name__=='__main__':verify()

