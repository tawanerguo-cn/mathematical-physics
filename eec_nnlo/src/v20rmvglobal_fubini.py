"""Certified intersections of two or more elimination orders on merged 11 chains."""
from v20rmvglobal_plan import *
def needed(F,D,S):
    seen={};todo=[S]
    while todo:
        mask=todo.pop()
        if mask in seen or mask==0:continue
        W=D[mask]
        T=None;valid=[]
        for j in range(len(names)):
            B=mask^(1<<j)
            if B>=mask or B not in D:continue
            if not any(cache[k].degrees()[j]for k in D[B]):continue
            H=step(D[B],j,56)
            if H is None:continue
            assert set(W)<=set(H)
            if T is not None and T<=set(H):continue
            valid.append(j)
            T=(T&set(H))if T is not None else set(H)
            if T==set(W):break
        assert T==set(W)
        for j in list(valid):
            if len(valid)==1:break
            H2=set.intersection(*(set(step(D[mask^(1<<k)],k,56))for k in valid if k!=j))
            if H2==set(W):valid.remove(j)
        seen[mask]=valid
        for j in valid:todo.append(mask^(1<<j))
    return seen
def main():
    rows=json.loads((results/'v20rmvglobal_plan.json').read_text(encoding='utf8'))
    details={}
    for i,r in enumerate(rows):
        P=r['plan']
        if P['method']!='graph':continue
        F=chart(tuple(r['B']),tuple(r['N']),P['fix'],P['style'])
        D,S=fubini(F)
        if not S:
            print('failed',i,flush=True)
            continue
        W=needed(F,D,S)
        q=S;active=[]
        while q:
            k=W[q][0]
            active.append(k)
            q^=1<<k
        path=''.join(names[j]for j in reversed(active))
        steps=flags(F,path,'fubini')
        roots=set(c for s in steps for v,c in s['roots'])
        assert not D[S]
        print('plan',i,len(D),len(W),path,roots,flush=True)
        details[i]=dict(S=S,masks=W,path=path,steps=steps)
    (results/'v20rmvglobal_fubini.json').write_text(json.dumps(details,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':main()
