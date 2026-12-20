"""Rebuild RV11 flags, including the two codimension-two changes of variables."""
from v20rmvglobal_reduce import *
from hashlib import sha256

def ordered(F,p):
    if 'masks' not in p:
        yield from pathsets(F,p['path'],'full')
        return
    D={0:F}
    for m,js in sorted((int(k),v)for k,v in p['masks'].items()):
        assert js
        active=[]
        for j in js:
            W=D[m^(1<<j)]
            assert m>>j&1 and max(cache[t].degrees()[j]for t in W)==1
            H=step(W,j,56)
            assert H is not None
            active.append(set(H))
        D[m]=tuple(sorted(set.intersection(*active)))
    q=0
    for v in p['path']:
        j=names.index(v)
        assert j in p['masks'][str(q|(1<<j))]
        yield D[q],j
        q|=1<<j
    assert q==p['S']and not D[q]
def change(F,j,l,mode,side):
    x,y=a[j],a[l]
    def single(k):
        p=cache[k]
        if mode=='triangle':
            return p.compose(*[z if h not in (j,l)else x+y if h==(j if side else l)else x for h,z in enumerate(a)])
        assert not side and p.degrees()[l]<=1
        d=p.subs({names[l]:0});b=p.derivative(l)
        if mode=='ratio_inv':d,b=b,d
        return d+b*y*(1+x)
    U=fact_all([x,y,*(single(k)for k in F)])
    V=step(U,j,56)
    assert V and not step(V,l,56)and step(V,l,56)is not None
    return U,V

def classify(M,j,rem):
    H=defaultdict(set)
    for k in M:
        d,b=parts(k,j)
        assert d is not None
        if b is None or not d:continue
        def lc(u):
            return min((tuple(int(m[abs(x)-1])*(1 if x>0 else -1)for x in rem),c)for m,c in u.terms())
        (U,x),(V,y)=lc(d),lc(b)
        H[tuple(v-w for v,w in zip(U,V))].add(str(-x/y))
    return [[list(h),sorted(L)]for h,L in sorted(H.items())]
def validation(i,r,p,mode,side):
    F=source(r,p)
    if p['method']=='full':
        assert p['pivot']in r['I']and p['choice']in r['B']+[0]
    elif p['method']=='fubini':
        assert r['I']==[0,1,2,3]and r['N'][3:]==[7,15]and not r['R']and 7 in r['B']
        assert p['style']in (0,1)
    else:
        assert p['method']=='split'and r['N']==[0,1,3,7,15]and not r['R']and r['B']==[5,6]
    path=p['path'];dim=len(path)
    assert sorted(path)==list(names[:dim])and dim==2+len(r['I'])-1+len(r['B'])
    weights=p.get('signs',[1]*dim)
    assert all(t in (1,-1)for t in weights)
    signed=tuple((names.index(u)+1)*t for u,t in zip(path,weights))
    stages=list(ordered(F,p));special=''
    if mode:
        assert len(stages)==7
        W,k=stages[-2];l=stages[-1][1]
        U,V=change(W,k,l,mode,side)
        stages[-2:]=[(U,k),(V,l)]
        d=signed[:-2]
        if mode=='triangle':
            signed=d+((l+1,k+1)if side else(k+1,l+1))
        else:signed=d+(k+1,-l-1 if mode=='ratio_inv'else l+1)
        special=dict(mode=mode,side=side,U=U,V=V)
    assert all(pos(k)for k in F)
    for s in F:
        lc=min((tuple(int(m[abs(x)-1])*(1 if x>0 else -1)for x in signed),c)for m,c in cache[s].terms())[1]
        assert lc==1,(i,s,lc)
    out=[];euler=[]
    for n,(W,j)in enumerate(stages):
        rem=signed[n+1:]
        if mode and n==5:rem=(stages[-1][1]+1,)
        t=classify(W,j,rem)
        for k,L in t:
            assert set(L)<=roots and len(set(L)-{'-1'})<=1,(i,n,L)
            if set(L)not in ({'-1'},{'1'}):euler.append([n,k,L])
        out.append(t)
    return dict(path=path,signs=weights,tail=special,scales=out,euler=euler)

def main():
    guard(845)
    T=read('short');D=read('descent')
    data={};cnt=Counter();allrays=set();eu=set()
    for i,r in enumerate(T):
        if len(r['B'])==3:continue
        p=D.get(str(i),r['plan']);mode=''
        if i in (218,223,242,436):p=r['plan'];mode='triangle'
        if i in (435,445,479,485):mode='ratio_inv'if i in (445,485)else'ratio'
        h=[validation(i,r,p,mode,s)for s in range(2 if mode=='triangle'else 1)]
        data[i]=h
        flag=any(x['euler']for x in h)
        n=len(p['path'])
        cnt['Euler'if flag else'MZV']+=1
        cnt['dim'+str(n)+('Euler'if flag else'MZV')]+=1
        allrays.update(tuple(v)for v in r['ids'])
        if flag:eu.update(tuple(v)for v in r['ids'])
    assert len(data)==491 and len(allrays)==788
    assert allrays=={(g,i)for g,i,k,j,*_ in lanes()if k==j==1}
    print(cnt,'possible Euler rays',len(eu),flush=True)
    out=dict(counts=cnt,covered=len(allrays),potential_Euler=sorted(eu),entries=data,
             digest={k:sha256((results/f'v20rmvglobal_{k}.json').read_bytes()).hexdigest()for k in ('short','descent')})
    save('euler',out)
if __name__=='__main__':main()
