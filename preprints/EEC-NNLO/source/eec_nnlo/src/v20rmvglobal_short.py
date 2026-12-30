"""Search for flags with small rational alphabets. Recheck every elimination after selection."""
from v20rmvglobal_plan import *
from v20rmvglobal_fubini import needed
from v20rfguard import guard
def read(name):return json.loads((results/f'v20rmvglobal_{name}.json').read_text(encoding='utf8'))
def save(name,data):(results/f'v20rmvglobal_{name}.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
@lru_cache(None)
def pos(t):return all(c>0 for k,c in cache[t].terms())
@lru_cache(150000)
def leads(t,j,rem):
    d,b=parts(t,j)
    if b is None or not d:return None
    def lead(p):
        return min((tuple(int(m[k])for k in rem),c)for m,c in p.terms())[1]
    return str(-lead(d)/lead(b))
roots={'-1','-2','-1/2','1'}
def valid(W,j,seq,mode):
    L=set(leads(t,j,seq)for t in W)-{None}
    if mode==0:return L<={'-1'}
    if mode==1:return L<=roots and (not seq or L<={'-1'})
    return L<=roots
@lru_cache(40000)
def search(F,mode):
    if not F:return ()
    if mode<2 and any(not pos(t)for t in F):
        if mode==0:return
        if sum(any(cache[t].degrees()[j]for t in F)for j in range(9))>1:return
    rank=[]
    for i,u in enumerate(names):
        ds=[cache[f].degrees()[i]for f in F]
        if max(ds)==1:rank.append((sum(ds)+(5 if i<2 else 0),i))
    for _,j in sorted(rank):
        T=step(F,j,28)
        if T is None:continue
        path=search(T,mode)
        if path is not None and valid(F,j,path,mode):return (j,)+path
def splitcore():
    X,Y,U,V,l,t,z=a[:7]
    R=one;x=X+U;r=R+V
    T=X+Y+R;S=x+Y+r
    L=T+(1+l)*V
    A=X*(1+t)+Y*(1+z)
    D=A+R*(1+t)*(1+z)
    return fact_all((X,Y,R,U,V,l,t,z,x,r,S,L,1+l,A,D))
def strict(r):
    P=r['plan']
    args=tuple(tuple(r[k])for k in ('N','I','R','B'))
    N,I,R,B=args
    if P['method']=='graph':return
    if (N,I,R,B)==((0,1,3,7,15),(0,1,2,3),(),(5,6)):
        path='cefdgab'
        return dict(method='split',path=path,mode=2,steps=flags(splitcore(),path))
    opt=(P['fix'],P['pivot'],P['choice'])
    charts=[opt]+[u for u in product((2,0,1),I,(*B,0))if u!=opt]
    configs=[]
    for fix,piv,t in charts:
        F=physical(*args,fix,piv,t)['polys']
        configs.append((F,dict(fix=fix,pivot=piv,choice=t,method='full')))
    for mode in range(3):
        for F,q in configs:
            seq=search(F,mode)
            if seq:
                p=''.join(names[j]for j in seq)
                return dict(**q,path=p,mode=mode,steps=flags(F,p))
def main():
    guard(870)
    D=read('plan');G=read('fubini')
    counts=Counter();letters=Counter();bad=[]
    for i,r in enumerate(D):
        if str(i)in G:
            u=G[str(i)];q=r['plan']
            v=dict(fix=q['fix'],style=q['style'],method='fubini',mode=3,**u)
        else:
            v=strict(r)
            if v is None:bad.append(i);v=r['plan'];v['mode']=4
        letters.update(c for s in v['steps']for k,c in s['roots'])
        counts[v['mode']]+=1
        r['plan']=v
        if i%100==0:print(i,counts,'cache',len(cache),len(bad),flush=True)
    print(counts,letters,bad,flush=True)
    save('short',D)
if __name__=='__main__':main()
