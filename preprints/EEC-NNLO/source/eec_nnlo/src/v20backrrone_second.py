"""Evaluate a specified mirror difference for central families."""
from v20rfseven_guard import install
if __name__=='__main__':install(852)
from v20backrrone_flipbase import *

def evaluate_base(T):
    D=[]
    for x,y in ((0,0),(1,0),(-1,0),(0,1)):
        zetas(x,y)
        for f in (isolate,splitG,double):f.cache_clear()
        V=defaultdict(lambda:P([]))
        for (idx,typ,h),q in T.items():
            if typ==0:d=double(tuple(h))
            elif typ==1:d=isolate(*h)
            else:d=splitG(*h)
            V[idx]+=jet(q*d)
        D.append(V)
    return D

def evaluate_logs(T):
    if not T:return {}
    import v20backgap01_logrun as E
    from itertools import product
    rows={i:defaultdict(dict)for i in (2,3)}
    for (idx,tag,z,m,i,j,n,r,p),q in T.items():
        E.put(rows[2+idx%2][tag],(idx,z,m,i,j,n,r,p),E.R(q))
    # The input flag in LogEngine is only used to batch two coefficient sets.
    for g in 'AC':
        if not any(rows[k][g]for k in rows):continue
        for k in rows:
            if not rows[k][g]:
                entry,v=next(iter(rows[5-k][g].items()))
                rows[k][g][(-1,*entry[1:])]=v
    result=defaultdict(lambda:s.S.Zero)
    for g in 'AC':
        if not rows[2][g]:continue
        v=E.interpolate(g,rows,6)
        print(g,'logarithm',len(v),flush=True)
        for d,e in product((1,-1),(5,-5)):
            R=E.LogEngine(g,d,e).run(v,6)
            for (k,i,m),coef in R.items():
                if i>=0:result[i,m]+=coef/4
    for i,m in result:
        if m<-4:assert s.expand(result[i,m])==0
    return result

def evaluate_groups(G):
    angular=defaultdict(lambda:P([]));linear=defaultdict(lambda:P([]));D={}
    for name,rows in G.items():
        print('mirror',name,len(rows),flush=True)
        W,A=split_terms(mirror_terms(rows,True))
        for src,dest in ((W,angular),(A,linear)):
            for (col,*h),q in src.items():
                i=D.setdefault((name,col),len(D))
                dest[(i,*h)]+=q
    H=evaluate_base(linear)
    L=evaluate_logs(angular)
    ans={name:{c:{str(j):'0'for j in range(-4,1)}for c in colors}for name in G}
    for (key,c),i in D.items():
        for n in range(5):
            v=convert([T[i][n]for T in H])+L.get((i,n-4),0)
            ans[key][colors[c]][str(n-4)]=str(s.expand(v))
    return ans

if __name__=='__main__':
    from v20backgap12_recast import second
    T={(k,g):rows for k in (3,2)for g,rows in second(k).items()}
    D=evaluate_groups(T)
    for k in (3,2):
        ans={n:r for (l,n),r in D.items()if k==l}
        print('ready',k,len(ans),flush=True)
        (results/f'v20backrrone_second_{k}.json').write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
