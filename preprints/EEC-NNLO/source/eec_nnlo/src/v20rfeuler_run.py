"""Finite energy Euler trees. All factors through b^9 already divided in partition()."""
import gc,json,sys,time
from collections import defaultdict
from flint import ctx,fmpq as Q,fmpq_poly as Poly,fmpq_series as Rat
from v20rfeuler import partition,records,source,guard
from v20rfour import results,degree
from v20rfthirteen import expr,valid
from v20jthirteen import FractionChart, RatioFraction
from v20jseven import rank
from v20jfull_energy import project
from v20rayaudit import audit
from v20rfpush import run as push
from v20tree import plus
from v20jfull_split import total
from v20jthirteen_fast import compact2
from v20jfull_compact import compact
import sympy as s
ctx.cap=14
ctx.threads=1
EFILE=results/'v20rfeuler.json'

ORDERS={(164,3):(4,11,1,10,2,0),(164,0):(4,1,3,2,7,11),
        (172,3):(2,11,0,4,10,1),(172,0):(11,3,0,4,8,1),
        (200,3):(5,11,6,0,1),(200,0):(3,1,2,7,11)}
def bank():
    A=defaultdict(dict)
    for i,c in records():
        B=partition(*source(i,c))
        for (I,p,J),T in B.items():
            if len(p)==3:continue
            if I==(13,13,15):
                assert T==B[(13,15,15),p,J]
                continue
            A[i,p[0]][c]=((I,p,J),T)
    return dict(A)

def unit(idx,key,T,combine=True):
    I,p,J=key
    edge=p[0]
    order=ORDERS[idx,edge]
    cls=FractionChart
    if idx==172 and edge==0:
        assert J==(10,)
        T=[(n,(x,y,s,r),(b,a,d,v,e),q,i)for n,(x,y,r,s),(a,b,v,d,e),q,i in T]
        p=(1,4);J=(6,);cls=RatioFraction
    R=cls(I,p,J)
    W=expr(R,T)
    if idx!=200 and edge==3 and combine:
        # The additional T and the additional W terms differ by a single u.
        a,h=R.K.product([(R.alpha,1)])
        assert a==1
        W={plus(k,h):v for k,v in W.items()}
    D,E=R.lean(W)
    E={k:Poly(v.coeffs())for k,v in E.items()if v}
    if idx==200 and edge==3:
        D,E=project(D,E)
    return D,E,order

def inspect(B):
    for (idx,edge),Z in sorted(B.items()):
        t=rank({c:data for c,(k,data)in Z.items()})
        print('source',idx,edge,'dependent',t,flush=True)
        for c,(k,U)in Z.items():
            if c in t:continue
            D,E,o=unit(idx,k,U)
            paths=audit(D,E,list(o),False)
            bad=[(r,w)for r,s,w in paths if s==0 and w<=0]
            print('case',idx,edge,c,len(D),len(E),o,valid(D,o),len(paths),bad,flush=True)
            gc.collect()

def evaluate(i,e,c,key,t,show=False,limit=5):
    st=time.monotonic()
    D,E,o=unit(i,key,t)
    rays=audit(D,E,list(o),False)
    assert not [x for x in rays if x[1]==0 and x[2]<=0]
    terms=len(E)
    E=compact2(E,D)
    if show:print('initial',i,e,c,len(t),terms,len(E),o,round(time.monotonic()-st,2),flush=True)
    ans=push(D,E,o,show,limit=limit)
    return dict(idx=i,edge=e,c=c,I=key[0],p=key[1],J=key[2],order=o,rays=len(rays),
                combined_t_w=bool(i!=200 and e==3),initial=terms,packed=len(E),
                b={j:v for j,v in ans.items()if int(j)<=0 and v})

def checkpoint():
    return json.loads(EFILE.read_text(encoding='utf8'))if EFILE.exists()else dict(rows={},totals={},complete=False)
def save(K):
    f=EFILE.with_suffix('.new');f.write_text(json.dumps(K,indent=1)+'\n',encoding='utf8')
    f.replace(EFILE)
def summary(K,B):
    K['scope']='K convention, b=-epsilon, N=1, triangle Euler tree branches only. Ring after removing J is excluded.'
    terms={(v['idx'],v['c'],v['edge']):v['b'] for v in K['rows'].values()}
    K['totals']={}
    for i,c in records():
        if all((i,c,e)in terms for e in (0,3)):
            K['totals'][f'{i}_{c}']=dict(idx=i,c=c,b=total([terms[i,c,0],terms[i,c,3]]))
    K['complete']=len(K['totals'])==len(records())
    if K['complete']:
        K['b']={str(i):{str(c):K['totals'][f'{i}_{c}']['b']for j,c in records()if i==j}for i in (164,172,200)}
    save(K)
def run(only=(),show=True,limit=5):
    K=checkpoint();B=bank();st=time.monotonic()
    for i,e in sorted(B,key=lambda a:((200,164,172).index(a[0]),a[1])):
        Z=B[i,e]
        dep=rank({c:v for c,(k,v)in Z.items()})
        for c,(k,t)in sorted(Z.items(),key=lambda x:(x[0]in dep,len(x[1][1]))):
            uid=f'{i}_{e}_{c}'
            if uid in K['rows']:continue
            if only and not any(uid.startswith(a)for a in only):continue
            if c not in dep:row=evaluate(i,e,c,k,t,show,limit)
            else:
                if any(f'{i}_{e}_{j}'not in K['rows']for j in dep[c]):continue
                q=total({a:str(s.sympify(v)*s.Rational(str(w)))for a,v in K['rows'][f'{i}_{e}_{j}']['b'].items()}for j,w in dep[c].items())
                row=dict(idx=i,c=c,edge=e,ratio={str(j):str(w)for j,w in dep[c].items()},b=q)
            K['rows'][uid]=row
            summary(K,B)
            print('done',uid,round(time.monotonic()-st,2),flush=True)
            gc.collect()
    summary(K,B)
if __name__=='__main__':
    guard(900)
    requested=tuple(sys.argv[1:])
    regular=tuple(t for t in ('200','164_0')if not requested or any(t.startswith(s)or s.startswith(t)for s in requested))
    if regular:run(regular,limit=6)
    packed=tuple(t for t in ('164_3','172')if not requested or any(t.startswith(s)or s.startswith(t)for s in requested))
    if packed:
        from v20rfeuler_tight import run2
        run2(packed)

