"""Recheck the two native angular completions, the external support and all flags."""
from v20rfguard import guard
if __name__=='__main__':guard(840)
from collections import Counter
from hashlib import sha256
import json
import sympy as z
from v20rfour import base_rows,results
from v20wglobal_check import replay
# Build both determinants independently of the route generator.
from v20wglobal_leaf import g,getset
def sets():
    x,y,r,s,a,d,c=g[:7]
    sets0={}
    for first in ['A','K','Z']:
        for second in ['P','L','M']:
            f=[sum(g[:4]),x+y+r,x+r+s]
            V=[0,1,2,3]
            if first!='Z':
                h=d if first=='K'else 0
                b1=x*r*(1+a);b2=y*r*(1+h)
                f.extend([b1+b2,x*y*(b1+b2)+b1*b2])
                V.append(4)
                if first=='K':V.append(5)
            b1=x*s*(1+c if second=='L'else 1)
            b2=r*s*(1+c if second=='M'else 1)
            if second!='P':V.append(6)
            f.extend([b1+b2,x*r*(b1+b2)+b1*b2])
            sets0[first+second]=getset(f),tuple(V),(0,1,2,3)
    sets0['joint']=getset([1+x,1+y,1+x+y]),(0,1),()
    return sets0

def flags():
    path=results/'v20wglobal_native.json'
    table=json.loads(path.read_text(encoding='utf8'))
    T=sets()
    assert set(table)==set(T)
    traces={}
    counts=Counter()
    for tag,(k,v,gauge)in T.items():
        q=table[tag]
        seq=replay(k,v,gauge,q)
        if tag=='joint':
            gamma=3
        else:
            gamma={'A':0,'K':-1,'Z':1}[tag[0]]+int(tag[1]=='P')
        assert len(seq)+gamma==5
        counts.update(c for n,m,r in seq for e,c in r)
        traces[tag]=dict(path=q['path'],axes=len(seq),pole_cap=gamma,trace=seq)
    return dict(charts=traces,levels=counts,sha256=sha256(path.read_bytes()).hexdigest())
def inventory():
    n=Counter();jset=Counter();u=Counter()
    for j,I,J,rows in base_rows():
        if I!=(7,13):continue
        assert set(J)<={7,13}
        for c,b,x,d,p,q in rows:
            a,l,C,m,k=d
            assert C>=-1 and m>=0 and min(l,k)>=-1 and max(l,k)>=0
            if k==-1:
                i=x[2]-a-C+1
                assert i>=0
                u[i]+=1
            n[tuple(min(i,0)for i in d)]+=1
            jset[J]+=1
    assert sum(n.values())==61373
    return dict(support=[[k,v]for k,v in sorted(n.items())],
                J=[[k,v]for k,v in sorted(jset.items())],joint_min=u)
def tablecheck():
    def wt(q):
        if q.is_Rational:return 0
        if q==z.pi:return 1
        if q.func==z.zeta and len(q.args)==1:return int(q.args[0])
        if q.is_Add:return max(map(wt,q.args))
        if q.is_Mul:return sum(map(wt,q.args))
        if q.is_Pow and q.exp.is_Integer and q.exp>=0:return int(q.exp)*wt(q.base)
        raise ValueError(q)
    answer={}
    for name in ['v20endFAstar','v20edgeU','v20edgeZ']:
        reg=json.loads((results/(name+'.json')).read_text(encoding='utf8'))
        data=reg.get('b')
        if not data:data=dict(zip(reg['powers'],reg['exact']))
        w={int(k):wt(z.sympify(q))for k,q in data.items()if int(k)<=0}
        assert all(v<=j+5 for j,v in w.items())
        answer[name]=w
    return answer
def run():
    report=flags()
    report.update(inventory=inventory(),fixed=tablecheck())
    (results/'v20wglobal_native_check.json').write_text(json.dumps(report,separators=(',',':'))+'\n',encoding='utf8')
    print(report['levels'],report['fixed'])
if __name__=='__main__':run()
