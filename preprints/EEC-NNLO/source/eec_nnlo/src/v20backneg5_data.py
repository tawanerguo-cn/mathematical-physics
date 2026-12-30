"""Input selectors for the non-monomial five-line sectors of chi=-1."""
from v20backneg_eval import data,chain,install,results,colors,usage
from collections import Counter,defaultdict
from functools import cache
from time import monotonic
from flint import fmpq as Q,fmpq_poly as P
import gzip,json,sys
@cache
def identify(u,tag):
    n,S,A=tag
    if n!=5:return
    if u==1 and S!=(1,2,3):return
    if chain(u,tag)is not None:return
    if (u,S)==(1,(1,2,3)):name='D'
    elif S==(2,3,4):name='A'
    elif S==(1,2,3):name='B'
    elif S==(1,2):name='C'
    else:raise ValueError(tag)
    p=(1,3)if name=='A'else(0,2)
    e=next((l,r)for i,j,l,r in A if (i,j)==p)
    assert e in [(0,1),(1,0)]
    return name,e[0]
def file(u):return results/f'v20backneg5_source{u}.jsonl.gz'
def build(u):
    st=monotonic();cnt=Counter()
    with gzip.GzipFile(file(u),'wb',compresslevel=2,mtime=0)as fout:
        for tag,c,v,l,h,p in data(u):
            f=identify(u,tag)
            if f is None:continue
            key,d=f
            cnt[key,d]+=1
            y=[key,d,c,tuple(t+1 for t in v),l,h,list(map(str,p.coeffs()))]
            fout.write((json.dumps(y,separators=(',',':'))+'\n').encode())
    print(u,cnt,round(monotonic()-st,2),flush=True)
def rows(u,names='ABCD'):
    if not file(u).exists():build(u)
    with gzip.open(file(u),'rt',encoding='utf8')as stream:
        for line in stream:
            if line[2]not in names:continue
            tag,d,c,v,l,h,p=json.loads(line)
            yield tag,d,c,tuple(v),l,tuple(h),P(list(map(Q,p)))
def stats():
    for u in (1,2):
        tab=defaultdict(list)
        for tag,d,c,v,l,h,p in rows(u):
            tab[tag].append((*v,l,*h))
        for tag,rs in tab.items():
            print(u,tag,len(rs),len(set(r[:6]for r in rs)),len(set(rs)),[(min(y),max(y))for y in zip(*rs)])
            print('offsets',Counter(sum(r[:5])-2*r[5]for r in rs))
if __name__=='__main__':
    install(850)
    stats()

