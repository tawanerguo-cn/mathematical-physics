"""Build the final differential system for the same-line soft companion."""
from v20sing_g import *
from v20four_k import parse,unpack,dlog
from v20four_hermite import setup

def total_degree(state):
    l,c,w,v=state
    return (len(l)if isinstance(l,(list,tuple))else l)+2*c+len(w)+len(v)
def build():
    col={}
    for ((ls,zz,w),tw),p,d in load('t'):
        key=(len(ls),zz,tuple(w),tuple(tw))
        add(col,key,unpack(p,d)*(-1)**ls.count(1))
    col=reduce(col)
    nums=[];stack=[];slots={}
    def idx(k):
        if k not in slots:
            slots[k]=len(stack);stack.append(k)
        return slots[k]
    for key,u in col.items():nums.append([idx(key),*write_term(u)])
    V=[at0(l) if l else Rat(0) for l in vletters]
    T={h:parse(h) for L,c,w,v in col for h in v}
    rows=[];names=set()
    for n,c,w,v in stack:
        row=Counter()
        def rec(k,a,r):
            for p,m in dlog(description(a)).items():row[idx(k),p]+=r*m
        if n:rec((n-1,c,w,v),X,n)
        for word,d,s in diffs(w,V):rec((n,c,word,v),d,s)
        for word,d,s in diffs(v,T):rec((n,c,w,word),d,s)
        rows.append([[v,p,c]for (v,p),c in row.items()if c])
        names.update(p for v,p,c in rows[-1])
    for i,row in enumerate(rows):
        for j,p,c in row:assert total_degree(stack[i])==total_degree(stack[j])+1
    d=dict(scope='G_P same-line, both pairs counted, Born, a^3*kappa stripped',
           labeling='state=(power of log X, power of zeta2, angular word, scaling-energy word)',
           states=stack,matrix=rows,weights=[nums],connection_polys=sorted(names),
           vletters=list(map(description,V)))
    powers,e=setup(d)
    d['powers']=dict(powers);d['excess']=e
    d['stats']=dict(states=len(stack),links=sum(map(len,rows)),coefficients=len(nums),
             max_weight=max(map(total_degree,stack)))
    return d
if __name__=='__main__':
    d=build()
    print(d['stats'],d['vletters'],d['powers'],d['excess'])
    save('g',d)


