"""Three primary colors, 13+15 and 13+15^2, both D03,D13 or both D02,D12."""
from v20jtri_exact import *
from flint import ctx
ctx.cap=12
def main_raw(cols=(0,1,2),pair=(1,3),ids=(111,114,124,126)):
    for c in cols:
        for (I,p,J),rows in cases(c).items():
            if I not in ((13,15),(13,15,15))or p!=pair or rows[0][-1]not in ids:continue
            for j,(x,y,e,r),(p0,p1,p2,p3,z),v,idx in rows:
                if p==(0,2):p0,p1,p2,p3=p1,p0,p3,p2;e,r=r,e
                assert (p1,p3)==(-1,-1)
                yield (c,idx),len(I),J,j,(x,y,e,r),(p0,p2,z),v
def angular(source):
    tab=defaultdict(zero)
    for idx,n,J,j,(x,y,e,r),(p0,p2,z),u in source:
        outer=beam.outside((-1,p0,-1,p2,z))
        for l,tensor in enumerate(outer):
            assert l<n
            a=[b,-one][l] if n==2 else [b*(1-b),b,-one][l]
            c=b**j*u*beam.rising(h,l)*a/h
            tag=(idx,3+y-n,2+n+len(J)-e,e-l,-J.count(13),-J.count(5))
            for (w,v,m,d,f,k),z0 in tensor.items():
                tab[tag,x+2+w,y+2+v,r+1+m,0,0,0,d-1,f-1,n-1-k]+=c*z0
    return clean(tab)
def save(rows,name):
    (results/('v20jtri_'+name+'.json')).write_text(json.dumps(rows,separators=(',',':'),default=str)+'\n',encoding='utf8')
def project(tab,name='main'):
    V,P,R,A=setup()
    vt=vtable(tab)
    print(name,'w',len(tab),len(vt),flush=True)
    x=reduce_v(vt,V)
    print('v',len(x),flush=True)
    mid=reduce_both(x,(R,A),first_only=True)
    print('mid',len(mid),flush=True)
    end=reduce_both(x,(R,A))
    print('final',len(end),flush=True)
    assert all(v.prec>=8 and v[0]==0 for v in end.values())
    rows=[[i,j,l,[str(v[k])for k in range(1,8)]]for (i,j,l),v in sorted(end.items())]
    delta=contact(mid,A,cap=8)
    rows.extend([i,3,j,v[1:]]for i,j,v in delta)
    print('delta',len(delta),flush=True)
    save(rows,name+'_rows')
    return rows
def exact(rows,name='main',counts=None):
    V,P,R,A=setup()
    Z=transport(A,boundary(V,P,R,A))
    terms=contract(Z,[(tuple(i),j,l,v)for i,j,l,v in rows])
    cols=sorted({i for i,j in terms})
    sums={i:[s.expand(sum(v)) for v in zip(*(v for (j,k),v in terms.items()if j==i))] for i in cols}
    out=dict(scope='K3q;4. n=2,3. I=13 with 15^(n-1). Only listed color/group pairs and specific D poles.',counts=counts,
       powers=list(range(-5,2)),b=sums,epsilon={i:[v*(-1)**(j+1)for j,v in enumerate(t)]for i,t in sums.items()},
       by_group_b=[[i,j,v]for (i,j),v in sorted(terms.items())])
    print('sums',sums,flush=True)
    save(out,name)
    return out
def run():
    raw=list(main_raw());counts=Counter(idx for idx,*_ in raw)
    print(len(raw),counts,flush=True)
    tab=angular(raw)
    rows=project(tab)
    exact(rows,counts=[[i,j,v]for (i,j),v in sorted(counts.items())])
if __name__=='__main__':run()
