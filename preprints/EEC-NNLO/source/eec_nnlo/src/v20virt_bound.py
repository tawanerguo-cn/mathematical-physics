"""Sufficient absolute convergence exponents for each form in v20virt_blocks.

A tuple (d,h,g2) denotes d_min^(-d) h_min^(-h) g_min^(-g2/2)
times 1 + log(d_min)^2. Here h_ij=E_i E_j-s_ij and g is a triangle Gram.
"""
from v20virt_blocks import root,letters
import gzip,json
def form(t):
    f,*q=t
    if f in ('one','z2','log','ld0'):return 0,0,0
    if f=='le1':return 0,1,0
    if f.startswith('lcd'):return int(f[-1]),1,0
    if f.startswith('lc'):
        n=int(f[-1])
        if len(q[0])==1:return n,0,0
        return 0,0,(1,3,5,5)[n]
    assert f.startswith('ld')
    i,j,k=q
    if len(j)==2:return {'ld1':1,'ld21':2}[f],0,0
    if len(k)==1:return {'ld1':1,'ld21':3,'ld311':5,'ld314':5}[f],0,0
    return {'ld1':(0,1,1),'ld21':(1,2,3),'ld22':(2,2,3),'ld24':(2,2,3),
        'ld311':(2,3,5),'ld314':(3,3,5),'ld322':(4,3,5),'ld344':(4,3,5)}[f]
def solve():
    t=json.loads(gzip.decompress((root/'results/v20virt_blocks.json.gz').read_bytes()))
    assert list(letters)==t['letters']
    ma=[0,0,0];rows=[]
    for name,terms in t['tab']:
        d,h,g2=form(name)
        assert all(e[-1]==0 for e,w in terms)
        R=max(sum(max(0,-a)for a in e[:-1])for e,w in terms)
        rows.append(dict(form=name,terms=len(terms),Laurent_order=R,form_orders=[d,h,g2],total_orders=[d+R,h,g2]))
        ma=[max(a,b)for a,b in zip(ma,[d+R,h,g2])]
    return dict(orders=['d','h','2g'],max_orders=ma,rows=rows,
                m_strict=max(ma[0]+1,ma[1]+1,ma[2]//2+1))
if __name__=='__main__':
    out=solve()
    print(out['max_orders'],out['m_strict'])
    for r in out['rows']:print(*r['form'],r['total_orders'])
    (root/'results/v20virt_bound.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
