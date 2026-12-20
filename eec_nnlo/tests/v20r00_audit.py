"""Verify the groups and re-add every rational period coefficient independently."""
from collections import Counter,defaultdict
from fractions import Fraction
from hashlib import sha256
import json
import sympy as s
from v20r00_chart import groups
from v20r00_sum import merge
from v20kernel import results,colors
from v20rmv import lanes

def basis(terms,limit):
    values=defaultdict(Fraction)
    for col,n,l,j,w in terms:
        if n>limit:continue
        assert col in colors and l==0 and j<=0
        x=s.sympify(w)
        assert not x.free_symbols and not x.atoms(s.Float)
        for t in s.Add.make_args(s.expand(x)):
            u,v=t.as_coeff_Mul()
            values[col,n,l,j,v]+=Fraction(int(u.p),int(u.q))
    return {k:v for k,v in values.items()if v}

def collect(limit):
    total=merge(limit,True)
    idx=Counter(g for g,i,k,l,*_ in lanes()if not k and not l)
    assert len(idx)==sum(idx.values())==965
    seen=Counter()
    files=[];rows=[];overlap=[]
    for i,((N,E),families)in enumerate(groups().items()):
        options=[results/f'{stem}_{i:02d}_{n}.json'for n in (0,-1)if n>=limit
                 for stem in ('v20rmv_00','v20r00')]
        candidates=[p for p in options if p.is_file()]
        assert candidates,i
        ref=None
        for p in candidates:
            raw=p.read_bytes()
            t=json.loads(raw)
            assert tuple(t['N'])==N and tuple(t['E'])==E
            assert t['ids']==[g for g,*rest in families]
            assert t['limit']>=limit and all(q[1]<=t['limit']for q in t['terms'])
            values=basis(t['terms'],limit)
            if ref is None:
                seen.update(t['ids'])
                ref=values
                rows.extend(t['terms'])
            else:
                assert values==ref,i
                overlap.append(i)
            files.append([i,p.name,sha256(raw).hexdigest()])
    assert seen==idx
    assert basis(total['terms'],limit)==basis(rows,limit)
    assert not [t for t in total['terms']if t[1]<-1 or t[3]<-4]
    return dict(through_n=limit,groups=len(groups()),rays=len(idx),
                coefficients=len(total['terms']),overlap_groups=overlap,
                stronger_z_or_b_poles=[],source_files=files),total

def audit(through):
    neg,A=collect(-1)
    out=dict(method='Independent addition using fractions.Fraction for each period monomial',
             columns=['group','file','sha256'],negative=neg)
    if through==0:
        full,B=collect(0)
        assert basis(A['terms'],-1)==basis(B['terms'],-1)
        out['full']=full
        out['negative_projection_difference']=[]
        for n in (-1,0):
            for c in colors:
                coeff={j:s.sympify(w)for color,m,l,j,w in B['terms']if (m,color)==(n,c)}
                print(n,c,'leading',min(coeff.items())if coeff else None,
                      'finite',s.N(coeff.get(0,0),12))
        six=results/'v20r00_nonFAA.json'
        if six.is_file():
            T=json.loads(six.read_text(encoding='utf8'))
            assert set(T['colors'])==set(colors)-{'FAA'}
            assert basis([t for t in B['terms']if t[0]!='FAA'],0)==basis(T['terms'],0)
            out['six_color_projection_difference']=[]
    print('audit',through,neg['rays'],neg['coefficients'],out.get('full',{}).get('coefficients'))
    dest=results/('v20r00_audit.json'if through==0 else 'v20r00_audit_-1.json')
    dest.write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')

if __name__=='__main__':
    import sys
    audit(int(sys.argv[1])if len(sys.argv)>1 else 0)
