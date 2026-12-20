"""Contract 11 box terms with archived v20rvjet 384-dimensional periods."""
from v20r11box import *
from v20rvjet_afinal import split
from functools import lru_cache
@lru_cache(None)
def parse(t):return s.sympify(t)
@lru_cache(None)
def basis_v(j,f):
    path=results/f'v20rvjet_box_K{j}_{f}.json'
    hi=results/f'v20rvjet_box_K{j}_{f}_6.json'
    rows=read(path)+[read(hi)]
    assert len(rows)==7 and all(len(row)==384 for row in rows)
    return [split(s.Matrix([parse(t)for t in row]))for row in rows]
def contract_v(c,j,flip,lp=False):
    V=defaultdict(lambda:Mat(7,384))
    for k,g,t in read(storepath(c,flip,j,lp)):
        if j==2 or (j==1 and flip):assert k%32//4!=3-j
        g=tuple(g)
        for n,v in enumerate(t[:7]):V[g][n,k]+=Q(v)
    out=defaultdict(lambda:s.S.Zero)
    for g,R0 in V.items():
        for h,level in enumerate(basis_v(j,flip)):
            for z,P in level.items():
                w=R0*P
                for n in range(7-h):
                    a=w[n,0]
                    if a:
                        A=s.Rational(str(a))*z
                        for l in range(7-n-h):
                            out[n+h+l-6]+=A*reg(g)[l]
    return {k:v for k,x in out.items()if(v:=s.expand(x))}
def join(lp=False):
    colors=defaultdict(lambda:s.S.Zero);rows=[]
    for flip in range(2):
        for j in range(3):
            for c in ALL:
                if not raw(c,flip,j,lp).exists():continue
                v=contract_v(c,j,flip,lp)
                rows.append([c,flip,j,{str(k):str(q)for k,q in v.items()}])
                for k,q in v.items():colors[c,k]+=q
    assert len(rows)==(21 if lp else 27),len(rows)
    T={(c,k):v for (c,k),q in colors.items()if(v:=s.expand(q))}
    name='v20r11box_lp.json' if lp else 'v20r11box_sum.json'
    if lp:
        ref=read(results/'v20rvjet_box.json')['A3_RV_b']
        ref['FAf']={str(k):sum(s.sympify(read(results/f'v20rvjet_FAf_{label}.json')[str(k)])for label in ('one','iso'))for k in range(-6,1)}
        for c,D in ref.items():
            for k in range(-6,1):
                d=s.expand(s.sympify(D[str(k)])-T.get((c,k),0))
                assert d==0,(c,k,d)
    terms=[[c,-int(lp),0,k,str(v)]for (c,k),v in sorted(T.items())]
    write(results/name,dict(chain=BOX,scope='Bare RV box N=0137 with all detectors, z^(n+3b).',terms=terms,
        components=rows,component_keys=['color','reference_q','rotated_detector','b_Laurent']))
    print(terms,flush=True)
if __name__=='__main__':join('--lp'in sys.argv)

