"""Exact join of the eight extra native groups in K units, disjoint from forest."""
from v20rfbeam_extra_base import (results,split,orientation,pattern,dependence,names,
                         read,manifest,Counter,defaultdict,json)
from v20rfbeam_extra_star import archive,sig
from v20rfour import ctx4,one4,zero4,X4,Q
from v20input import colors
import sympy as s
from hashlib import sha256

powers=list(range(-7,1))

def cleared(original,parts):
    """Clear all recoil denominators after orienting 01 towards 23."""
    masks={(2,3):{10:1,11:2,14:2},(1,2):{9:1,11:2,13:2}}
    def swap(m):return (m&12)|((m&1)<<1)|((m&2)>>1)
    def reflect(p,x,d,J):
        if p!=(0,1):return p,x,d,J
        return ((2,3),(x[1],x[0],*x[2:]),(d[2],d[3],d[0],d[1],d[4]),tuple(map(swap,J)))
    def items():
        if original:
            for key in names:
                p=tuple(manifest(1)['groups'][key]['p'])
                for i,I,J,c,L in read(key,1):
                    for j,x,d,a,u,rho in L:
                        yield c,j,Q(a,u),reflect(p,x,d,J)
        else:
            for key,T in parts.items():
                p,m=pattern(key)
                for c,V in T.items():
                    for (j,J,x,d),w in V.items():yield c,j,Q(w.numerator,w.denominator),reflect(p,x,d,J)
    groups=defaultdict(lambda:defaultdict(Q))
    for c,j,t,(p,x,d,J)in items():
        powers=tuple(u+10 for u in (*x,*d))+(j,0)
        assert min(powers)>=0
        groups[p,c,tuple(J)][powers]+=t
    out=defaultdict(lambda:zero4)
    for (p,c,J),W in groups.items():
        assert set(J)<=set(masks[p])
        V=ctx4.from_dict(dict(W))
        for m,v in masks[p].items():
            assert J.count(m)<=v
            V*=sum((x for i,x in enumerate(X4)if (m>>i)&1),zero4)**(v-J.count(m))
        out[p,c]+=V
    return out

def audit(parts):
    a=cleared(True,parts)
    b=cleared(False,parts)
    assert a.keys()==b.keys()
    for k,x in a.items():assert x==b[k],k
    return {''.join(map(str,p))+'_'+str(c):len(t)for (p,c),t in a.items()}

def assemble():
    counts,parts=split()
    g=orientation(parts)
    certificate=audit(g)
    rec=archive()
    extra9=json.loads((results/'v20rfbeam_extra9.json').read_text(encoding='utf8'))['b']
    nine_rows=json.loads((results/'v20rfbeam_extra9_rows.json').read_text(encoding='utf8'))
    assert extra9.keys()==nine_rows.keys()
    def V(B):return [s.sympify(B.get(str(j),'0'))for j in powers]
    total=defaultdict(lambda:[s.S.Zero]*8)
    rows={}
    for k,H in g.items():
        deps=dependence(H)
        v={}
        for c,T in H.items():
            if c in deps:continue
            name=k+'_'+str(c)
            if k.endswith('_9'):
                p,m=pattern(k)
                assert all(J==(m,)for j,J,x,d in T)
                base=(-2,(7,15),(m,),p,c)
                L=[[j,x,d,w.numerator,w.denominator,0]for (j,J,x,d),w in sorted(T.items())]
                digest=sha256(json.dumps([base,L],separators=(',',':')).encode()).hexdigest()
                assert digest==nine_rows[name]['input_sha256']
                v[c]=V(extra9[name])
            else:
                u=rec[name]
                assert u['sha256']==sig(T)and not u['audit']['bad']
                v[c]=V(u['b'])
        for c,rel in deps.items():
            v[c]=[s.expand(sum(s.Rational(w.numerator,w.denominator)*v[u][i]for u,w in rel.items()))for i in range(8)]
        assert H.keys()==v.keys()
        for c,w in v.items():
            rows[k+'_'+str(c)]=dict(c=c,terms=len(H[c]),relation=deps.get(c),b=dict(zip(powers,w)))
            for i,z in enumerate(w):total[c][i]+=z
    c=Counter()
    for v in counts.values():c.update(v)
    assert sum(c.values())==15993
    b={i:dict(zip(powers,map(s.expand,L)))for i,L in sorted(total.items())}
    assert c.keys()==b.keys()
    obj=dict(scope='Additional 8 native support groups only. Bare RR z^(3b), b=-epsilon. K units, no other descendants.',
             powers=powers,colors={i:colors[i]for i in c},total_records=sum(c.values()),counts=c,
             original_counts=counts,cleared_numerator_terms=certificate,
             b=b,spectrum_b={i:{j:v/16 for j,v in w.items()}for i,w in b.items()},after_split=rows)
    dst=results/'v20rfbeam_extra.json'
    temp=dst.with_suffix('.part')
    content=json.dumps(obj,indent=1,default=str)+'\n'
    if dst.exists()and dst.read_text(encoding='utf8')==content:return obj
    temp.write_text(content,encoding='utf8')
    temp.replace(dst)
    return obj
if __name__=='__main__':
    import sys
    if '--check'in sys.argv:print(audit(orientation(split()[1])))
    else:print(assemble()['counts'])

