"""Final three-pole table without counting any energy-IBP descendants twice."""
from v20jetF13_energy import *

def load(name):return json.loads((results/f'{name}.json').read_text(encoding='utf8'))
def divisor(T):
    e=[sy.Rational(str(z))for z in denominator.coeffs()]
    H={}
    for k in range(-5,2):
        H[k]=sy.expand((T[k]-sum(e[j]*H[k-j]for j in range(1,4)if k-j in H))/e[0])
    assert all(sy.expand(T[k]-sum(e[j]*H[k-j]for j in range(4)if k-j in H))==0 for k in T)
    return {str(k):str(v)for k,v in H.items()if v}

def sixth():
    U=load('v20jetF13_energy')
    V=load('v20jtri_energy')['colors']
    L=[]
    for c in range(3):
        terms=U[str(c)]['triple'],U[str(c)]['forest'],V[str(c)]['b']
        assert all(int(k)>=-5 or sy.sympify(v)==0 for A in terms for k,v in A.items())
        B={k:sum(sy.sympify(A.get(str(k),'0'))for A in terms)for k in range(-5,2)}
        G=divisor(B)
        R=cases(c)[original]
        L.append(dict(I=original[0],edges=original[1],J=original[2],color=c,count=len(R),id=R[0][-1],b=G))
        print(c,len(R),G)
    return L

def build():
    data=load('v20jetF13_triangle')+load('v20jetF13_fifth')+sixth()
    T={(c,I,p,J):len(v)for c in (0,1,2,3,4)for (I,p,J),v in cases(c).items()
       if I in ((13,15),(13,15,15))and p in ((0,1,2),(0,1,3))and v}
    assert len(data)==len(T)
    assert T=={(r['color'],tuple(r['I']),tuple(r['edges']),tuple(r['J'])):r['count']for r in data}
    counts={c:sum(t['count']for t in data if t['color']==c)for c in [0,1,2,4]}
    assert sum(counts.values())==1131
    out=dict(label='K3q;4. All p=012 and p=013 in I=(13,15),(13,15,15) only. b=-epsilon. Zero powers omitted.',
             powers=list(range(-5,2)),counts=counts,rows=data)
    out['total']={str(c):sumrows([r for r in data if r['color']==c])for c in counts}
    (results/'v20jetF13_sum.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    return out
if __name__=='__main__':print(build()['counts'])
