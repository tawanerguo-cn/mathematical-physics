"""Assemble the hard m=2 branch. Complete spectra include the rapidity
overlap terms; iterated finite parts alone are never reported as physics."""
from v20backr2_source import *
from v20backr2_taylor import groups
from v20kernel import colors
import sympy as sp

def result(name):return results/f'v20backr2_{name}.json'
def convert(rows):
    # Remove z^(5h), where h=1+b.
    D=defaultdict(lambda:sp.S.Zero)
    for c,n,j,p,v in rows:
        v=sp.sympify(v)
        D[c,n,j,p]+=v
        if n==-1:
            D[c,0,j,p]+=5*v
            if p<0:D[c,0,j,p+1]+=5*v
    return {k:e for k,v in D.items()if(e:=sp.expand(v))}
def edges():
    return [r for name in ('corners','edges','central')for r in json.loads(result(name).read_text(encoding='utf8'))]
def bulk():
    for g,(kind,N)in enumerate(groups()):
        tab=json.loads(result(f'bulk_{g:03d}').read_text(encoding='utf8'))
        assert tab['kind']==kind and tuple(tab['N'])==N
        for c,n,tag,order,T in tab['entries']:
            if kind=='T':assert order
            for j,v in T:yield [colors[c],n,0,j,v]
def check(D,up=1):
    bad=[]
    for j,name in ((1,'rvone'),(2,'rvtop2')):
        if j<up:continue
        ref=json.loads((results/f'v20backrad_high_{name}.json').read_text(encoding='utf8'))
        for c in colors:
            for n,k in ((-1,'lp'),(0,'nlp')):
                for p in range(-5,1):
                    v=D.get((c,n,j,p),0)
                    target=sp.sympify(ref[c][k][p+5-j])if p>=j-5 else sp.S.Zero
                    d=sp.expand(v-target)
                    if d:bad.append([c,n,j,p,str(d)])
    return bad
def rows(D):
    return [[*k,str(v)]for k,v in sorted(D.items())if v]
def compare():
    D=convert(edges())
    bad=check(D)
    print('reference mismatch',len(bad),bad[:12])
    if bad:raise ValueError
    result('overlap').write_text(json.dumps(dict(scope='Only lower-dimensional contributions to the m=2 hard branch',terms=rows(D)),indent=1)+'\n',encoding='utf8')
def main():
    D=convert(edges()+list(bulk()))
    assert not check(D)
    data=dict(cut='RV',m=2,scope='Bare RV, y=1-z. Coefficients before expanding y^(2b). No UV.',terms=rows(D))
    result('sum').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    print([k for k in data['terms']if k[1]==0 and k[2]==0])
if __name__=='__main__':
    if 'check'in sys.argv:compare()
    else:main()
