"""All-b coefficient of the isolated RV m=4 branch at n=-1,0.
The integration, the gamma prefactor and the Mellin-coordinate conversion
are kept separate to allow comparison with homogeneous face residues.
"""
from v20backm4_hard import *
from v20rvjet_rat import gamma,reg
from sympy import expand
if __name__=='__main__':guard(900)

def assemble():
    rays=list(matched())
    rows={}
    for i in sorted(set(v[0]for v in rays if v[3]>=0)):
        for row,z in json.loads(filename(f'A_{i}.json').read_text(encoding='utf8')):
            assert row[3]>=0
            rows[tuple(row[:2])]=(row,{(c,n):decode(t)for c,n,t in z})
    for row,z in json.loads(filename('B.json').read_text(encoding='utf8')):
        assert row[3]<0 and all(g==0 for c,g,t in z)
        rows[tuple(row[:2])]=(row,{(c,0):decode(t)for c,g,t in z})
    assert len(rows)==len(rays)==242
    for q in rays:assert rows[q[:2]][0]==json.loads(json.dumps(q))
    return rows

def normalize(rows):
    H=defaultdict(R);B=defaultdict(R);prof=Counter()
    by_family=defaultdict(R);first=Counter()
    for (i,t),(row,z)in rows.items():
        soft=row[3]>=0
        prof['soft'if soft else'hard',row[-1],min([n for c,n in z]or[1])]+=1
        for (c,n),v in z.items():
            assert v and n in (-1,0)and v.val()>=-5
            v/=2*(1+b)
            if soft:H[c,n]+=v
            else:B[c,n]+=v
            by_family[i,c,n]+=v
            if v.val()==-5:first[i,c,n]+=Q(str(v.series(-5)[-5]))
    assert not any(B.values())
    Y={(c,n):H[c,n]+((2+4*b)*H[c,-1]if not n else R())for c in range(len(colors))for n in (-1,0)}
    return H,Y,prof,{k:v for k,v in first.items()if v},by_family

def factors():
    # common soft prefactor without 1/(2h), including cos(pi*b)
    a=(-1,-1,3,3,-3,1,-1)
    d=(4,2,-2)
    assert sum(a)-sum(d)==-3
    return reg(gamma(tuple((1,x)for x in a),tuple((1,x)for x in d))[1])

def laurent(A,hi=0):
    out=[];g=factors()
    for (c,n),v in sorted(A.items()):
        if not v:continue
        assert v.val()>=-5
        a=v.series(hi)
        for j in range(-5,hi+1):
            q=expand(sum(g[j-i]*x for i,x in a.items()if i<=j))
            if q:out.append([colors[c],n,4,j,str(q)])
    return out

def coefficients(T):
    return [[colors[c],n,encode(x)]for(c,n),x in sorted(T.items())if x]
def main():
    rows=assemble()
    H,Y,prof,z,fam=normalize(rows)
    print(prof)
    print('rational H',coefficients(H))
    for t in laurent(Y):print(*t)
    obj=dict(cut='RV',m=4,scope='bare, z^3 E = H, xi = (1-z)/z, y = 1-z. n = -1,0. No UV.',
             common='exp(-3*EulerGamma*b)*cos(pi*b)*gamma(1-b)**2*gamma(1+3*b)**2*gamma(1-3*b)/gamma(1+4*b)',
             rational='[color,n,[numerator,denominator]] multiplying common, polynomials in b in ascending order',
             H=coefficients(H),E=coefficients(Y),profile=sorted([*k,v]for k,v in prof.items()),
             terms=laurent(Y),xi_terms=laurent(H),
             by_family_xi_bm5=sorted([i,c,n,str(v)]for (i,c,n),v in z.items()))
    filename('sum.json').write_text(json.dumps(obj,ensure_ascii=False,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':main()
