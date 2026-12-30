"""Independent comparison at D>8 between the tensor simplex sum and the exact IBP.
Gamma(epsilon)*cos(pi epsilon) is stripped on BOTH sides before specialization.
No external regulator. Scalars by direct integration of F polynomials.
"""
from v4loop import *
from flint import fmpq_poly as Poly
def scalars(S,D):
    ep=F(4-D,2)
    @lru_cache(None)
    def calc(M):
        k=M[0];N=3 if not k and len(M)==4 else len(M)-1
        if N==1:N=2
        t=mass(M[1])(*S)
        if len(M)==2:
            return F(factorial(-int(ep))**2,factorial(1-2*int(ep)))*t**(-int(ep))
        P=fmpq_mpoly_ctx.get(tuple('x%d'%i for i in range(N))).gens()
        x=0
        for l,(i,j) in enumerate(combinations(range(N),2)):
            a=M[1+l] if not k else M[i+1]^M[j+1]
            x+=mass(a)(*S)*P[i]*P[j]
        a=N-2-k
        h=-int(ep)-a
        return (-1)**k*poch(ep,a)*sum(c*F(prod(factorial(int(j)) for j in e),factorial(2*h+N-1)) for e,c in (x**h).terms())
    return calc
def direct(obj,pts,D):
    # Extract loop polynomials only once, then evaluate six external invariants.
    by=defaultdict(list)
    scale=F(*obj.get('multiplier',[1,1]))
    for col,ext,masks,terms in obj['rows']:
        by[tuple(masks)].append((col,ext,terms))
    out=[defaultdict(F) for p in pts]
    for masks,rows in by.items():
        sec=Sector(masks,D,None)
        if not sec.Fp:continue
        for col,ext,terms in rows:
            tab=defaultdict(lambda:defaultdict(F))
            for t in terms:
                q,d,e,E=unpack(t)
                tab[E][e]+=q*D**d
            poly=sum((C.from_dict(dict(g))*sec.moment(E) for E,g in tab.items()),zero)
            for o,p in zip(out,pts):
                o[col]+=scale*poly(*p)/prod(mass(i)(*p) for i in ext)
    return out
def run(code,D=10):
    if code=='s':
        data=load('v4test_box.json')
        data['name']='v4test_box_kernel.json.gz'
        raw=(ROOT/'results'/data['name']).read_bytes()
        assert data['sha256_decompressed']==hashlib.sha256(gzip.decompress(raw)).hexdigest()
        data['sha256']=hashlib.sha256(raw).hexdigest()
        for z in data['points']:z['S']=z['s']
    else:data=load('v4q_ibp_'+code+'.json.gz')
    pts=[tuple(map(F,p['S'])) for p in data['points']]
    assert data['sha256']==hashlib.sha256((ROOT/'results'/data['name']).read_bytes()).hexdigest()
    x=direct(load(data['name']),pts,D)
    ep=F(4-D,2)
    ans=[]
    for u,v,point in zip(x,pts,data['points']):
        calc=scalars(v,D)
        y={c:sum(Poly(a)(ep)/Poly(b)(ep)*calc(tuple(m)) for m,a,b in tab) for c,tab in point['basis'].items()}
        assert u==y,(u,y)
        print(code,point['S'],len(u),'OK',flush=True)
        ans.append(dict(S=point['S'],common={c:str(g) for c,g in u.items()}))
    return ans
if __name__=='__main__':
    out={code:run(code) for code in ['s','q','g']}
    (ROOT/'results/v4comparison.json').write_text(json.dumps(out,indent=1)+'\n')
