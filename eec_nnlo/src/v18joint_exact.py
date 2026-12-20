"""Verify commuting iterated tree limits in the free invariant ring."""
from v9factor import read,T,json,root
def test():
    u,v,d,x,c,r,y,H,J,K,e=T.gens()
    O=T.constant(0)
    A=(O,O,r*d,x,1-x,r*y,r*(1-y),O,O,O,e)
    X=x*(1-x);Y=y*(1-y);R=x+y-2*x*y;W=(x-y)**2
    L=(2-R)*(R*d-d*d)/2+((1-e)*W-2*d)*X*Y
    k=(d-W)*X*Y
    den=3*d*d*X*Y
    expected={'FFF':2*d*d,'FFA':L,'FAA':L+2*d*d,'FFf':2*k,'FAf':2*k}
    def lead(a):
        p=read(a).compose(*A)
        l=min(m[5]for m,t in p.terms())
        return l,T.from_dict({m[:5]+(0,)+m[6:]:t for m,t in p.terms()if m[5]==l})
    rows={}
    for C,parts in json.load(open(root/'results/v9factor.json')).items():
        for leg,(P,D)in parts.items():
            i,N=lead(P);j,Q=lead(D)
            target=expected[C]if (leg=='G')==(C in ('FAA','FAf')) else O
            print(C,leg,i-j,len(N),len(Q),len((N if i+2==j else O)*den-Q*target))
            assert i+2>=j
            if i+2>j:assert not target
            else:assert N*den==Q*target
            rows[C+leg]=dict(order=int(i-j),num_len=len(N),den_len=len(Q),zero_error=True)
    return rows
if __name__=='__main__':
    (root/'results/v18joint_exact.json').write_text(json.dumps(test(),indent=1)+'\n')
