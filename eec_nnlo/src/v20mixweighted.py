"""Single qgg FFA triple-collinear moment, extra insertion e_i + e_j = 1-x."""
from v20mixtri import *
def weighted():
    for row,n,q in terms():
        # In the projective gauge x=1, the physical sum is (y+z)/(1+y+z).
        has_S=any(p==S for p,_ in row)
        entries=[(p,k+int(p==y+z)-int(p==S)) for p,k in row]
        if not has_S: entries.append((S,-1))
        yield tuple((p,k) for p,k in entries if k),n,q
def solve(d):
    G=chain(d)
    tab=pack(weighted(),0)
    for op in G:tab=Euler(op).run(tab)
    return answer(G,tab)
def compute():
    table={}
    for d in range(3,9):
        with contextlib.redirect_stdout(None):v=solve(d)
        print('delta',d,v,flush=True)
        table[d]=v
    polys,vals=reconstruct(table)
    data=dict(powers=list(range(-4,1)),values=list(map(str,vals)),decimals=[str(x.evalf(40)) for x in vals],
              polynomial_in_delta=list(map(str,polys)),samples={k:list(map(str,r))for k,r in table.items()},
              weight='1-x = sum of the two gluon fractions, one q leg FFA, 1/2! and 1/(2nu) included')
    (root/'results/v20mixweighted.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    print(vals,flush=True)
    return vals
if __name__=='__main__':compute()
