"""Cross-check the analytic Beta projection by transporting all seven rays directly."""
from v20rfseven_guard import install
if __name__=='__main__':install(930)
from v20rfourzero import *
def main():
    N,E,ids,plan=params()
    W=Pack(N,E,plan[2],8)
    official=load(outpath)
    cases=[]
    for col,n in ((0,-1),(1,-1),(2,-1),(4,0),(6,0)):
        f=tag(col,n,'front').with_suffix('.json')
        if not f.exists():
            A=restore(root/f'pack_{col}_{n}.gz')
            ans,prof=push62(W.D,A,plan[-1],tag(col,n,'front'),'front')
            save(f,[ans,prof]);cacheclear();gc.collect()
        got,prof=load(f)
        want={str(j):z for c,m,h,j,z in official['terms']if c==colors[col]and m==n}
        diff=[s.expand(s.sympify(got.get(str(j),0))-s.sympify(want.get(str(j),0)))for j in range(-8,1)]
        assert not any(diff),(col,n,diff)
        cases.append(dict(color=colors[col],n=n,profile=prof,powers=list(range(-8,1)),exact=True))
        status('matched',col,n,got)
    save(results/'v20rfourzero_seven.json',dict(group=62,rows=cases,
        result_sha256=sha256(outpath.read_bytes()).hexdigest()))
if __name__=='__main__':main()
