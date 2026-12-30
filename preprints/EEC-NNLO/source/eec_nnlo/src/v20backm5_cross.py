"""Compare individual raw m=5 RV residues against the second Mellin fan."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backm5 import *
from hashlib import sha256

out=results/'v20backm5_family.json'
def raw():
    ti=time.perf_counter()
    T=defaultdict(int)
    for ix in range(len(groups())):
        d=solve(ix,stop=-5,by_family=True)
        for (i,c),n,j,v in d['terms']:
            assert n==0
            T[i,c,j]+=sp.sympify(v)
        print(ix,len(T),round(time.perf_counter()-ti,1),flush=True)
    rows=[[*k,str(v)]for k,v in sorted(T.items())if v]
    write(out,rows)

def compare(f,upto):
    p=results/f
    S=read(p)
    actual={(i,c):Q(v)for i,c,j,v in read(out)if i<upto and j==-5}
    other={}
    for i,U in S['by_family']:
        if i>=upto:continue
        for c,m,d,v in U:
            if m==5:
                assert d==1
                other[i,c]=-Q(v)/4
    delta=[[*k,str(actual.get(k,0)),str(other.get(k,0))]for k in sorted(actual.keys()|other.keys())
           if actual.get(k,0)!=other.get(k,0)]
    print(len(actual),len(other),len(delta),delta[:10])
    assert not delta
    check=dict(families=upto,nonzero=len(actual),file=f,sha256=sha256(p.read_bytes()).hexdigest())
    write(results/f'v20backm5_cross_{upto}.json',check)
if __name__=='__main__':
    if sys.argv[1]=='run':raw()
    else:compare(sys.argv[1],int(sys.argv[2]))
