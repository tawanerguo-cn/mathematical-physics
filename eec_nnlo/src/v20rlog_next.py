"""The exact log-squared coefficient at higher powers from the middle slope."""
from v20rlog import *
from hashlib import sha256
def highpoles(n):
    power=n+3
    names=[f'rpair_pole{power}',f'r01_next{n}_poles',f'r10_n{n}_poles']
    if not (res/f'v20{names[0]}.json').exists():names[0]+='_partial'
    R,A,B=map(read,names)
    assert R['m']==2 and max(R['poles'])==-2 and B['lanes']==425
    assert A['n']==B['n']==n
    selected=R['powers'][str(power)]
    assert not set(R.get('missing',[])).intersection(selected)
    def rv(d,c,t):
        return sum((sp.sympify(v) for k,r,l,j,v in d['terms'] if k==c and r==n and not l and j==t),zero)
    def q(c,t):
        v=selected[c]['Z']
        return sp.expand(sp.sympify(v[str(t)])+rv(A,c,t)+rv(B,c,t))
    T=source(n)
    data={}
    for c in COLORS:
        if c not in selected:continue
        P=every_branch(n,c)
        for t in range(-6,-2):
            assert sp.expand(q(c,t)-P.get(t,[0]*3)[1])==0,(c,t,q(c,t))
        y=sp.expand(T[c,0,2]-2*T[c,-1,1]+3*T[c,-2,0]/2-q(c,-2)/2)
        if c=='Fff':
            g=next(row for row in read('nineflseries')['rows']if row['n']==n)
            assert sp.expand(y-sp.sympify(g['log2']))==0
        data[c]=dict(log2=str(y),numeric=str(sp.N(y,31)),middle={str(t):str(q(c,t))for t in range(-4,-1)})
    if set(data)==set(COLORS):
        y=sp.expand(sum(sp.sympify(data[c]['log2'])*a for c,a in zip(COLORS,weights)))
        data['nf5']=dict(log2=str(y),numeric=str(sp.N(y,35)))
    sha={key:sha256((res/f'v20{key}.json').read_bytes()).hexdigest()for key in names}
    return dict(n=n,complete='nf5'in data,sha256=sha,coefficients=data)
def save(n):
    d=highpoles(n)
    print({c:t['log2']for c,t in d['coefficients'].items()})
    assert d['complete']
    (res/f'v20rlog_n{n}.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    save(int(sys.argv[1])if len(sys.argv)>1 else 1)
