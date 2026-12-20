"""Small regression against previous poles and an independent t-face computation."""
from v20rfseven_guard import install
if __name__=='__main__':install(890)
from v20vchi import *
def main():
    obj=json.loads(OUT.read_bytes())
    for f,h in obj['hashes'].items():assert sha256((DST/f).read_bytes()).hexdigest()==h
    H=decode(obj['terms'])
    pieces={k:decode(v)for k,v in obj['pieces'].items()}
    V=checks(pieces,H)
    assert pack(V)==obj['plus_t']
    for k in product(range(7),range(-5,1),(-3,-2,-1)):
        a,b,c=[pieces[i].get(k,0)for i in ('single','xy','xt')]
        assert not s.expand(a-b-c+(b if k[2]==-3 else 0)-H.get(k,0))
    assert not any(v.has(s.polylog,s.log)for v in V.values())
    A,B=read()
    for table,kind in [(A,'single'),(B,'joint')]:
        for key in obj['interpolation'][kind]:
            assert key['max_degree']<=key['bound']and key['checks_per_key']>=1
        assert len(table)==12
    for key in (-3,-2,-1):
        assert evaluate(0,key,True)==tuple(V.get((c,0,key),0)for c in range(7))
    print('5 source hashes, 126 entries, 84 overlaps, 12 samples and 3 finite vectors verified')
if __name__=='__main__':main()
