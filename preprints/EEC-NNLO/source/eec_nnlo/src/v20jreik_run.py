"""Build the six-sector Laurent subtotals and assemble the 117-family table."""
from v20jreik_solve import *
from v20rvjet_scalar import rows

def encode(series):
    return {str(k):str(series.get(k,0))for k in range(-6,2)}

def decode(series):
    return {int(k):s.sympify(v)for k,v in series.items()}

def save_json(name,data):
    (results/name).write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')

def subtotal(j,top):
    return 'v20jreik_%d_%d.json'%(j,top)

def run(j):
    start=time.time()
    raw=rawtables(j,COLORS+('FAf',))
    print('source',j,'seconds',round(time.time()-start,2),flush=True)
    for top,tables in raw.items():
        A=solve(j,top,tables)
        save_json(subtotal(j,top),[[c,M,encode(A.get((c,M),{}))]for c,M in sorted(tables)])

def join():
    data=defaultdict(list)
    for j in range(3):
        for top in (11,15):
            file=results/subtotal(j,top)
            values=json.loads(file.read_text(encoding='utf-8'))
            assert len(values)==len(set((c,tuple(M))for c,M,z in values))
            for c,M,series in values:
                assert top in M
                data[c,tuple(M)].append(decode(series))
    families=[(c,E,N)for c,E,N,_ in rows()if c in COLORS and N in FAMILIES]
    assert len(families)==len(set(families))==117
    for c,E,M in families:
        assert len(data[c,M])==3*sum(i>=8 for i in M)
    rows0={k:merge(*q) for k,q in data.items()}
    ref=decode(json.loads((results/'v20rvjet_FAf_tri.json').read_text(encoding='utf-8')))
    assert rows0['FAf',(0,1,3,11)]==merge(ref)
    A={c:merge(*(z for (k,M),z in rows0.items()if k==c)) for c in COLORS}
    obj={'families':sorted(families),'A3_RV_b':{c:encode(v)for c,v in A.items()},
         'by_N':[[c,M,encode(w)]for (c,M),w in sorted(rows0.items()) if c in COLORS]}
    save_json('v20jreik.json',obj)
    for c,w in A.items():print(c,w,flush=True)
    return obj

if __name__=='__main__':
    for a in sys.argv[1:]or ['0','1','2','join']:
        if a=='join':join()
        else:run(int(a))
