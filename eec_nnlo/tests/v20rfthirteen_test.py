"""Independent selection, source-row coverage and analytic comparisons."""
from v20rfthirteen import *
def compare(k,data,old):
    result=solve(k,data,show=True)
    for c,A in result['b'].items():
        B=old['b'][c]
        for t in set(A)|set(B):
            d=sy.expand(sy.sympify(A.get(t,'0'))-sy.sympify(B.get(t,'0')))
            assert not d,(k,c,t,d)
    print('matched',k,result['method'],result['beta'],flush=True)
def smoke(ids):
    rows=json.loads((results/'v20rfthirteen_rows.json').read_text('utf8'))
    for i,(k,raw) in enumerate(cases()):
        if i in ids:
            c=min(raw,key=lambda y:len(raw[y]))
            compare(k,{c:raw[c]},rows[str(i)])
        if i>=max(ids):break
if __name__=='__main__':smoke(list(map(int,sys.argv[1:]))or [57,83,168,170])
