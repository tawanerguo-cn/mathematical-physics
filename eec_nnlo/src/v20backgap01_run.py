"""Uniform average over the six assignments of the rapidity regulator."""
from v20backgap01_energy import *
from hashlib import sha256
directions={(1,-1):2,(1,2):2,(3,-1):1,(3,4):1}
def signed(raw,cap,parts,orders,verbose=False):
    start=monotonic()
    for tag in parts:
        for par,w0 in directions.items():
            D=Energy(tag,par)
            label=f'{tag}_{par[0]}_{par[1]}'
            K=D.periods(cap)
            print('periods',tag,par,round(monotonic()-start,2),flush=True)
            for k in orders:
                tab=raw[k][tag]
                A=D.integrate(tab,verbose)
                C=contract(A,K,cap)
                print(k,tag,par,len(tab),len(A),round(monotonic()-start,2),flush=True)
                yield k,label,C
            D.clear()
def run(orders=(3,2),cap=4,parts='GCE',verbose=False):
    start=monotonic()
    raw={k:merge(compact(k))for k in orders}
    print('compact',[(k,[(tag,len(t))for tag,t in v.items()])for k,v in raw.items()],round(monotonic()-start,2),flush=True)
    output=defaultdict(dict)
    for k,label,C in signed(raw,cap,parts,orders,verbose):
        output[k][label]=export(C,cap)
        path=results/'v20backgap01_parts.json'
        path.write_text(json.dumps(output,indent=1)+'\n',encoding='utf8')
    D={}
    for k in orders:
        C=defaultdict(lambda:s.S.Zero)
        for tag in parts:
            for par,w0 in directions.items():
                label=f'{tag}_{par[0]}_{par[1]}'
                for i,color in enumerate(colors):
                    for j,x in output[k][label][color].items():
                        C[i,int(j)]+=s.Rational(w0,6)*s.sympify(x)
        D[k]=export({q:s.expand(v)for q,v in C.items()},cap)
        print(k,json.dumps(D[k]),flush=True)
    if parts=='GCE'and len(orders)==2:
        (results/'v20backgap01.json').write_text(json.dumps(D,indent=2)+'\n',encoding='utf8')
    return D
if __name__=='__main__':
    install(865)
    run()

