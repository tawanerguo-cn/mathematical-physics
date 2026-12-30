"""Verify the t=0 tangent treatment for every projected zero block.
The regularized value at t=0 is the leading vector at t=1 minus all
regularized logarithmic moments multiplied by their residues.
"""
from v20jettwin_107project import *
from v20jettwin_107words import products
from v20jettwin_107exact import pack,periods,s

def run():
    T=json.loads((results/'v20jettwin_107_project.json').read_text(encoding='utf-8'))
    M=connection()[2];V=boundary_vectors();labels=set();L=[];rows=[]
    for (ci,n,l,k),d,x in T:
        if l:continue
        depth=0
        while any(x):
            label=ci+3*depth;labels.add(label)
            for key,v in V.items():
                z=sum(int(a)*int(b)for a,b in zip(x,v))
                if z:L.append([label,n,key,[],str(Q(z,d))])
            if n<6:
                for j,A in enumerate(M):
                    z=act(x,A)
                    if not any(z):continue
                    assert j<4
                    for i,a in enumerate((1,2)if j==3 else (1,)):
                        dd,u=normalize(d,[-a*v for v in z])
                        rows.append([[label,n,j,i],dd,u])
            depth+=1;x=act(x,M[0])
            assert depth<10
    L.extend([c,n,key,w,str(v)]for c,n,key,w,v in products(rows)if w)
    G=periods(6);D=pack(G,6,L)
    cells=defaultdict(list)
    for (c,n,w,y),v in D.items():
        if any(j>=3 for j in w):p=s.Symbol('W'+''.join(map(str,w)))
        else:p=G(tuple((0,1,-1)[j]for j in w))
        cells[c,n].append(y*p*s.Rational(str(v)))
    anomalies=[(c,n,s.expand(s.Add(*q)))for (c,n),q in cells.items()if s.expand(s.Add(*q))]
    print('zero-projection checks',len(L),len(D),sorted(labels),anomalies[:2],flush=True)
    assert not anomalies
    out=dict(scope='For each color c and m, the residual zero-eigenvalue row times A0^m times the regularized initial value at t=0 vanishes through b^6.',
             cases=[[j%3,j//3]for j in sorted(labels)],ordered_terms=len(L),residual=[])
    (results/'v20jettwin_107_endpoint.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
