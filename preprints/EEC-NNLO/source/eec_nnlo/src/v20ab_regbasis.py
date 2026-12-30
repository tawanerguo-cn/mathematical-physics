"""Change to physical tensor coordinates and merge opposite angular orientations."""
from v20ab_reduce import *
A,B,u,x=map(F,C.gens())
S=1-u-A-B
G=A*B-u*S

def readf(p):
    def pol(data):return C.from_dict({tuple(row[:-2]):fmpq(*row[-2:]) for row in data})
    d=C.constant(fmpq(p['scalar']))
    for item,k in p['factors']:d*=pol(item)**k
    return F(pol(p['top']),d)
def rows(s,merge=False,physical=False):
    raw=json.loads((ROOT/f'data/v20ab_reduce_{s}.json').read_text(encoding='utf-8'))
    T=[]
    for r in raw:
        out={}
        for name,data in r.items():
            if merge:
                name={'S3':'S6','S7':'S4','J3171':'J4161','J6171':'J3141','J6172':'J3142',
                      'J6271':'J3241','L56':'L23','L57':'L24','L53':'L26','L54':'L27'}.get(name,name)
            out[name]=out.get(name,F())+readf(data)
        T.append(out)
    if physical and len(T)>1:
        for a,b in T.pop().items():
            for t,h in zip(T,[S,-B*B/G,2*(A*B-2*u*S)/G,-A*A/G]):
                t[a]=t.get(a,F())+b*h
    return T
def inspect(rows,detail=False):
    seen={}
    for i,row in enumerate(rows):
        print('spin',i)
        for a,f in sorted(row.items()):
            if not f.n:continue
            fact=f.d.factor()[1]
            marks=[]
            for p,k in fact:
                label=seen.setdefault(str(p),chr(65+len(seen)))
                marks.append(label+str(k))
            print(a,len(f.n),','.join(sorted(marks)),flush=True)
    if detail:
        for p,k in seen.items():print(k,p)
if __name__=='__main__':
    import sys
    for s in sys.argv[1:]:
        v=rows(s,True,True)
        inspect(v,True)
