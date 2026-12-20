"""Central one-gap logarithms using the same Schwinger reduction."""
from v20backgap01_logrun import *

def feed():
    src=json.loads((results/'v20backrrone_fliplog.json').read_text('utf8'))
    rows={i:defaultdict(dict)for i in (2,3)}
    for idx,tag,z,m,i,j,n,r,p,q in src:
        c=R(P([Q(x)for x in q]))
        put(rows[2+idx%2][tag],(idx,z,m,i,j,n,r,p),c)
    return rows,sorted(set(t[0]for t in src))
def main(cap=6):
    install(858)
    allrows,ids=feed()
    for tag in 'AC':
        path=results/f'v20backgap01_logflip{tag}{cap}.json.gz'
        if not path.exists():
            t=interpolate(tag,allrows,cap)
            putw('flip'+tag,cap,t)
            print('prepared',tag,len(t),flush=True)
            del t
    answer=defaultdict(lambda:s.S.Zero)
    for tag in 'AC':
        src=getw('flip'+tag,cap)
        for d,e in product((1,-1),(5,-5)):
            path=results/f'v20backgap01_flip{tag}_{d}_{e}.json'
            if path.exists():
                row=json.loads(path.read_text('utf8'))
            else:
                Z=LogEngine(tag,d,e).run(src,cap)
                row=[[i,m,str(v)]for (k,i,m),v in Z.items()if v]
                path.write_text(json.dumps(row,indent=1)+'\n',encoding='utf8')
            for i,m,v in row:answer[i,m]+=s.sympify(v)/4
    assert all(s.expand(answer[i,-5])==0 for i in ids)
    A={i:{j:str(s.expand(answer[i,j]))for j in range(-4,1)}for i in ids}
    (results/'v20backgap01_flip.json').write_text(json.dumps(A,indent=1)+'\n',encoding='utf8')
    print('done',len(A),flush=True)
if __name__=='__main__':main()

