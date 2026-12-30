"""Project the gluon ends of the color correlations before summing over labels."""
import v11weight as w
from v11weight import ROOT,subprocess,json,np,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
P=ROOT/'build/w13'
def build():
    # Preserve the soft, collinear and spin treatment of the original grid.
    P.mkdir(parents=True,exist_ok=True)
    w.path=P
    w.build()
    src=(ROOT/'src/v11weight.cpp').read_text()
    i=src.index('   tree3(');j=src.index('  for(int i=0;i<6;i++){\n    int d=')
    src=src[:i]+'''   for(int j=0;j<5;j++){
     accum[o[5]][2][j]+=A[j]+G[j]/2;
     for(int l:{1,2,3,4}){
       auto &U=accum[o[l]];
       U[1][j]+=G[j]/2;
       U[2][j]+=(-G[j]/4+A[j]/2+((l==1||l==4)?1:-1)*R[j]/4)/2;
     }
   }
  }
'''+src[j:]
    (P/'wg.cpp').write_text(src)
    subprocess.run(['g++','-I'+str(ROOT/'src'),'-I'+str(P),'-O3','-march=native','-std=c++17',str(P/'wg.cpp'),'-o',str(P/'w')],check=True)
def local():
    import v11local as v,inspect
    ns=dict(vars(v),path=P)
    body=inspect.getsource(v.run).replace("ROOT/'src/v11weight.cpp'","path/'wg.cpp'").replace("('RRg','RRq','RRi')","('RRg',)").replace('float(sum(v*val','[0,.5,.5,.5,.5,1][j]*float(sum(v*val')
    exec(body,ns)
    return ns['run']()
def run():
    build()
    test=local()
    pts=json.loads((ROOT/'results/v11weight.json').read_text())['points']
    out={z:{} for z in pts}
    with ThreadPoolExecutor(3) as pool:
        t=time.monotonic()
        for n in (14,21):
            for z,a in zip(pts,pool.map(lambda z:w.point(z,n),pts)):
                out[z][str(n)]=a[1:3]
                print(n,z,round(time.monotonic()-t,2),a[1][0],a[2][0],flush=True)
    return dict(scope='Wg counts half per gluon end',colors=['FFA','FAA'],powers=list(range(-2,3)),local=test,points=out)
if __name__=='__main__':
    (ROOT/'results/v13wg.json').write_text(json.dumps(run(),indent=1)+'\n')
