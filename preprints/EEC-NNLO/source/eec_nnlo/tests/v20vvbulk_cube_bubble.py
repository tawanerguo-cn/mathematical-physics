"""Test same joint alpha/phase implementation on the independently known Fff channel."""
from v20vvbulk_cube_build import *
from v20vvbulk_run import expected
def source():
    c,e,M,tt=load(files['RVq'])['rows'][315]
    assert c=='Fff'
    tab=defaultdict(lambda:defaultdict(Q))
    for entry in tt:
        w,d,s,E=unpack(entry)
        tab[E][(*s,d)]+=w
    raw=convert({(c,tuple(e),tuple(M)):tab},(2,))
    out=defaultdict(Poly)
    for (col,m,a,p),v in raw.items():
        # F^m=(a0*a1*s01)^m in this topology.
        u=list(p);u[0]+=m
        out[0,0,tuple(i+m for i in a),tuple(u)]+=v
    return {k:v for k,v in out.items()if v}
def build_test():
    k=(2,)
    data=source()
    (folder/'cube2.hpp').write_text(matrix22(data,True),encoding='utf-8')
    n=0
    with (folder/'cube2.txt').open('w',encoding='utf-8')as out:
        for (sec,chart,rev,ori,t),R,det,L,V in chartrows(k,data):
            d=np.maximum(0,1-L)
            assert set(d).issubset({0,1,3})and V.max()<=15 and sum(d>0)<=3
            r=np.eye(5,dtype=int);r[:4,:4]=R
            print(sec,chart,rev,det,*images(k)[ori],*t,2,*r.ravel(),*d,0,*V,0,file=out)
            n+=1
    if not (folder/'geometry.hpp').exists():gen22()
    subprocess.run(['g++','-std=c++17','-O2','-march=native','-fno-math-errno','-Ibuild/v20vvbulk',
                    '-DCUBEBUBBLE','-mstackrealign','src/v20vvbulk_cube.cpp','-o',str(folder/'cube2.exe')],cwd=root,check=True)
    return n
def probe(z,n,extra):
    cmd=[str(folder/'cube2.exe'),str(folder/'cube2.txt'),str(z),str(n),'.22',str(extra),'0','1000000','1e-8']
    result=subprocess.run(cmd,cwd=root,check=True,text=True,capture_output=True)
    y=np.fromstring(result.stdout,sep=' ').reshape(2,5)
    assert np.all(y[1]==0) and np.isfinite(y).all()
    return y[0]
def run():
    n=build_test()
    out=dict(raw='RVq:315, Fff connected only',cones=n,configs=[[5,9],[7,11]],points={})
    for z in ('0.5','0.25','0.75'):
        ref=expected(z);print(z,ref,flush=True)
        values=[]
        for args in out['configs']:
            v=probe(z,*args);print(args,v,'max gap',abs(v-ref).max(),flush=True)
            values.append(v.tolist())
        out['points'][z]=dict(reference=ref.tolist(),samples=values)
        (root/'results/v20vvbulk_cube_bubble.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':run()
