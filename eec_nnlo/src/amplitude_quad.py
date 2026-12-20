"""Binary128 verification. Run from the project root with a C++ compiler and libquadmath."""
from amplitude_exact_checks import load
from amplitude_angle import ROOT,LD,PERM,connection,moving_words
from amplitude_qqg import reduction,pointF
import amplitude_gpl as g
import mpmath as mp
import numpy as np
import json,subprocess,tempfile,time,sys,os
from collections import defaultdict
def gluon_B():
    uv=[[2,0,0,0,0],[0,1,1,0,0],[0,1,1,0,0],[0,1,1,0,0],[0,0,0,1,1],[0,0,0,1,1]]
    mat=defaultdict(int)
    for i,mon in enumerate(g.BASIS):
        for k,q in enumerate(mon):
            tail=mon[:k]+mon[k+1:]
            if q<3:
                for b,c in enumerate(uv[q]):mat[i,g.BASIS.index(tail),b]+=c
            else:
                a,h=q-3,(q-2)%3
                for v,w in ((a,h),(h,a)):
                    j=g.BASIS.index(tuple(sorted(tail+(v,))))
                    for b in range(5):mat[i,j,b]+=uv[w][b]-uv[v+3][b]
    return [(i,j,b,c) for (i,j,b),c in mat.items() if c]
def emit(fp,points,nmax):
    def line(*args):print(*args,file=fp)
    def rows(x):
        line(len(x))
        for row in x:line(*row)
    mp.mp.dps=48
    line(nmax,mp.pi**2,mp.zeta(3))
    words,idx,B=moving_words()
    rows([(i,idx[w[1:]],w[0],1) for i,w in enumerate(words) if w])
    rows(B)
    data=load()
    line(len(data['coefficients']))
    for d,n,r,t in data['coefficients']:line(*d,n,len(r),*r,len(t),*t)
    line(len(data['channels']))
    a=mp.mpf(1)/3
    F=pointF(a,a,max(162,nmax),mp.mpf,'*')
    allidx=reduction('*')[1]
    for ch,src in data['channels'].items():
        if ch=='ggg':
            f0=[mp.log(a)]*3+[2*mp.polylog(2,1-a)+mp.log(a)**2-mp.zeta(2)]*3
            f=[mp.fprod(f0[k] for k in w) for w in g.BASIS]
        else:
            f=[F[allidx[w]] for w in reduction(ch)[0]]
            assert src['basis']==json.loads(json.dumps(reduction(ch)[0]))
        line(ch,len(f),*f,len(src['permutations']))
        for perm,v in src['permutations'].items():
            A,B=(g.A,gluon_B()) if ch=='ggg' else connection(tuple(map(int,perm)),ch)
            rows(A);rows(B)
            for row in v:rows(row)
    line(len(points),*points)
def run(points=None):
    start=time.perf_counter()
    data=json.loads((ROOT/'results'/'amplitude_qqg_angles.json').read_text())['points']
    gg=json.loads((ROOT/'results'/'amplitude_ggg.json').read_text())
    mp.mp.dps=46
    if not points:points=list(data)
    answers={'working':'binary128, 142 terms; rational coefficients from amplitude_angle_coefficients.json.gz','points':{}}
    with tempfile.TemporaryDirectory() as work:
        from pathlib import Path
        exe=Path(work)/'amplitude_quad'
        subprocess.run([os.environ.get('CXX','g++'),'-std=gnu++17','-O3',str(ROOT/'src'/'amplitude_quad.cpp'),'-lquadmath','-o',str(exe)],check=True)
        with (Path(work)/'in').open('w+') as f:
            emit(f,points,142)
            f.seek(0)
            proc=subprocess.Popen([str(exe)],stdin=f,stdout=subprocess.PIPE,text=True)
            for line in proc.stdout:
                z,*cols=line.split()
                ans={}
                for k,re,im in zip(cols[0::3],cols[1::3],cols[2::3]):
                    item={'real':re,'imag':im}
                    if z in data:
                        ref=next(r['ggg_stripped'] for r in gg if LD(r['z'])==LD(z)) if k=='ggg' else data[z][k]['series']
                        item['abs_gap_to_stable']=str(abs(mp.mpf(ref)-mp.mpc(re,im)))
                    ans[k]=item
                answers['points'][z]=ans
                print(z,ans,time.perf_counter()-start,flush=True)
                assert all(mp.mpf(x.get('abs_gap_to_stable','0'))<mp.mpf('1e-10') for x in ans.values())
                if points==list(data):
                    (ROOT/'results'/'amplitude_quad.json').write_text(json.dumps(answers,indent=2)+'\n')
            assert proc.wait()==0
    if points==['0.37']:
        (ROOT/'results'/'amplitude_quad_extra.json').write_text(json.dumps(answers['points'],indent=2)+'\n')
    return answers
if __name__=='__main__':run(sys.argv[1:])
