"""Locate derivative spikes without changing the estimates. Repeat a flagged point as h varies."""
from v6angle import *
def locate(seed):
    x=qmc.Sobol(9,seed=seed).random_base2(15)
    fn=ct.CDLL(str(work/'full.so')).project6
    y=np.zeros((len(x),59))
    fn(len(x),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_double(.000025),ct.c_double(1e-6),ct.c_double(.0001))
    k=int(np.argmax(np.abs(y[:,22])))
    return dict(seed=seed,id=k,x=x[k].tolist(),point=y[k,22]/len(x))
def compileprobe():
    s=(base/'src/v6angle.cpp').read_text()
    s=s.replace('static void angular(','''static FILE*fp;
static void angular(''').replace('if(!useful)return;', '''if(!useful)return;
 Inv inv;inv.fill(p);fprintf(fp,"event");
 for(int i=0;i<5;i++)for(int j=0;j<i;j++)fprintf(fp," %.17g",inv.s[i][j]);fprintf(fp,"\\n");''').replace('r[j]+=sm;r[9+j]+=corr;r[18+j]+=sm+corr;\n    r[27+j]', '''if(j==4) fprintf(fp,"%d %.15g %.15g %.15g %.15g %.15g %.15g %.15g\\n",k,t,G,sm,corr,scale*gw*op.f*f.P,scale*w*(op.f*tr+2*b*op.df)*f.P,scale*w);
    r[j]+=sm;r[9+j]+=corr;r[18+j]+=sm+corr;
    r[27+j]''')
    s+='''extern "C" void observe(double*x,double*out,double h,double c,const char*path){fp=fopen(path,"w");project6(1,x,out,h,c,.0001);fclose(fp);}'''
    (work/'peak.cpp').write_text(s)
    subprocess.run(['g++','-O3','-march=native','-std=c++17','-fno-math-errno','-fPIC','-shared','-I.', '-I'+str(base/'src'),'peak.cpp',str(base/'build/v5d5/kernel.o'),'-l:libgfortran.so.5','-o','probe.so'],check=True,cwd=work)
def replay(t):
    x=np.array(t['x']);fn=ct.CDLL(str(work/'probe.so')).observe
    p=work/'case.txt'
    records=[]
    for h in [2e-4,1e-4,5e-5,2.5e-5,1.25e-5,6.25e-6,3.125e-6]:
        y=np.zeros(59)
        fn(ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_double(h),ct.c_double(1e-6),str(p).encode())
        records.append([h,*list(y[[4,13,22,49,56]]/32768)])
        if h==2.5e-5:
            assert abs(records[-1][3]-t['point'])<1e-9*(1+abs(t['point']))
            ev=[]
            for line in p.read_text().splitlines():
                w=line.split()
                if w[0]=='event':ev.append(dict(s=list(map(float,w[1:])),pieces=[]));continue
                a=np.array(w,float);a[3:]/=32768;ev[-1]['pieces'].append(a.tolist())
            for e in ev:
                e['sum']=np.sum(e['pieces'],axis=0)[3:].tolist()
                e['pieces']=sorted(e['pieces'],key=lambda k:-abs(k[4]))[:12]
            t['events']=ev
    t['hscan']=records
    print(t['seed'],t['id'],records[3][3],records[-1][3],flush=True)
    return t
if __name__=='__main__':
    f=base/'results/v6peak.json'
    if 'locate' in sys.argv:
        raw=read('data/v6angle_c6.jsonl')
        pick=sorted(raw,key=lambda r:-r['peak'][22])[:3]
        with Pool(3) as w:cases=w.map(locate,[r['seed'] for r in pick])
    else:cases=json.loads(f.read_text())
    compileprobe();f.write_text(json.dumps(list(map(replay,cases)),indent=2)+'\n')
