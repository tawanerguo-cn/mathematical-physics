"""Code generation for the homogeneous PP and PG angular numerators."""
from v20ab_positive import *
import os,subprocess,sys
BUILD=ROOT/'build/v20ab_fastpp'
def extract():
    out=[]
    AX,BX,U,RX=map(F,C.gens())
    W=1-AX-BX-U
    den={'am':AX+U,'bm':BX+U,'au':AX+U*(1-RX),'bu':BX+U*(1-RX),'A':AX,'B':BX,'m':U,'W':W,
         'y':BX+W,'c26':AX*(BX+U*(1-RX))-RX*U*W,'c53':BX*(AX+U*(1-RX))-RX*U*W,
         'gram':(AX+BX)**2-4*U*W,'d4':(1-RX)*(1-RX*U)+RX*W}
    for side in ['pp','pg']:
        p=rows(side)[0]
        if side=='pp':
            p['Z']-=8*(1-RX)*pp.borntrace(AX+U,BX+U,U,W)/U
        for lab,q in sorted(p.items()):
            k=side+lab
            sig=1
            fs=[]
            for t,e in q.d.factor()[1]:
                for name,val in den.items():
                    c=fmpq(t.leading_coefficient())/val.n.leading_coefficient()
                    if t==val.n*c:
                        assert abs(c)==1
                        sig*=int(c)**e
                        fs.extend([name]*e)
                        break
                else:raise ValueError(str(t))
            h,l,d,Q=lift(q.n)
            assert Q==1
            assert all(int(v[-2])>=1 for v,c in h.terms())
            z=h//r
            assert z*r==h
            out.append((k,fs,[(tuple(map(int,v)),sig*int(c)) for v,c in z.terms()]))
    return out

def generate():
    raw=extract()
    data=['struct coeff {int c; unsigned char i,j,k,l,m,n;};']
    ids=[];body=[]
    for i,(k,fs,terms) in enumerate(raw):
        ids.append('i'+k)
        data.append('static const coeff t'+k+'[]={'+','.join('{'+','.join(map(str,(c,*v)))+'}' for v,c in terms)+'};')
        body.append('  if('+('kind==0' if k.startswith('pp') else 'kind!=0')+')b[i'+k+']=eval(t'+k+',p)/('+'*'.join(fs)+');')
    data+=['enum {'+','.join(ids)+', ncoef};']
    return '\n'.join(data),'\n'.join(body)
def build(quad=False):
    BUILD.mkdir(exist_ok=True,parents=True)
    src=(ROOT/'src/v20ab_fastpp.cpp').read_text(encoding='utf-8')
    tables,body=generate()
    cpp=BUILD/('q.cpp' if quad else 'l.cpp')
    cpp.write_text(src.replace('// TABLES',tables).replace('// COEFFICIENTS',body),encoding='utf-8')
    subprocess.run(['g++','-std=gnu++17','-O2','-fno-fast-math','-shared',str(cpp),
             '-o',str(cpp.with_suffix('.dll' if os.name=='nt' else '.so')),'-lquadmath']+
             (['-DQUAD'] if quad else [])+([] if os.name=='nt' else ['-fPIC']),check=True)
if __name__=='__main__':build('--quad' in sys.argv)
