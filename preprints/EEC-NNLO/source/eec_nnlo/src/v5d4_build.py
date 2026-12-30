"""Generate stable c++ rational kernels from SHA256-pinned source; no source changes."""
from nsref_kernel import statements, assign, ROOT, DIGEST, parse
from pathlib import Path
import hashlib,tarfile,sympy as sp,re,subprocess

build=ROOT/'build/v5d4'
def source(filename):
    archive=ROOT/'refs/reference/eerad.tar.gz'
    assert hashlib.sha256(archive.read_bytes()).hexdigest()==DIGEST
    with tarfile.open(archive) as tar:
        n,=[n for n in tar.getnames() if n.endswith('/src/'+filename+'.f')]
        return tar.extractfile(n).read().decode().replace('real(8) function ','function ')

def kernels():
    ants,virt=map(source,['core/ants','Zqq/virtZQ'])
    a,b,c,d,e,f,K=sp.symbols("a b c d e f K")
    loc=dict(zip(['s12','s13','s14','s23','s24','s34'],[a,b,c,d,e,f]))
    loc.update(s134=b+c+f,s234=d+e+f,wt=0,lnf=0)
    out=[]
    for name in ['a40','b40','lnf']:
        if name=='lnf':
            body=assign(statements(virt,name),name)
            assert sum(k.count('7**s12') for k in body)==1
            for rhs in body:loc[name]=parse(rhs.replace('7**s12','7*s12'),loc)
            w=loc[name]/16
        else:
            body=statements(ants,name)
            for rhs in assign(body,'wt'):loc['wt']=parse(rhs,loc)
            w=parse(assign(body,name)[-1],loc)
        den=(b+c+f)**2*(d+e+f)**2*f*f*(1 if name=='b40' else b*e)
        num=sp.cancel(den*w)
        n0=sp.factor(num.subs(f,0))
        print(name,n0)
        k0=sp.cancel(n0/(b*e-c*d)**2)
        assert sp.denom(k0).is_number
        out.append(sp.expand(num-n0)+k0*K*K)
    sub,items=sp.cse(out,symbols=sp.numbered_symbols('h'))
    def cc(v):
        p=sp.ccode(v)
        p=re.sub(r'pow\((\w+), (\d+)\)',lambda m:'('+'*'.join([m[1]]*int(m[2]))+')',p)
        return re.sub(r'(\d+)\.0\b',r'\1.L',p)
    lines=['inline void tree(T a,T b,T c,T d,T e,T f,T K,T &A,T &B,T &L){']
    lines+=[' T %s=%s;'%(s,cc(k)) for s,k in sub]
    lines+=[' T inv=1/sq((b+c+f)*(d+e+f)*f);']
    for name,v in zip('ABL',items):lines.append(' '+name+'=('+cc(v)+')*inv'+(';' if name=='B' else '/(b*e);'))
    lines+=['}']
    for rhs in assign(statements(virt,'uc12'),'uc12'):
        if rhs=='0':continue
        rhs=re.sub(r'([a-z]+\d+)\((p[^)]*)\)',lambda m:m[1]+'_'+m[2].replace(',','').replace('p',''),rhs)
        rhs=re.sub(r'(s\d+)\*\*\(-([12])\)',lambda m:'(1/('+'*'.join([m[1]]*int(m[2]))+'))',rhs)
        rhs=re.sub(r'(s\d+)\*\*([23])',lambda m:'('+'*'.join([m[1]]*int(m[2]))+')',rhs)
        assert '**' not in rhs
        lines+=['uc12='+rhs.replace('log(','logl(')+';']
    return '\n'.join(lines)
if __name__=='__main__':
    build.mkdir(parents=True,exist_ok=True)
    h=kernels()
    t,u=h.split('\nuc12=',1)
    (build/'tree.inc').write_text(t+'\n')
    (build/'uc12.inc').write_text('uc12='+u+'\n')
    for file,output in [("v5d4.cpp","quad"),("v5d4_moment.cpp","moment")]:
        subprocess.run(['c++','-std=c++17','-I'+str(build),'-DEXTENDED','-O3','-march=native',str(ROOT/'src'/file),'-o',str(build/output)],check=True)
