"""Generate the exact rational coefficients and compile the H_SS series summand."""
from pathlib import Path
from v20ab_hval import ROOT,charts
from flint import fmpz_mpoly_ctx
import os,subprocess,sys,ast,json
import sympy as sp
BUILD=ROOT/'build/v20ab_hss'

def horner(v,names):
    if not names:
        return 'R(%d)'%v[0][1] if v else 'R(0)'
    t={}
    for indices,c in v:t.setdefault(int(indices[0]),[]).append((indices[1:],c))
    out='R(0)'
    for i in range(max(t),-1,-1):
        if out!='R(0)':out='('+out+'*'+names[0]+')'
        if i in t:
            item=horner(t[i],names[1:])
            out=item if out=='R(0)' else '('+out+'+'+item+')'
    return out

def generate():
    ring=fmpz_mpoly_ctx.get(('a','b','u'))
    x,y,w=ring.gens()
    a,b,u=sp.symbols('a b u')
    D=4*u-(a+b)**2
    data=[]
    for j,stem in enumerate(['hsym','hzz']):
        group=json.loads((ROOT/f'results/v20ab_{stem}.json').read_text(encoding='utf-8'))
        assert tuple(group)==('1','La','Lb','Ls','Lu','C','Ra','Rb')
        den=[
         (1 if j else 3)*a**2*b**2*(a-u)*(b-u)*(1-a)*(1-b)*D,
         a**2*b*(a-u)**2*(1-a)**2*(D if j else 3),
         a*b**2*(b-u)**2*(1-b)**2*(D if j else 3),
         a**2*b**2*D**2*(1 if j else 3),a**2*b**2*(a-u)**2*(b-u)**2*D**2*(1 if j else 3),
         a*b*D**2*(1 if j else 3),a**2*b*(D if j else 3),a*b**2*(D if j else 3)]
        for i,v in enumerate(group.values()):
            tree=ast.parse(v,mode='eval')
            assert all(isinstance(e,(ast.Expression,ast.Name,ast.Load,ast.Constant,ast.UnaryOp,
                       ast.USub,ast.BinOp,ast.Add,ast.Sub,ast.Mult,ast.Div,ast.Pow)) for e in ast.walk(tree))
            n,d=sp.fraction(sp.sympify(v))
            assert sp.expand(d-den[i])==0,(j,i,sp.factor(d))
            P=ring.from_dict({m:int(c) for m,c in sp.Poly(n,a,b,u).terms()})
            data.append((P,P.compose(x+w,1-y,w)))
    out=[]
    for side in range(2):
        out.append('static void pol%d(R a,R b,R u,R *num){'%side)
        for j,f in enumerate(data):out.append('num[%d]=%s;'%(j,horner(list(f[side].terms()),'abu')))
        out.append('}')
    out.append('static const int mpow[7][3][3]={'+','.join('{'+','.join('{'+','.join(map(str,p))+'}' for p in M)+'}' for M in charts)+'};')
    out.append('static const R li2b[18]={'+','.join('R('+str(sp.N(sp.bernoulli(2*j)/sp.factorial(2*j+1),40))+'Q)' for j in range(1,19))+'};')
    return '\n'.join(out)

def build(quad=False):
    BUILD.mkdir(parents=True,exist_ok=True)
    src=ROOT/'src/v20ab_hss.cpp'
    cpp=BUILD/('hss'+('q' if quad else 'l')+'.cpp')
    text=src.read_text(encoding='utf-8').replace('// INSERT_HSS',generate())
    cpp.write_text(text,encoding='utf-8')
    dest=cpp.with_suffix('.dll' if os.name=='nt' else '.so')
    cmd=['g++','-std=gnu++17','-shared','-O1','-fno-fast-math']
    if quad:cmd.append('-DQUAD')
    if os.name!='nt':cmd.append('-fPIC')
    subprocess.run(cmd+[str(cpp),'-o',str(dest),'-lquadmath'],check=True)
if __name__=='__main__':build('--quad' in sys.argv)
