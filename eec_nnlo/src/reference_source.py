"""Recover B40 and the flavour-squared VV from the pinned EERAD3 tarball.
Only the two listed source hashes are accepted. No Fortran execution required.
"""
import hashlib,tarfile,json,re,sys,contextlib,io
from pathlib import Path
import sympy as sp
from reference_local import compact
from reference_reduce import ROOT,OUT

def read(tar,rel,digest):
    path,=[n for n in tar.getnames() if n.endswith(rel)]
    b=tar.extractfile(path).read()
    if hashlib.sha256(b).hexdigest()!=digest:
        raise ValueError('Unexpected source code')
    return b.decode()

def proof(file):
    with tarfile.open(file,'r:*') as tar:
        tree=read(tar,'/src/core/ants.f','fbfc353ece02bda146c3a84823b645d66170955000c093da0d3790ef282ad5bc')
        virt=read(tar,'/src/Zqq/vvirtZQ.f','ab01946f957a6513b7a0ac84b8ee5ebab6dff39fae7bbd6b7f1fb53a2d07c0c3')
    # Remove fixed-form continuation columns. Check before specializing kinematics.
    terms=tree.split('function B40(s12,s13,s14,s23,s24,s34)')[1].split('return')[0]
    terms=re.sub(r'\n     \+',' ',terms)
    D={k:sp.Symbol(k) for k in ('s12','s13','s14','s23','s24','s34')}
    variables=list(D.values())
    for line in terms.splitlines()[1:]:
        if '=' not in line:continue
        lhs,rhs=line.replace('0d0','0').split('=')
        D[lhs.strip()]=sp.sympify(rhs.strip(),locals=D)
    err0=sp.cancel(D['B40']-compact(*variables))
    assert err0==0
    with contextlib.redirect_stdout(io.StringIO()):
        from check_trace import A,B,u,X,Y,S,F,H
    sub=dict(zip(variables,[S,(B-u+X)/2,(B-u-X)/2,(A-u+Y)/2,(A-u-Y)/2,u]))
    err1=sp.cancel(u*D['B40'].subs(sub)-F+H/u)
    assert err1==0
    L,M,T,Z=sp.symbols('L M T zeta2')
    vparts={}
    for k in ('F20','F11','FR'):
        lines=virt.split('      '+k+' = 0.')[1].split('\n\n')[0]
        lines=re.sub(r'\n     [\+&]',' ',lines)
        lines=re.sub(r'(?<=\d)\.','',lines)
        expr=sp.S.Zero
        for term in lines.split(' '+k+' = '+k+' + ')[1:]:
            for name,v in [('GYZ1(0)','L'),('HZ1(0)','M'),('GYZ2(0,0)','(L**2/2)'),('HZ2(0,0)','(M**2/2)')]:
                term=term.replace(name,v)
            expr+=sp.sympify(term.strip(),locals={'t':T,'L':L,'M':M,'zeta2':Z})
        vparts[k]=sp.expand(expr/T)
    expected=sp.Rational(182,81)-4*Z/9-2*(L+M)/3+(L**2+M**2)/9
    err2=sp.expand(sum(vparts.values())-expected)
    assert err2==0
    ans={'B40_minus_compact':str(err0),'u_B40_minus_F_plus_H_over_u':str(err1),
         'parts_per_ordering_over_T':{k:str(v) for k,v in vparts.items()},
         'VV_sum_minus_shortcut_per_ordering':str(err2)}
    print(ans)
    with (OUT/'reference_source.json').open('w') as f: json.dump(ans,f,indent=2)
    return ans

if __name__=='__main__':
    proof(sys.argv[1] if len(sys.argv)>1 else ROOT/'refs'/'reference'/'eerad.tar.gz')
