"""Exact checks of the CF^2 (TF nf) EERAD3 finite antenna integrands.
Only the pinned SHA-256 source is accepted. Independent of the Fortran build.
"""
from pathlib import Path
from hashlib import sha256
import re,json,tarfile,argparse
import sympy as s
from reference_reduce import ROOT,OUT

DIGEST='1c813ee2e80145b17afc65d1db1eec0e0346d3f31f81dd630f0218b4d82f60fb'

def statements(src,name):
    """Fixed form Fortran, ignoring full-line comments and column 6 flags."""
    match=re.search(r'^      function '+name+r'\(.*?^      end\s*$',src,re.M|re.S|re.I)
    assert match,name
    out=[]
    for line in match[0].splitlines():
        if not line.strip() or line[0]!=' ':continue
        body=line[6:].split('!')[0].replace(' ','').lower()
        body=re.sub(r'(?<=\d)d0\b','',body)
        if line[5]==' ':out.append(body)
        else:out[-1]+=body
    return out

def assign(items,key):
    return [r.split('=')[1] for r in items if r.startswith(key+'=')]

def parse(expr,known=None):
    local=dict(known or {})
    expr=expr.replace('as/2/pi','1').replace('dlog(','log(')
    for k in re.findall(r'[a-z][a-z0-9]*',expr):
        if k!='log':local.setdefault(k,s.Symbol(k,positive=True))
    return s.sympify(expr,locals=local,rational=True)

def coefficient(expr):
    # x = CF tau/N * l5 -> -2*l5. CF kept independent at this stage.
    tr,cn,cf=s.symbols('tr cn cflo',positive=True)
    return s.expand(-2*expr/cf).coeff(tr,1).coeff(cn,-1)

def prove(file):
    assert sha256(Path(file).read_bytes()).hexdigest()==DIGEST
    with tarfile.open(file) as tar:
        def read(name):
            member,=[n for n in tar.getnames() if n.endswith('/src/'+name+'.f')]
            return tar.extractfile(member).read().decode()
        sig=read('Zqq/sigZQ')
        vs=read('Zqq/aversub2ZQ')
        ants=read('core/ants')
        rr1=read('Zqq/aversub0ZQ')
        rr2=read('Zqq/aversub1ZQ')
    result={'archive_sha256':DIGEST,'checks':{}}
    def check(label,expr):
        x=s.expand(s.expand_log(expr,force=True))
        assert x==0,(label,x)
        result['checks'][label]=str(x)
    # C40 argument ordering is critical here. Verify the exact compact
    # numerator and the identical-antiquark exchange symmetry.
    table=statements(ants.replace('real(8) function C40(', 'function C40('),'C40')
    assert assign(table,'c40')==['-wt/2.d0/s1234**2']
    a,b,c,d,e,f=s.symbols('a b c d e f',positive=True)
    r,j,v=a+b+d,b+c+f,d+e+f
    local={'wt':0,'y12':a,'y13':b,'y14':c,'y23':d,'y24':e,'y34':f,
           'y123':r,'y134':j,'y234':v}
    for rhs in assign(table,'wt'):
        local['wt']=parse(rhs,local)
    W=(a+c+d+f)*(a*f-c*d)
    compact=-(2*b*(a+d)*(c+f)/(r*j)+(W+b*e*(c-a-d-f))/(r*v)
             +(-W+b*e*(a-c-d-f))/(j*v)+2*e*(b*e-(a+c)*(d+f))/v**2)/(2*d*f)
    check('C40_compact',s.cancel(s.together(compact+local['wt']/2)))
    check('C40_2_4',s.cancel(s.together(compact-compact.xreplace({a:c,c:a,d:f,f:d}))))
    treec=assign(statements(sig,'sig4zq'),'treec40')[-1]
    assert 'c40(s34,s24,s23,s14,s13,s12)' in treec
    result['C40_second_args']=['34','24','23','14','13','12']
    A,B,C,F1,F2=s.symbols('Atilde B Csym F12 F21')
    inv='12 13 14 23 24 34 123 124'.split()
    y={k:s.Symbol('y'+k,positive=True) for k in inv}
    sy={'s'+k:v for k,v in y.items()}
    D=-2+sum(s.log(y[k]) for k in ('13','14','23','24'))/6
    h=-s.Rational(10,9)+2*s.log(y['34'])/3
    four=statements(sig,'sig4zq')
    local={'one':0,'treea40tilde':A,'treeb40':B,'treec40':C,**sy}
    for key in ('cale30','ee3b','ee2y','ee3a','ff3'):
        rhs=assign(four,key)[-1]
        for i,label in enumerate(('12','21')):
            a,b=label
            arg=f'(n{a},n{b},n3,n4)'
            term='2*fua12'+arg+'+fub12'+arg
            assert key!='ff3' or term in rhs
            local['f'+label]=(F1,F2)[i]
            rhs=rhs.replace(term,'f'+label)
        local[key]=parse(rhs,local)
    expr=next(v for v in assign(four,'sig4zq') if 'ff3' in v)
    direct=coefficient(parse(expr,local))
    check('RV_real4',direct-D*A-(19+3*s.log(y['34']/y['12']))*B-4*h*C-(F1+F2)/2)
    result['RV_real4']=str(s.collect(s.expand(direct),[A,B,C]))
    vsfac=assign(statements(sig,'sig3zqs'),'sig3zqs')[-1]
    check('RV_mapped3_prefactor',coefficient(parse(vsfac))-s.Symbol('onee',positive=True)*2)
    E,At,T0,A3=s.symbols('E30 A31t T A30')
    ee=assign(statements(ants,'e31t'),'e31t')[-1]
    check('E31t',parse(ee,{'e30e':E})+4*E)
    counter=statements(vs,'vs1bcnfon')
    mappings=[q for q in counter if q.startswith('callpmap4to3old')]
    assert len(mappings)==4
    result['RV_mappings']=mappings
    env={'var':1}
    for key in ('betaf','cala30','cale30'):
        env[key]=parse(assign(counter,key)[-1])
    env.update({'e30':E,'e31t':-4*E,'a31t':At,'t':T0,'a30':A3})
    n=0
    for q in counter:
        if q.startswith('a31hat') and q.endswith('=0'):
            env[q.split('=')[0]]=0
        if q.startswith('cale30x='):
            env['cale30x']=parse(q.split('=')[1],env)
        if not q.startswith('wtsub=var*'):continue
        part=re.sub(r'(a31t|t|e30|e31t|a30)\([is]\d+,[is]\d+,[is]\d+\)',r'\1',q.split('=')[1])
        value=2*parse(part,env)
        expected=E*(At+s.Rational(3,2)*T0) if n<2 else A3*T0*D
        check('RV_map'+str(n+1),value-expected)
        n+=1
    assert n==4
    for name in ('sig5zq','sig4zqs','sig3zqds'):
        block=statements(sig,name)
        base=next(v for v in assign(block,name) if 'tt3' in v)
        check('RR_'+name,coefficient(parse(base))-s.Symbol('tt3',positive=True))
        r=assign(block,'tt3')[-1]
        result[name+'_components']=re.findall(r'([a-z][a-z0-9]*)\(',r)
    for src,tag in ((rr1,'s'),(rr2,'ds')):
        for c in 'cde':
            key='b50'+c+tag
            a=statements(src,key)
            result[key+'_map_count']=len([q for q in a if q.startswith('callpmap')])
    assert 'sig5zqw=sig5zqw-sig4zqsw-sig3zqdsw' in statements(sig,'sig5zqa')
    assert 'sig4zqw=sig4zqw-sig3zqsw' in statements(sig,'sig4zqa')
    print(json.dumps(result,indent=2))
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path,nargs='?',default=ROOT/'refs'/'reference'/'eerad.tar.gz')
    result=prove(p.parse_args().archive)
    (OUT/'nsref_kernel.json').write_text(json.dumps(result,indent=2)+'\n')
