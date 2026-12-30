"""Parse bare splitting amplitudes and time-like moments, no CAS evaluation."""
from __future__ import annotations
import ast
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import sys
import tarfile
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'data/v20end_input.json'
DIGEST = {
    'anc/Split_q2qg_NLO_TimeLike.m': 'a3fa9de23d16f51c4e5573b094062086b1cf5617a127a56b359c38c5729bb405',
    'anc/Split_q2qg_NNLO_TimeLike.m': '0475f6361b91a00570299ac375aa4982f4708bbf496c1efffc9ebfca9401ef08',
    'anc/Split_g2gg_NLO_TimeLike.m': '0c56cedc1c3bf78e723ab5a9e33cdea2c23399163f08350abda96f84b04ed7a7',
    'anc/Split_g2qqbar_NLO_TimeLike.m': '0157da330be25c52c928ca6f275bbf98adc007c177d894f5021b618a5c8d9858',
    'anc/JetAnomalousDimensions.m': 'd672eb9b75e378793af4cc7e4129d516d85a3ba4ed1f818a5f05a1b76adf9fc1',
}
# (epsilon, quark fraction, CF, CA, TF nf, pi, zeta3, zeta5, i, log(s/mu^2))
NAMES = ['e','z','CF','CA','nf','Pi','Z3','Z5','I','L']
ZERO = (0,)*len(NAMES)

def monomial(node):
    if isinstance(node,ast.Constant) and type(node.value) is int:
        return Q(node.value),ZERO,()
    if isinstance(node,ast.Name):
        if re.fullmatch('G[01]+',node.id):
            return Q(1),ZERO,tuple(map(int,node.id[1:]))
        p=list(ZERO)
        p[NAMES.index(node.id)] = 1
        return Q(2 if node.id=='nf' else 1),tuple(p),()
    if isinstance(node,ast.UnaryOp) and isinstance(node.op,(ast.USub,ast.UAdd)):
        a,p,w=monomial(node.operand)
        return (-a if isinstance(node.op,ast.USub) else a),p,w
    if not isinstance(node,ast.BinOp):
        raise ValueError(ast.dump(node))
    a,p,w=monomial(node.left)
    b,t,v=monomial(node.right)
    if isinstance(node.op,ast.Pow):
        if t!=ZERO or v or w or b.denominator!=1 or not 0<=b<=8:
            raise ValueError(ast.dump(node))
        return a**int(b),tuple(x*int(b) for x in p),()
    if isinstance(node.op,ast.Div) and not v:
        return a/b,tuple(x-y for x,y in zip(p,t)),w
    if isinstance(node.op,ast.Mult) and not (v and w):
        return a*b,tuple(x+y for x,y in zip(p,t)),w+v
    raise ValueError(ast.dump(node))

def split(raw,loop):
    t=re.sub(r'\s','',raw.decode().split('\n',1)[1])
    t=t.replace(r'\[Epsilon]','e').replace(r'Log[q2/\[Mu]2]','L').replace('^','**')
    t=re.sub(r'G\[([01,]+),z\]',lambda m:'G'+m[1].replace(',',''),t)
    t=re.sub(r'Zeta\[([35])\]',r'Z\1',t)
    assert t.startswith('{') and t.endswith('}') and t.count(',') in (1,3)
    result=[]
    for y in t[1:-1].split(','):
        # All additive terms are top-level monomials, except the very first sign.
        cols=defaultdict(Q)
        y=y.replace('(-571*CA**2)/1296','-(571*CA**2)/1296')
        for m in re.findall(r'[+-]?[^+-]+',y):
            a,p,w=monomial(ast.parse(m,mode='eval').body)
            e,z,f,c,n,pi,z3,z5,i,L=p
            assert f+c+n==loop and 0<=i<=1 and (pi-i)%2==0
            cols[(e,z,f,c,n,pi,z3,z5,i,L,w)]+=a
        # Test every log and phase against exp[loop*epsilon*(i*pi-L)].
        expect=defaultdict(Q)
        import math
        hi=6-2*loop
        for (e,z,f,c,n,pi,z3,z5,i,L,w),a in cols.items():
            if L or i:continue
            for l in range(hi-e+1):
                expect[(e+l,z,f,c,n,pi,z3,z5,0,l,w)]+=a*Q((-loop)**l,math.factorial(l))
        # Imaginary coefficients from tan(loop*pi*e) * real coefficients
        for (e,z,f,c,n,pi,z3,z5,i,L,w),a in list(expect.items()):
            for j,b in [(1,Q(1)),(3,Q(1,3)),(5,Q(2,15))]:
                if e+j<=hi:expect[(e+j,z,f,c,n,pi+j,z3,z5,1,L,w)]+=a*loop**j*b
        bad=[(k,cols.get(k,0),expect.get(k,0)) for k in set(cols)|set(expect)
             if cols.get(k,0)!=expect.get(k,0)]
        if bad:raise ArithmeticError((len(bad),bad[:4]))
        result.append([[*key[:8],list(key[-1]),str(a)] for key,a in sorted(cols.items())
                       if a and not key[9] and key[0] <= (3 if loop==1 else 1)
                       and (not key[8] or loop==1)])
        # A phase power is fixed by the parity of the power of pi.
    return result

def moment_data(raw):
    # Whitelisted polynomial syntax. Keep the only extra NLO moment and
    # independently recheck every overlapping DMZ input used at this order.
    from endpoints import _read
    import sympy as s
    dmz=json.loads((ROOT/'data/endpoints_dmz.json').read_text(encoding='utf-8'))
    pat=r'gammaT\[2, (\d), (\d), "([qg]{2})"\] = (.*?)(?=\s*gammaT\[)'
    checks=0
    extra={}
    for p,k,channel,value in re.findall(pat,raw.decode(),re.S):
        key='d'*int(k)+'gT'+channel+p
        if key not in dmz and not (p=='1' and k=='2' and channel.endswith('q')):
            continue
        value=re.sub(r'\s','',value).replace('^','**').replace('nf','(2*F)')
        if not re.fullmatch(r'(?:[0-9()+*/-]|CF|CA|F|z[2-6])+',value):
            raise ValueError(value)
        value=re.sub(r'z([2-6])',r'zeta(\1)',value)
        x=s.expand(_read(value))
        if key in dmz:
            assert s.expand(x-_read(dmz[key]))==0,(key,x)
            checks+=1
        else:
            extra[key]=str(x)
    assert len(extra)==2 and checks==22,(extra,checks)
    return extra,checks

def load(path,arxiv,names):
    content=Path(path).read_bytes() if path else urlopen('https://arxiv.org/src/'+arxiv,timeout=100).read()
    ret=[]
    with tarfile.open(fileobj=io.BytesIO(content),mode='r:gz') as f:
        for name in names:
            raw=f.extractfile(name).read()
            if sha256(raw).hexdigest()!=DIGEST[name]:raise ValueError('source changed: '+name)
            ret.append(raw)
    return ret

def run(paths=()):
    if paths and len(paths)!=2:raise ValueError('Specify both source archives, or neither.')
    a,b=paths or (None,None)
    names=list(DIGEST)
    amps=load(a,'2408.03019',names[:4])
    moments,checks=moment_data(load(b,'2606.02714',names[4:])[0])
    result={'sha256':DIGEST,'source':['https://arxiv.org/abs/2408.03019','https://arxiv.org/abs/2606.02714'],
            'dmz_equal_inputs':checks,'additional_moments':moments,
            'columns':'epsilon x CF CA F pi zeta3 zeta5 GPL_word rational, multiply by i for odd pi powers',
            'log_and_phase_checked_through_epsilon':[4,2],
            'LOOP1':split(amps[0],1),'LOOP2':split(amps[1],2),
            'GG1':split(amps[2],1),'QQ1':split(amps[3],1)}
    OUT.write_text(json.dumps(result,separators=(',',':'))+'\n',encoding='utf-8')
    print('times 2 helicities, terms retained',[[len(col) for col in result['LOOP'+str(m)]] for m in (1,2)])
    print('independent time-like moments crosschecked',checks)
if __name__=='__main__':run(sys.argv[1:])
