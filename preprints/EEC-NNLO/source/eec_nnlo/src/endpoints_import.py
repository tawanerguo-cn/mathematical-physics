"""Regenerate exact QCD input numbers and cross-check tables, without evaluating remote code."""
import ast, io, json, hashlib, operator, re, tarfile, urllib.request, sys
from pathlib import Path
from sympy import Integer, symbols, zeta, pi, expand, Rational

ROOT = Path(__file__).resolve().parents[1]
CF, CA, F, S, a = symbols("CF CA F S a")
known = dict(cf=CF,ca=CA,nf=2*F,TF=Rational(1,2),NR=1,NFV=S,CF=CF,CA=CA,alpha=2*pi*a,Pi=pi,V=symbols('V'))
known.update({f"z{k}":zeta(k) for k in range(2,7)})
known.update({f"P{k}":symbols(f"P{k}") for k in range(6)})
known.update({t:symbols(t) for t in ('hg','hq','jq')})
def algebra(txt):
    binary = {ast.Add:operator.add,ast.Sub:operator.sub,ast.Mult:operator.mul,ast.Div:operator.truediv,ast.Pow:operator.pow}
    def parse(v):
        if isinstance(v,ast.Constant) and isinstance(v.value,int): return Integer(v.value)
        if isinstance(v,ast.Name): return known[v.id]
        if isinstance(v,ast.UnaryOp) and isinstance(v.op,ast.USub): return -parse(v.operand)
        if isinstance(v,ast.UnaryOp) and isinstance(v.op,ast.UAdd): return parse(v.operand)
        if isinstance(v,ast.BinOp) and type(v.op) in binary: return binary[type(v.op)](parse(v.left),parse(v.right))
        raise ValueError(ast.dump(v))
    return parse(ast.parse(re.sub(r'\s+','',txt).replace('^','**'),mode='eval').body)
from functools import lru_cache

@lru_cache(None)
def archive(addr,version):
    if len(sys.argv)>1:
        payload = (Path(sys.argv[1]) / (addr+'.src')).read_bytes()
    else:
        try:
            payload = urllib.request.urlopen('https://arxiv.org/src/'+addr+version,timeout=60).read()
        except OSError:
            payload = urllib.request.urlopen('https://arxiv.org/src/'+addr,timeout=60).read()
    return payload

def source(addr,name,versions):
    payload=archive(addr,versions[addr])
    with tarfile.open(fileobj=io.BytesIO(payload),mode='r:gz') as tar:
        raw=tar.extractfile('anc/'+name).read()
    digest=hashlib.sha256(raw).hexdigest()
    pinned=json.loads((ROOT/'data/endpoints_sha256.json').read_text())
    if pinned[addr+versions[addr]+'/anc/'+name]!=digest:
        raise ValueError("Ancillary digest differs from pinned version for "+name)
    return raw.decode(),digest
def import_all():
    versions={'1905.01310':'v1','2012.07859':'v2'}
    src={}
    path=ROOT/'data'
    text,src['1905.01310v1/anc/EECsmallz']=source('1905.01310','EECsmallz',versions)
    inputs={}
    for key, formula in re.findall(r'^([a-zA-Z_0-9]+)\s*:=([^:]+):',text,re.MULTILINE):
        if (re.fullmatch(r'(?:d{0,2}gT[qg]{2}[01]|gT[qg]q2|d?hee[qg][012]|J_[qg]_[12]|b_[01])',key)):
            inputs[key]=str(expand(algebra(formula)))
    (path/'endpoints_dmz.json').write_text(json.dumps(inputs,indent=2,sort_keys=True)+'\n')
    checks={}
    for var,name in [('small','EEC_zTo0.m'),('back','EEC_zTo1.m'),('m2','BulkMomentz.m')]:
        tx,src['2012.07859v2/anc/'+name]=source('2012.07859',name,versions)
        t=re.sub(r'\s+','',tx.split('[q] =',1)[-1])
        t=t.replace(r'\[Alpha]S','alpha').replace('delta[z]','V').replace('delta[1-z]','V')
        t=t.replace('d3sq[((-2+nc)*(-1+nc)*(1+nc)*(2+nc))/nc]','1')
        t=re.sub(r'PlusD\[(?:1-)?z,([0-5])\]',r'P\1',t)
        t=re.sub(r'Zeta\[([35])\]',r'z\1',t)
        t=re.sub(r'([hj])f\[([gq]),3,0\]',r'\1\2',t)
        formula=expand(algebra(t))
        if var=='m2':
            checks[var]=[str(formula.coeff(a,n)) for n in range(4)]
        else:
            checks[var]=[[str(formula.coeff(a,n).coeff(known[f"P{k}"])) for k in range(n*(2 if var=='back' else 1))] for n in range(4)]
            checks['v'+str(int(var=='back'))]=[str(formula.coeff(a,n).coeff(known['V'])) for n in range(4)]
    (path/'endpoints_emv.json').write_text(json.dumps(checks,indent=2,sort_keys=True)+'\n')
    print('Verified',len(src),'ancillary SHA-256 digests.')
if __name__=='__main__': import_all()
