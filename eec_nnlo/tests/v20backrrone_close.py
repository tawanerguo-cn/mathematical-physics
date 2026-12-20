"""Collate exactly evaluated RR j=1 subintegrals; never fill uncomputed central pieces."""
from v20backrrone_join import *
ROOT=results.parent
def digest(p):return sha256(p.read_bytes()).hexdigest()
def audit():
    files=list(ROOT.glob('src/v20backrrone*.py'))
    for f in files:compile(f.read_text('utf8'),str(f),'exec')
    refs=read('backrrone_A4C1')
    table={};numbers=[];evidence={};n=0
    for k in (2,3):
        prefix=f'v20backrrone_d4_{k}_'
        num=read(f'backgap12_mix_{k}_3_18_26')
        table[str(k)]=[]
        for p in sorted(results.glob(prefix+'*.json')):
            tag=p.stem[len(prefix):]
            V=json.loads(p.read_text('utf8'));assert set(V)==set(colors)
            if tag in refs:assert V==refs[tag][str(k)]
            for i,c in enumerate(colors):
                z=V[c]
                assert set(z)==set(map(str,range(-4,1)))
                for j in range(-4,1):
                    q=s.sympify(z[str(j)])
                    assert not q.free_symbols and q.is_finite
                    if tag in num and j in (-4,-3):
                        numbers.append((abs(float(q)-num[tag]['values'][-1][i][j+7]),k,tag,c,j))
                    n+=1
            table[str(k)].append(tag)
            evidence[p.name]=digest(p)
    assert n==1015
    return dict(sources_compiled=len(files),stage_exact_cells=n,stage_blocks=table,sha256=evidence,
                numerical_leading_coefficients_checked=len(numbers),numeric_max_abs_difference=max(numbers))
def base():
    sources=[n for n in SOURCES if n!='backgap12']
    D={n:read(n)for n in sources}
    rows={}
    for k in ('2','3'):
        rows[k]={c:{str(j):str(s.expand(sum(coeff(t[k][c],j)for t in D.values())))for j in range(-4,1)}for c in colors}
    lp={c:s.sympify(q)for c,m,j,q in read('backrr_lead')['log']if m==3 and j==1}
    np={c:s.sympify(q)for c,m,j,q in read('backrr_join')['projection1']['log_raw']if m==3 and j==1}
    lead={c:[str(-2*lp.get(c,0)-coeff(rows['3'][c],-4)),
              str(-2*(np.get(c,0)-3*lp.get(c,0))-coeff(rows['2'][c],-4))]for c in colors}
    assert lead=={'FFF':['0','-3'],'FFA':['0','-3/4'],'FAA':['3/2','15/4'],
                  **{c:['0','0']for c in colors[3:]}}
    return dict(scope='RR m=3, single logarithm before the common inverse-Mellin prefactor. Contains all non-central terms and both measurement derivatives. Missing the full 12 block.',
       complete=False,source_hashes={n:digest(results/f'v20{n}.json')for n in sources},
       noncentral=rows,required_12_b_minus4_lp_nlp=lead)
def partial(other,center):
    vals={}
    for c in colors:
        kpart={}
        for k in ('2','3'):
            r=center['blocks'][k]['exact_subtotal'][c]
            s0=other['noncentral'][k][c]
            B=pre()
            kpart[k]=[s.expand(sum(B[i-j]*(coeff(s0,j-4)+coeff(r,j-4)) for j in range(i+1)))for i in range(5)]
        LP=kpart['3'];NL=kpart['2']
        vals[c]=dict(lp=stringify(LP),nlp=stringify([s.expand(NL[j]+5*LP[j]+5*f(LP,j-5))for j in range(5)]))
    return vals
if __name__=='__main__':
    out=base()
    out['checks']=audit()
    center=results/'v20backgap12_partial.json'
    if center.is_file():
        R=read('backgap12_partial')
        out['central_sha256']=digest(center)
        out['still_missing']={k:R['blocks'][k]['missing']for k in ('2','3')}
        out['physical_exact_subtotal_only']=partial(out,R)
    (results/'v20backrrone_partial.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print('exact cells',out['checks']['stage_exact_cells'],'max numeric difference',out['checks']['numeric_max_abs_difference'])
    print('central missing',out.get('still_missing','all'))
