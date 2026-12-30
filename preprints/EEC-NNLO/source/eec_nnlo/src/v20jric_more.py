"""The other 33 i1 descendant rows. These omit the separate five-line remainders."""
from v20jric_exact import *
from v20jric_extra import records,materialize
from v20jpent_full import raws

def more():
    terms={};reps={}
    for (c,E),a in raws().items():
        if not any(primitive(c,E,j)[1]for j in range(3)):continue
        for (d,H),w in terms.items():
            if E!=H:continue
            f=a.leading_coefficient()/w.leading_coefficient()
            if a!=w*f:continue
            for det in range(3):
                D=defaultdict(R)
                for *k,v in fullterms(c,E,1,det):D[tuple(k)]+=v
                for *k,v in fullterms(d,H,1,det):D[tuple(k)]-=v*f
                assert not any(D.values())
            reps[d,H].append((c,f));break
        else:
            terms[c,E]=a;reps[c,E]=[(c,Q(1))]
    return reps

def runone(U,c,E,j):
    fn=path0(c,E,j)
    if fn.exists():return
    tic=time.time()
    with contextlib.redirect_stdout(io.StringIO()):
        T=materialize(records(c,E),j)
        X=first(U,T);del T
        Z=grouped(1,U,X,False);del X
        W=grouped(2,U,Z,False);del Z
    rows=[[int(k),g,list(map(str,v.coeffs()))]for (p,k,g),v in W.items()if v.length()]
    val=min((next(k for k,q in enumerate(row)if Q(q)) for i,g,row in rows),default=8)
    data=dict(c=c,E=E,j=j,valuation=val,rows=rows,scope='i1 only. j is the index after a possible 0<->1 exchange.')
    fn.write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='utf8')
    print('reduced',c,E,j,'val',val,'terms',len(rows),'elapsed',round(time.time()-tic,2),flush=True)
def reduceall(D):
    for j in (0,2,1):
        U=Fast(j)
        for c,E in D:runone(U,c,E,j)
        U.clear();del U;gc.collect()

def finish(D):
    out=[];total={c:[s.S.Zero]*8 for c in ('FFF','FFA','FAA')}
    for (c,E),row in D.items():
        if not all(path0(c,E,j).exists()for j in range(3)):continue
        z=[contribution(c,E,j)for j in range(3)]
        V=[s.expand(sum(s0))for s0 in zip(*z)]
        for h,y in row:
            f=s.Rational(str(y))
            values={k-6:s.expand(f*x)for k,x in enumerate(V)}
            assert not any(v.free_symbols for v in values.values())
            name='v20jric_'+h+'_'+'_'.join(map(str,E))+'_cut1.json'
            (results/name).write_text(json.dumps(values,indent=1,default=str)+'\n',encoding='utf8')
            residual=[len(primitive(h,E,j)[1])for j in range(3)]
            assert any(residual)
            out.append(dict(color=h,E=E,unreduced_counts=residual,A3_RV_b=values))
            for k,x in values.items():total[h][k+6]+=x
        print('calculated',c,E,[str(s.N(v,7))for v in V],flush=True)
    totals={c:{k-6:s.expand(x)for k,x in enumerate(q)}for c,q in total.items()}
    metadata=dict(scope='N=013715, remaining 33 i1 contributions only. Fullterms(generated part). Separate five-line residuals NOT included. b=-epsilon before factor 16.',
                  powers=list(range(-6,2)),terms=out,expected=sum(map(len,D.values())),A3_RV_b=totals,
                  representatives=[[c,E,[[h,str(t)]for h,t in row]]for (c,E),row in D.items()])
    (results/'v20jric_more.json').write_text(json.dumps(metadata,indent=1,default=str)+'\n',encoding='utf8')
    print('total rows',len(out),flush=True)
if __name__=='__main__':
    D=more()
    print('representatives',len(D),sum(map(len,D.values())),flush=True)
    if 'finish'not in sys.argv:reduceall(D)
    finish(D)
