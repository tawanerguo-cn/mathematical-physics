"""Independent scalar checks on the 03, 013, 07 and 0715 Laurent coefficients.

Run from eec_nnlo with build/lib and src on PYTHONPATH. No split table or
pre-existing projected sum enters these checks.
"""
from collections import defaultdict
import json
from time import perf_counter
from flint import acb as C,ctx,fmpq_poly as Poly
import sympy as s
import v20jrplain as J
import v20rvjet_line as L
from v20rvjet_mixed import massless
from v20rvjet_exact import attach,finish,base
from v20rvjet_rat import norm,combine

def alternate(m,D):
    """Expand both nonnegative powers. This eliminates the rank-three w system."""
    T=defaultdict(dict);U={}
    n,Gn=norm()
    pair=int(m[-1]==3)
    for key,poly in D.items():
        P,k,X,Z,A,nu,eta=key
        assert min(P[1:])>=0 and not any(Z[:2])
        if not k or min(X[:2])<0:continue
        U[key]=poly
        g,G=J.alpha_rational(P,X,Z,A,nu,eta,m)
        attach(T,'plain',(P[0]-pair*A,*P[1:]),X,Z[-1],pair,0,J.scalar(poly)*n*g,combine(G,Gn),base(0))
    exact=finish(T,False)
    match=J.solve(m,U)
    assert all(not s.expand(v-exact.get(j,0))for j,v in match.items())
    return dict(checked=len(U),scalar_count=len(D),zero_orders=list(match))

def identities(terms):
    """Two tests which compare genuinely different integration variables."""
    F=defaultdict(Poly);Zden=defaultdict(Poly);mfree=defaultdict(Poly)
    nf=nz=nm=0
    for (c,M),d in terms.items():
        if M[-1]!=3:continue
        for key,y in d.items():
            P,k,X,Z,A,nu,eta=key
            if k==0:
                mfree[key]+=y;nm+=1
                if any(Z[:2]):continue
                nf+=1
                F[key]+=y
                for i in range(3):
                    P1=tuple(a+int(i==t)for t,a in enumerate(P))
                    F[P1,1,X,Z,A,nu,eta]-=y
            if k==1 and any(Z[:2]):
                nz+=1
                l=Z.index(1)
                i,j=[u for u in range(3)if u!=l]
                X0=tuple(x-int(t==i and X[i]>=X[j] or t==j and X[j]>X[i]) for t,x in enumerate(X))
                Zden[P,k,X0,(0,0,0),A,nu,eta]+=y
                for t in (i,j):
                    X1=tuple(x+int(t==v)for v,x in enumerate(X0))
                    Zden[P,k,X1,Z,A,nu,eta]-=y
    out={}
    for name,D,n in [('F=p+q+f',F,nf),('1-x[i]=x[j]+x[l]',Zden,nz)]:
        ans=J.solve((0,3),D)
        assert not any(ans.values()),(name,ans)
        out[name]=dict(inputs=n,joint_zero_orders=list(ans))
    return out,nm,mfree

def free_value(b,n,D):
    # Explicit spin Gamma factors and the transverse massless two-point
    # function, then a finite-b 2F1 half-interval recurrence in the energies.
    bank=defaultdict(lambda:C(0))
    for (P,k,X,Z,A,nu,eta),poly in D.items():
        g=A-b;i=1+nu[0]-g-sum(eta)-len(eta);j=1+nu[-1]-g
        h=nu[1]+1 if len(nu)==3 else 0
        w=g.gamma()*i.gamma()*j.gamma()*(i+j+h).rgamma()
        if h:w*=C(h).gamma()
        p,q,r=P
        key=(p-A,q,r),0,X,Z,0,(),()
        bank[key]+=w*sum(v*(4+2*b)**i0 for i0,v in enumerate(poly.coeffs()))
    return sum(v*massless(b,k,n)for k,v in bank.items() if v)*L.norm(b)*(1+b).rgamma()

def centered(eta,xp,xm,series):
    # Both the even and odd parts are required to agree. b^1 is especially
    # sensitive to mistakes in weight six. No interval claim for the truncation.
    pred={j:C(str(s.N(v,140)))for j,v in series.items()}
    odd=(xp-xm)/(2*eta)-sum(c*eta**(j-1)for j,c in pred.items()if j%2)
    even=(xp+xm)/2-sum(c*eta**j for j,c in pred.items()if not j%2)
    assert max(float(abs(r)) for r in (odd,even))<1.e-8,(odd,even)
    return dict(exact_b1=str(s.N(series[1],27)),even_residual=even.str(12),odd_over_b_residual=odd.str(12))

def run():
    t=perf_counter()
    allkeys,D=J.inventory()
    keys,H=J.inventory(lambda c,e,m:L.eligible(e,m))
    saved=json.loads((J.res/'v20jrplain.json').read_text(encoding='utf8'))
    assert json.loads(json.dumps(allkeys))==saved['families']
    assert len(allkeys)==186
    for c,series in saved['A3_RV_b'].items():
        for j,v in series.items():
            assert not s.expand(s.sympify(v)-sum(s.sympify(x['A'][j])for name,x in saved['parts'].items() if name.startswith(c+'_')))
    check={}
    for (c,m),rows in H.items():
        check[c+'_'+''.join(map(str,m))]=alternate(m,rows)
    print('polynomial',check,round(perf_counter()-t,1),flush=True)
    relations,numfree,free=identities(D)
    print('relations',relations,round(perf_counter()-t,1),flush=True)
    exact={key:J.solve(key[1],rows)for key,rows in H.items()}
    exact['k=0']=J.solve((0,3),free)
    ctx.prec=590
    step=C('1e-9');n=460
    values=[]
    for b in [step,-step]:
        val=defaultdict(lambda:C(0))
        for (c,connected,m),w in L.solve(b,n,lambda c,e,m:c in J.COLS).items():val[c,m]+=w
        val['k=0']=free_value(b,n,free)
        print('finite b',b.str(4),round(perf_counter()-t,1),flush=True)
        values.append(val)
    errs={}
    for key,series in exact.items():
        name=key if isinstance(key,str)else key[0]+'_'+''.join(map(str,key[1]))
        errs[name]=centered(step,values[0][key],values[1][key],series)
    report=dict(all_families=len(allkeys),all_scalars=sum(map(len,D.values())),
        comparison_to_v20rvjet_exact=check,identities=relations,
        direct_finite_b=dict(line_families=len(keys),line_scalars=sum(map(len,H.values())),massless_scalars=numfree,
        step='1e-9',precision_bits=ctx.prec,recurrence=n,comparisons=errs,
        note='Even residual and odd residual divided by b after subtracting the exact series through b^1. Finite-b truncation is not enclosed.'))
    print(json.dumps(report['direct_finite_b'],indent=1))
    (J.res/'v20jrplain_cross.json').write_text(json.dumps(report,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
