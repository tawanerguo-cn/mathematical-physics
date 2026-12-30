"""All six two-loop 3-particle small-angle jet coefficients, through epsilon^2.
The computation has no external numerical parameters or fitted periods.
"""
from v20kg import *
from endpoints import _read,CF,CA,F

def records():
    a=split_records()
    b=reduce_ang(a)
    c=angular(b)
    d=nonabelian()
    return c,d,dict(q_collinear=len(a),q_one_scale=len(b),q_form=len(c),g_form=len(d))

def compute():
    c,d,hist=records()
    # The t^2 term in the folded g kernel is a multiple of the q,Ff channel.
    # Compute once to the same order in the same angular normalization.
    Q0=reduce_both(c);G0=reduce_both(d)
    hist['q_log']=len(Q0);hist['g_log']=len(G0)
    table={'q':{},'g':{}}
    book={}
    for tag,X,names in [('q',Q0,('FF','FA','Ff')),('g',G0,('Af','AA','Ff'))]:
        book[tag]=[[c,i,j,[str(v) for v in coeff.coeffs()]]for (c,i,j),coeff in sorted(X.items())]
        Z=final(X)
        for c,key in enumerate(names):
            a=sum(x*(-e)**j for j,x in Z[c].items())
            if tag=='g'and key!='Ff':
                a+=(1 if key=='Af' else -(1-e)/2)*sum(x*e**j for j,x in table['q']['Ff'].items())
            a=a.expand()
            assert a.coeff(e,-3)==0 and not a.free_symbols-{e}
            table[tag][key]={j:a.coeff(e,j) for j in range(-2,3)}
    return table,book,hist

def verify(table):
    K=json.loads((results/'v20end_match.json').read_text(encoding='utf8'))['K2_three_required']
    checks=[]
    for tag,cols in table.items():
        for k,t in K[tag].items():
            i=int(k);ref=_read(t)
            val=sum({'FF':CF**2,'FA':CF*CA,'Ff':CF*F,'Af':CA*F,'AA':CA**2}[key]*c[i]for key,c in cols.items())
            assert s.expand(ref-val)==0,(tag,i,s.expand(ref-val))
            checks.append([tag,'full_required',i])
    fq=json.loads((results/'v20end_barnes.json').read_text(encoding='utf8'))['2']['K']
    fg=json.loads((results/'v20endface_gluon.json').read_text(encoding='utf8'))['K2g_CF_F_three']
    for tag,t in [('q',fq),('g',fg)]:
        v=s.expand(sum(z*e**j for j,z in table[tag]['Ff'].items())-_read(t))
        assert v==0,(tag,v)
        checks.append([tag,'Ff through eps^2'])
    ints=json.loads((results/'v20endface_nonab.json').read_text(encoding='utf8'))
    for tag in ('Af','AA'):
        v=table['g'][tag][2];t=ints[tag]['levels'][-1]['K'][-1]
        diff=abs(float(s.N(v,18))-t)
        assert diff<2e-9
        checks.append(['g',tag,'against finite two-dimensional integral',diff])
    return checks

def main():
    table,book,hist=compute()
    for tag,cols in table.items():
        for k,v in cols.items():print(tag,k,v[2],s.N(v[2],18),flush=True)
    obj=dict(scheme='K2;3, spin averaged CDR, coupling alpha_s/(4*pi), epsilon=(4-D)/2. Ff denotes CF*TF*nf.',**table)
    obj['checks']=verify(table);obj['counts']=hist
    obj['basis']='[c, i, j, polynomial in b=-epsilon] with i=0,1,-1 encoded by 0,1,2. Gluon entries before the q,Ff addition.'
    obj['reduced']=book
    (results/'v20k2.json').write_text(json.dumps(obj,default=str,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':main()
