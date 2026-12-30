"""Rational Gauss-Manin system after integrating t. k=X in the final energy."""
from v20sing_bhermite import *
import v20four_gpl as final

rho=(q*(1+q-2*X)/(X*(1-X))).reduce()
def deriv(F):
    return Rat(F.derivative(1))+rho*F.derivative(2)
def D(r):
    return ((deriv(r.num)*r.den-r.num*deriv(r.den))/Rat(r.den**2)).reduce()
def at_pole(r,a):
    if not r:return Rat(0)
    return (at_t(r.num,Rat(a))/at_t(r.den,Rat(a))).reduce()

@lru_cache(None)
def omega(h,n=0):
    f=parse(h).num
    if not n or degree(f)<2:
        return Rat(f.derivative(0),f).reduce(),(deriv(f)/Rat(f)).reduce(),Rat(0)
    a,b,c,d=abc(h)
    diag=(-D(d)/(2*d)).reduce()
    A=((2*D(a)*t+D(b)+(2*a*t+b)*diag)/(2*a*Rat(f))).reduce()
    return Rat(one,f),A,diag
@lru_cache(None)
def wedge(h,n,g):
    ft,fk,_=omega(h,n)
    gt,gk,_=omega(g)
    v=(ft*gk-fk*gt).reduce()
    if not v:return []
    a=list(pieces(v))
    assert all(elementary(f,m)for f,m,c in a)
    assert not (v-sum(c*form(f,m)for f,m,c in a)).reduce()
    return a

def maps(P):
    # X=k, q=z*k*(1-k)/(1-z*k)
    d=max(degree_q(P),0)
    R=final.q.reduce()
    Q0=ring.constant(0)
    for j in range(d+1):
        b=ring.from_dict({(0,e[1])+(0,)*9:c for e,c in P.terms()if e[2]==j})
        Q0+=b*R.num**j*R.den**(d-j)
    return Q0,R.den**d
def degree_q(P):return int(P.degrees()[2]) if P else -1
def substitute(r):
    a,d=maps(r.num);b,e=maps(r.den)
    return Rat(a*e,b*d).reduce()
def make(idx):
    st=time.perf_counter()
    terms=read_t(idx)
    links=connectionX(idx,read_parts(idx))
    states=list(terms)
    mat={}
    for Y in states:
        if Y in mat:continue
        i=Y[-1]
        row={}
        if Y[0]=='b':
            a=Y[1]
            for j,g,c in links[i]:
                r=at_pole(omega(g)[1],a)
                if r:add(row,('b',a,j),(r*c).reduce())
        else:
            _,h,n,i=Y
            ft,fk,diag=omega(h,n)
            if diag:add(row,Y,diag)
            for a in (0,1):
                b=at_pole(fk,a)
                if b:add(row,('b',a,i),(b*(2*a-1)).reduce())
            for j,g,c in links[i]:
                for f,m,u in wedge(h,n,g):
                    add(row,('U',f,m,j),(u*c).reduce())
        mat[Y]=reduce(row)
        states.extend(mat[Y].keys())
    idxs={i:n for n,i in enumerate(mat)}
    powers=Counter()
    scales={};pool=[];cache={}
    def lift(r):
        s=description(r)
        if s not in cache:
            b=substitute(r)
            for f,n in b.den.factor()[1]:
                powers[variable(f)]=max(powers[variable(f)],int(n))
            cache[s]=len(pool)
            pool.append(write_term(b))
        return cache[s]
    matrix=[[[idxs[j],lift(c)]for j,c in row.items()]for row in mat.values()]
    print(idx,'states',len(idxs),'links',sum(map(len,matrix)),'factors',len(pool),'poles',dict(powers),'time',time.perf_counter()-st,flush=True)
    weights=[]
    factor=(1-final.z)/(1-final.z*final.k)**2
    for i,r in terms.items():
        w=(substitute(r)*factor).reduce()
        for f,n in w.den.factor()[1]:
            powers[variable(f)]=max(powers[variable(f)],int(n))
        weights.append([idxs[i],*write_term(w)])
    print('weight poles',dict(powers),'time',time.perf_counter()-st,flush=True)
    vals=dict(states=list(idxs),matrix=matrix,weights=weights,pool=pool,powers=dict(powers))
    save('bk'+str(idx),vals)
    return vals
if __name__=='__main__':
    make(0)
    make(1)
