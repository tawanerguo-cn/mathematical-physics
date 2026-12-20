"""Rational Hermite reduction of the Bqq polar angle; all letters kept exact."""
from v20sing_bphi import *
from v20four_gpl import linear,root_t
from math import comb

# Coordinates in u=h/t.  's' represents 1+q, 'c' means t*q, 'w' means 1/t.
roots={'0':Rat(0),'1':Rat(1),'q':q,'s':1+q,'Y':Y,'c':t*q,'w':1/t,'d':1+q-t*q,'a':1+q-1/t}
byroot={description(r):key for key,r in roots.items()}
paths=[Rat(1),W]
# Basis V=log v, M=log e, H=log h, J=log j, C=-L*I/2, 
# R,S=hard without the I term.  Z=log(tq)*log(t).
links={
 'H':[('0','1',1)],'J':[('s','1',1)],
 'R':[('c','V',1),('c','H',-1),('w','H',-1),('0','H',1),('0','V',-1),('0','M',1)],
 'S':[('d','V',1),('d','J',-1),('a','J',-1),('s','J',1),('s','V',-1),('s','M',1)],
 'E':[('c','V',1),('c','H',-1),('w','H',-1),('d','V',1),('d','J',-1),('a','J',-1)]+
       [(p,k,n) for p in ('q','1')for k,n in [('V',-1),('H',1),('J',1)]]
}
base={'1':{'1':1},'V':{'A':1,'B':1},'M':{'M':1},'C':{'C':1},'E':{'Z':1},'R':{'C':1},'S':{'C':-1},'H':{'A':1},'J':{'B':1}}
# At u=q, A=log(t*q), B=log(t), Z=A*B.
@lru_cache(None)
def expand(k):
    out=Counter({(name,()):n for name,n in base[k].items()})
    for p,l,n in links.get(k,[]):
        for (i,w),m in expand(l).items():out[(i,(p,)+w)]+=n*m
    return {k:v for k,v in out.items()if v}

def convert(row):
    d={}
    for k,b in row.items():
        if k.startswith('L'):
            arg,k1=(h,'H')if k[2]=='r'else(j,'J')
            f=(1/(1-arg/(v if k[3]=='v'else Rat(1)))).reduce()
            b0=(b*f).reduce()
            if k[1]=='1':
                add(d,'1',b0)
                b0=(b0*f).reduce()
            add(d,k1,b0)
            if k[3]=='v':add(d,'V',-b0)
        elif k in ('Br','Bu'):
            arg,k1=(h,'R')if k=='Br'else(j,'S')
            add(d,k1,b)
            add(d,'C',(b*(s-2*v/arg)/L).reduce())
        elif k=='I':add(d,'C',(-2*b/L).reduce())
        else:add(d,{'E':'E','one':'1','lnv':'V','lne':'M','lnr':'H','lnu':'J'}[k],b)
    return reduce(d)
def expand_rationals(r):
    for pole,n,b in split(r):
        yield None if pole is None else byroot[description(pole)],n,b

if __name__=='__main__':
    table=read()
    for idx in range(2):
        st=time.perf_counter()
        d=convert({k:w[idx]for k,w in table.items()})
        print(idx,'convert',time.perf_counter()-st,flush=True)
        YD={}
        for key,r in d.items():
            pieces=list(expand_rationals(r))
            print(key,len(r.num),len(r.den),[(p,n,len(b.num))for p,n,b in pieces],time.perf_counter()-st,flush=True)
            YD[key]=[[p,n,*write_term(b)]for p,n,b in pieces]
        save('bu_parts'+str(idx),YD)
