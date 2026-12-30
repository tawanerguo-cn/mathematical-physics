# SPDX-License-Identifier: GPL-3.0-or-later
"""Convert the pinned one-loop amplitudes to exact Laurent monomials times one form factor."""
from v20virt_build import source,root
from flint import fmpq as Q
from collections import Counter,defaultdict
from itertools import combinations,permutations
from functools import lru_cache
from math import prod
import re,json,gzip,time
letters=tuple(''.join(q)for n in (2,3,4)for q in combinations('1234',n))
pairs=letters[:6]
def units():
    s=source()
    s=s[s.index('      real(8) function C40('):].lower()
    for t in re.split(r'(?=^      (?:real\(8\) )?function )',s,flags=re.M):
        if not t:continue
        lines=[]
        for a in t.splitlines():
            if len(a)<7 or a[0]!=' ':continue
            if a[5]==' ':lines.append(a[6:72].replace(' ',''))
            else:lines[-1]+=a[6:72].replace(' ','')
        name=lines[0].split('function')[1].split('(')[0]
        if name.startswith('f'):continue
        body=[x for x in lines if '='in x and not x.startswith(('p','s','y','implicit'))]
        if len(body)<=1:continue
        n=body[0].split('=')[0]
        assert body[0]==n+'=0d0',(name,body[0])
        if name.startswith('u'):factor=Q(1)
        else:
            last=body.pop()
            if name=='lnf':factor=Q(8,3)
            elif name=='c40':factor=Q(-1,2)
            else:
                assert last in (name+'=-'+n,name+'=-'+n+'/s134/s234')
                factor=Q(-1)
        for a in body[1:]:
            assert a.startswith(n+'='+n),(name,n,a[:90])
            a=a[2*len(n)+1:].lstrip('+').replace('y','s')
            mark=''
            if a.startswith('l'):
                if a.startswith('log('):
                    m=re.match(r'log\(s(\d+)\*\*\(-1\)\*s(\d+)\)\*',a)
                    assert m,a[:100]
                    mark='log(p'+m[1]+',p'+m[2]+')'
                    a=a[m.end():]
                else:
                    mark,a=a.split(')*',1)
                    mark+=')'
            yield n,mark,a,factor
@lru_cache(None)
def mark(name):
    if not name:return ('one',)
    f,args=name[:-1].split('(')
    assert all(x[0]=='p'for x in args.split(','))
    return (f,*(x[1:]for x in args.split(',')))
def parse():
    terms=defaultdict(lambda:defaultdict(Q))
    def monomial(expr,pow0):
        c=Q(1)
        a=list(pow0)
        for k in expr.replace('**','^').split('*'):
            if not k:continue
            if k[0]=='s':
                g,_,n=k[1:].partition('^')
                a[letters.index(g)]+=int(n or 1)
            else:c*=Q(k)
        return c,tuple(a)
    for n,func,t,factor in units():
        t=t.replace('.','').replace('(-1)','-1').replace('(-2)','-2')
        exp=[0]*len(letters)
        if n in ('lb','lb34','lc'):
            exp[letters.index('134')]-=1;exp[letters.index('234')]-=1
        if '('in t:
            pre,t=t.split('(')
            assert t.endswith(')')
            t=t[:-1]
        else:pre=''
        if 'sf'in pre:
            pre=pre.replace('sf*','')
            exp[letters.index('34')]-=1
            factor/=2
            extra=[(('13','24'),1),(('14','23'),-1)]
        else:extra=[((),1)]
        v,off=monomial(pre,exp)
        tag=mark(func)
        for word in re.split(r'(?<!\*)[+]|(?<!\*)(?=-)',t):
            if not word:continue
            coef,u=monomial(word.lstrip('-'),off)
            coef*=factor*v*(-1 if word.startswith('-')else 1)
            for idx,sign in extra:
                e=list(u)
                for i in idx:e[letters.index(i)]+=1
                terms[n][tag,tuple(e)]+=coef*sign
    return {n:{k:v for k,v in rows.items()if v}for n,rows in terms.items()}

def tree():
    from v4b_tree import rows
    local=defaultdict(lambda:defaultdict(Q))
    for i,den,n,pol in rows():
        if i==4:continue
        powers=[0]*len(letters)
        for j in den:
            mask=''.join(chr(49+k)for k in range(4)if j>>k&1)
            powers[letters.index(mask)]-=1
        target=('u','v','v','d')[i]
        for ex,v in pol.terms():
            a=list(powers)
            for k,j in enumerate(ex):a[k]+=int(j)
            local[target][('one',),tuple(a)]+=v*4**n
    return {n:{k:v for k,v in rows.items()if v}for n,rows in local.items()}

def labels():
    db=parse()
    db.update(tree())
    return db


# Use aa,bb+bx,cc+cx,dq,eq+ex,fq as intermediate coordinates.
# The gluon terms proportional to pv and LNF enter the final colors directly.
def weights():
    U=(1,0,0,0,0,0,0,0)
    E=[[Q(i==j)for i in range(8)]for j in range(8)]
    def c(*args):return tuple(Q(q)for q in list(args)+[0]*(8-len(args)))
    s=Q(1,32)
    one=('one',);Z=('z2',);l=('log','1234','34')
    for n,j,row in [
        ('la34',one,c(s)),('la',one,c(0,-s/2)),('lb34',one,c(0,-s)),('lc',one,c(0,s/2)),
        ('lb',one,c(0,0,s/2)),('ua14',one,c(0,s,s)),('ub14',one,c(0,0,s)),
        ('uc14',one,c(0,-s)),('uc12',one,c(0,0,0,s)),('ua12',one,c(0,0,0,0,-2*s)),
        ('ub12',one,c(0,0,0,0,-s)),('lnf',one,c(0,0,0,0,0,0,0,2*s)),
        ('u',one,c(Q(385,36),-Q(251,18),Q(13,4),0,0,0,-Q(46,9))),
        ('u',Z,c(-3,4,-1)),('v',one,c(Q(385,18),-Q(13,2),0,0,0,0,0,-Q(46,9))),
        ('v',Z,c(-6,2)),('d',one,c(0,0,0,Q(74,9),-Q(13,2),-Q(5,9))),
        ('d',Z,c(0,0,0,-2,2)),('d',l,c(0,0,0,-Q(1,3),-Q(3,2),Q(1,3))),
        ('wt',one,c(0,-Q(148,9),13,0,Q(10,9))),('wt',Z,c(0,4,-4)),
        ('wt',l,c(0,Q(2,3),3,0,-Q(2,3)))
    ]:
        a,b,d,e,f,g,x,y=row
        yield n,j,tuple(w/4 for w in (4*d,-2*b-4*d,a+b+d,-4*f+x,2*(e+f)+y,4*g))

@lru_cache(None)
def position(p):
    def move(x):return ''.join(sorted(p[int(i)-1]for i in x))
    return {k:move(k)for k in ('1','2','3','4')+letters}
def permute(t,p):
    typ,*z=t
    return (typ,*(position(p)[i]for i in z))
@lru_cache(None)
def orbit(t):
    K=defaultdict(list)
    for p in permutations('1234'):
        seq=[letters.index(position(p)[x])for x in letters]
        K[permute(t,p)].append(tuple(seq.index(j)for j in range(11)))
    return K
def compact(db):
    T=defaultdict(lambda:defaultdict(lambda:[Q(0)]*6))
    for n,j,ws in weights():
        active=[(k,v)for k,v in enumerate(ws)if v]
        for (label,e),q in db[n].items():
            assert label==('one',)or j==('one',)
            g=label if j==('one',)else j
            K=orbit(g)
            key=min(K)
            for p in K[key]:
                w=T[key][tuple(e[i]for i in p)]
                for k,v in active:w[k]+=v*q
    return {t:{e:w for e,w in r.items()if any(w)}for t,r in T.items()if any(any(w)for w in r.values())}

def entries(tab):
    for t,W in tab.items():
        for label,S in orbit(t).items():
            p=S[0]
            yield label,W,p
def create():
    D=labels()
    T=compact(D)
    print(len(T),sum(len(v)for v in T.values()),flush=True)
    stats=[]
    table=[]
    for t,A in T.items():
        stats.append((t,len(A),len(orbit(t))))
        table.append((t,[(e,[int(x*2304)for x in w])for e,w in A.items()]))
        assert all((x*2304).q==1 for w in A.values()for x in w)
    obj=dict(letters=letters,divisor=2304,tab=table)
    folder=root/'results'
    with gzip.GzipFile(str(folder/'v20virt_blocks.json.gz'),'w',mtime=0)as f:
        f.write(json.dumps(obj,separators=(',',':')).encode())
    (folder/'v20virt_blocks.json').write_text(json.dumps(dict(input={n:len(v)for n,v in D.items()},stats=stats),indent=1)+'\n',encoding='utf8')
    print(stats)
def read():
    with gzip.open(root/'results/v20virt_blocks.json.gz','rt',encoding='utf8')as f:t=json.load(f)
    assert list(letters)==t['letters']
    return {tuple(k):{tuple(e):tuple(Q(v,t['divisor'])for v in w)for e,w in r}for k,r in t['tab']}
if __name__=='__main__':create()
