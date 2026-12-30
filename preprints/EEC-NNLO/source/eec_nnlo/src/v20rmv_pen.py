"""Joint energy and transverse-ray form of the 11 pentagons. LP for checks, NLP by default."""
from v20penraw import *
from v20rmv_scalar import get,measure,Poly
from v20input import save_lines
from v20rhard import fullorder
from v20rvjet_rat import poch,b as b_rat
import os,gzip
from pathlib import Path
root=results
def produce(pent=True):
    tags=defaultdict(list);B=chain if pent else chain[:-1]
    for c,N,r,key,q in get(chains=[B]):tags[c].append((r,key,q))
    tab=Counter()
    for c,data in tags.items():
        for det in range(3):
            W=defaultdict(Poly)
            for r,key,q in data:
                if r:W[key]+=q
                else:
                    for h,v in measure(det,key,q):W[h]+=v
            for key,q in W.items():
                if not q:continue
                m,k,U,Z,d,nu,eta=key
                neg=tuple(i for i in range(3)if i!=det and m[i]<0)
                assert all(v>=0 for v in Z)
                zz=tuple(i for i,v in enumerate(Z)if v)
                tab[det,neg,bool(k),zz]+=1
                yield c,det,neg,zz,key,q
    print('masks',tab,flush=True)
def organize(pent=True):
    stash=defaultdict(list)
    for c,det,neg,zz,key,q in produce(pent):
        u=(det,neg,int(bool(key[1])),zz)
        stash[u].append((c,key,q))
    item='pen'if pent else'box';meta=[]
    for i,(u,T)in enumerate(sorted(stash.items())):
        name='v20rmv_'+item+'_%02d.jsonl.gz'%i
        save_lines(root/name,([c,key,[str(v)for v in q.coeffs()]]for c,key,q in T))
        meta.append(dict(id=i,file=name,det=u[0],neg=u[1],k=u[2],Z=u[3],counts=Counter(c for c,y,z in T)))
    (root/('v20rmv_'+item+'.json')).write_text(json.dumps(meta,indent=1)+'\n',encoding='utf8')
def inventory(item='pen'):
    return json.loads((root/('v20rmv_'+item+'.json')).read_text(encoding='utf8'))
def records(row,colors=None):
    with gzip.open(root/row['file'],'rt',encoding='utf8')as f:
        for l in f:
            c,key,q=json.loads(l)
            if colors and c not in colors:continue
            yield c,tuple(tuple(k)if isinstance(k,list)else k for k in key),Poly([Q(t)for t in q])
def adj(det):
    i,j=pairs[det];f=3-i-j
    a,b=(pairs.index(tuple(sorted((l,f))))for l in (i,j))
    return i,j,f,a,b

class Plan:
    def __init__(self,row,fix=2,style=0):
        det,neg,zz,has=row['det'],row['neg'],row['Z'],row['k']
        pent='_pen_'in row['file']
        ctx.cap=16
        g=ring().gens();unit=ring().constant(1)
        e=[v if i!=fix else unit for i,v in enumerate(g[:3])]
        self.det=det;self.ij=adj(det);self.pent=pent;self.has=has
        i,j,f,a,b=self.ij
        if style>=10:
            assert not has
            X,Y,R=e;U,V,l=g[3:6]
            x=X+U;y=Y;r=R+V;T=X+Y+R;S=x+y+r
            L=T+(1+l)*V
            self.ener=(x,y,r);core=(X,Y,R)
            H=1+l
            self.base=[(l,1),(H,-2)]
            self.alpha=(X,U,V,R);self.L=L
            self.scale=[l,H];self.style=style
            self.offset=6;self.s=unit
        else:
            u,v,c,s=g[3:7];s=s if has else unit-1
            x,y,r=e;S=x+y+r;J=1+s
            self.ener=(x,y,r);core=self.ener
            H=1+J*v+c*(1+J*u);L=S+J*v*(y+r)+c*J*u*r
            self.base=[(c,1),(J,1),(H,-2)]
            self.alpha=(unit,v,u,c);self.L=L
            self.scale=[c,H,J];self.style=style
            self.offset=7;self.s=s if has else unit
        self.S=S;self.ec=[S-q for q in self.ener]
        self.base+=[(t,2)for t in self.ener]+[(S,-8)]
        self.ts={};self.optional={}
        weights=[unit]*3 if style>=10 else [1+u,unit,1+v]
        angular=[]
        for t,(ii,jj)in enumerate(pairs):
            w=weights[t]
            if t in neg:
                z=g[self.offset+len(self.ts)]
                self.ts[t]=z
                if style%10==1:self.optional[t]=w;w=w*(1+z)
                else:w+=z
            angular.append(core[ii]*core[jj]*w)
        self.W=angular;self.pe=core
        P,T,F=angular[det],angular[a],angular[b]
        J=T+F;H=P*J+T*F
        self.base.extend([(J,-3),(H,2)])
        self.J=J;self.H=H
        conn={}
        for t,q in self.base:add(conn,t,Mat([[q]]))
        extras=[*self.ener,*self.alpha,*self.ts.values(),*self.optional.values(),self.s]
        if pent:extras.append(self.L)
        extras.extend(self.ec[l]for l in zz)
        extras.extend([T,F])
        for t in extras:add(conn,t,zero(1))
        self.conn=conn;self.K=Set(conn)
        self.active=tuple(sorted({j for k in conn for j in range(12)if deg(k)[j]}))
        self.cache={}
    def powers(self,key):
        m,k,W,Z,d,nu,eta=key
        l0,l1,l2,l3=nu
        i,j,f,a,b=self.ij
        g,p=max(0,-m[a]),max(0,-m[b]);n=d+g+p+k
        w=1+eta[0]if eta else 0
        H0=2*d-4-sum(nu)+w
        S0=-8-sum(W)+sum(Z)+w-2*(sum(m)-k-d)
        assert S0 in (-7,-6,-5)
        S=self.S;E=self.ener
        if self.style>=10:
            l,H=self.scale
            left=[(l,1-d+l2+l3),(H,H0),(E[0],-l0-l1),(E[2],-l2-l3),(E[1],1)]
            left.extend(zip(self.alpha,nu))
        else:
            c,H,J=self.scale
            left=[(c,1+l2+l3-d),(J,2+l1+l2-d-k),(H,H0),(self.alpha[1],l1),(self.alpha[2],l2)]
            left.extend((t,1)for t in E)
            if k:left.append((self.s,k-1))
        left.extend([(S,S0),(E[i],1),(E[j],1),(self.J,n-2),(self.H,1-n)])
        if w:left.append((self.L,-w))
        left.extend(zip(E,W));left.extend((t,-v)for t,v in zip(self.ec,Z)if v)
        for t0,(ii,jj)in enumerate(pairs):
            if m[t0]:left.extend([(E[ii],m[t0]),(E[jj],m[t0])])
            if t0 in self.ts:
                v=-m[t0];assert v>0
                left.extend([(self.ts[t0],v-1),(self.pe[ii],v),(self.pe[jj],v)])
                if t0 in self.optional:left.append((self.optional[t0],v))
        return n,g,p,left
    def vector(self,items):
        row=[0]*self.K.n
        for t,k in items:
            if not k:continue
            h=id(t)
            if h not in self.cache:
                c,v=self.K.product([(t,1)]);assert c==1
                self.cache[h]=(t,[(i,w)for i,w in enumerate(v)if w])
            for i,w in self.cache[h][1]:row[i]+=k*w
        return tuple(row)
    def make(self,entries):
        M=defaultdict(lambda:defaultdict(Rat))
        i,j,f,a,b=self.ij
        for c,key,q in entries:
            n,g,p,left=self.powers(key)
            m,k=key[:2]
            w=prod(factorial(x-1)for x in (g,p,k)if x)
            q=Rat(q.coeffs())/w
            t0=self.vector(left)
            for loss,ex,ey,v in angular_terms(m[a],m[b],n):
                t=self.vector([(self.W[b],ex),(self.W[a],ey),(self.J,-ex-ey-2*loss),(self.H,loss)])
                M[c][tuple(x+y for x,y in zip(t0,t))]+=q*v
        return {c:{k:v for k,v in t.items()if v}for c,t in M.items()}
    def scan(self,limit=18,maxroots=6,positive=True):
        polys=frozenset(t for t in self.conn if len(t)>1)
        return fullorder(polys,self.active,positive,limit,maxroots)


@lru_cache(None)
def gamma1(n):
    z=poch(n,-2)*b_rat
    return Rat(z.u.coeffs())/Rat(z.v.coeffs())
def terms(m):
    if m<=0:
        yield 0,0,0,1
        return
    for j in range(m+1):
        for a in range(m-j+1):
            yield j,a,2*(m-j)-a,comb(m,j)*comb(m-j,a)*2**a
@lru_cache(None)
def angular_terms(m,z,n):
    h=Rat([1,1]);M=defaultdict(Rat)
    for (u0,u1,u2,u3),(v0,v1,v2,v3)in product(terms(m),terms(z)):
        if (u1+v1)%2:continue
        a=(u1+v1)//2;q=u0+v0+a
        T=gamma1(n-1-q)*(u3*v3*(-1)**v1)*rise(h,q)*rise(Rat([Q(1,2)]),a)/rise(h,a)
        M[q,u2,v2]+=T
    return [(*k,v)for k,v in M.items()if v]
def scanfile(item='pen'):
    from v20rhard_scan import cacheclear
    ans=[]
    for row in inventory(item):
        C=[]
        for style in ((0,1)if row['k']else (10,11,0,1)):
            if not row['neg'] and style%10:continue
            for fix in range(3):
                A=Plan(row,fix,style)
                best,stats=A.scan()
                if best:C.append((best[:2],style,fix,best))
            cacheclear()
        ans.append(dict(id=row['id'],best=min(C)if C else None))
        print(row['id'],row['det'],row['neg'],row['k'],row['Z'],ans[-1]['best'],flush=True)
    (root/('v20rmv_'+item+'_scan.json')).write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    item=sys.argv[2]if len(sys.argv)>2 else'pen'
    if sys.argv[1]=='prepare':organize(item=='pen')
    if sys.argv[1]=='scan':scanfile(item)

