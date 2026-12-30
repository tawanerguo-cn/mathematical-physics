"""The (0,4,8,6,9) mixed central pentagon after resolving its two eikonal scales."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20backr3_eval import *

class Mixed(Plan):
    def __init__(self,neg):
        C=ring();o=C.constant(1);O=0*o
        z,r,t,w,a,c,f,p=C.gens()[:8];S=1+z
        self.mode=11;self.neg=neg
        var=(a,c,f,p)
        self.params=[(i,var[i])for i in neg]
        a,c,f,p=[v if i in neg else O for i,v in enumerate(var)]
        assert 2 not in neg
        B=1+w;T=1+t;J=1+w*T
        G=w*T+a+p
        H=w*t+B*(c+p)
        M=1+S*r*T
        self.extra=[r,t,w,J,B,T,1+r,M]
        self.G,self.H,self.B=G,H,B
        self.U=B*G+z*H+S*B
        self.P=S*G*H+z*B*G+H
        D={}
        for A,s in [(z,1),(S,-1),(self.U,-3),(self.P,2),*zip(self.extra,[1,1,0,0,0,-1,-2,0]),
                    *((q,0)for i,q in self.params)]:add(D,A,Mat([[s]]))
        self.conn=D;self.X=Set(D)
        self.var=(z,S,self.U,self.P,*self.extra,*(a for _,a in self.params))
        self.vectors=tuple(self.X.product([(a,1)])[1]for a in self.var)
        self.full=tuple(i for i in range(12)if any(deg(k)[i]for k in D))
        self.mpos={i:self.X.lookup.get(next((f for f in D if pp(f)==a),None))for i,a in enumerate(C.gens())}
        self.polys=frozenset(k for k in D if len(k)>1)
        self.powers=lru_cache(None)(self._powers)

    def _powers(self,e,j,m):
        z=ring().gens()[0];S=1+z
        a=self.B*(S*self.G+1)if e else S*self.H+z*self.B
        vals=[]
        for T,c in ((a**(m-j))*self.B**j).terms():
            C=[0]*self.X.n
            for i,d in enumerate(T):
                if d:C[self.mpos[i]]+=int(d)
            if e:C[self.mpos[0]]+=j
            vals.append((tuple(C),int(c)))
        return vals
def transform(k):
    c,n,z,s,(A,B,C,D,E,F,G,H),N,d,e,f,p=k
    V=(A,B,B+C+D+F+1,C+F+G+H+1,-B-C-F-G-1,D,E,F)
    return c,n,z,s,V,N,d,e,f,p

def label(neg):return ''.join(map(str,neg))or 'base'
def fname(neg):return results/'v20backr3_mixed'/f'{label(neg)}.jsonl.gz'
def produce():
    streams={}
    info=Counter()
    for k,v in data(11):
        c=k[0]
        idx=tuple(i for i,x in enumerate(k[-4:])if x<0)
        if idx not in streams:
            f=fname(idx);f.parent.mkdir(exist_ok=True)
            streams[idx]=gzip.open(f,'wt',encoding='utf8',compresslevel=2)
        streams[idx].write(json.dumps([*k,list(map(str,v.coeffs()))],separators=(',',':'))+'\n')
        info[idx,c]+=1
    for h in streams.values():h.close()
    print(info)
def records(neg,col):
    with gzip.open(fname(neg),'rt',encoding='utf8')as fp:
        for line in fp:
            if int(line[1])!=col:continue
            c,n,z,s,t,N,d,e,a,p,v=json.loads(line)
            yield transform((c,n,z,s,tuple(t),N,d,e,a,p)),P(list(map(Q,v)))
def mixpath(neg,c):return results/'v20backr3_mixed'/f'out_{label(neg)}_{c}.json'
def runmix(task,stop,verbose):
    ti=time.perf_counter()
    for neg,c in task:
        fp=mixpath(neg,c)
        if fp.exists()and read(fp)['stop']>=stop:continue
        A=Mixed(neg);T=A.table(records(neg,c))
        print(neg,c,sum(map(len,T.values())),round(time.perf_counter()-ti,1),round(usage()[1]),flush=True)
        out=solve(A,T,stop,show=verbose)
        terms=[[*k,str(sp.expand(p))]for k,p in sorted(out.items())if sp.expand(p)]
        write(fp,dict(neg=neg,c=c,stop=stop,terms=terms))
        print('done',neg,c,len(terms),round(time.perf_counter()-ti,1),round(usage()[1]),flush=True)
if __name__=='__main__':
    import os
    if sys.argv[1]=='split':produce()
    else:
        stop=int(os.environ.get('V20R3_STOP',0))
        task=[(tuple(map(int,s))if s!='base'else(),int(c))for arg in sys.argv[2:]for s,c in [arg.split('-')]]
        runmix(task,stop,sys.argv[1]=='debug')
