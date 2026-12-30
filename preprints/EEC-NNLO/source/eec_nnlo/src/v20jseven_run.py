"""Special charts and cached half-line periods. Each numerator is still reduced separately."""
import gc,sys,time
import v20jseven as s
import v20jseven_path as chart
import v20jseven_face as face
from v20treecalc import Q,pp,Set,deg,Stage,mzv,normalise,vectors,eye,zero,coefficients,ctx
from v20jthirteen_fast import fast as forward,compact2
from v20jseven_last import close
from v20jseven_terminal import tail
from v20jfull_compact import compact
from v20jseven_beta import collapse
from v20ray import columns

class Solver:
    def __init__(self,use_left=False):
        self.slots={}
        self.signature=None
        self.use_left=use_left
    def integral(self,D,E,order,extra=0,report=False):
        d=len(order)+extra;N=d+2
        Z=mzv(N);C=Z.base
        signature=order,d,tuple((f,int(m[0,0]))for f,m in sorted(D.items()))
        if self.signature!=signature:
            self.slots.clear();self.signature=signature
        A=vectors(E,N);drops=()
        start=time.monotonic()
        for i,j in enumerate(order):
            if not A:return {}
            if len(A)>400:A=compact(A,D,report)
            if len(A)>2000:A=compact2(A,D)
            if self.use_left and i==len(order)-2:
                from v20jseven_forward import bivariate
                if report:print('bivariate in',len(A),flush=True)
                A=bivariate(A,D,order[i:])
                if report:print('bivariate out',len(A),flush=True)
            if not A:return {}
            if len(A)*C.nrows()>400000:
                raise OverflowError(('intermediate basis size',j,len(A),C.nrows()))
            # Every further IBP multiplier is regular in b. Once all input
            # vectors start later, higher period weights cannot re-enter.
            while Z.N and not any(t[N-Z.N,h]for t in A.values()for h in range(t.ncols())):
                Z=mzv(Z.N-1);C=columns(C,range(Z.r))
            k=Set(D).lookup.get(chart.fkey(chart.ring().gens()[j]))
            drop=k is None or all(u[k]>=0 for u in A)
            drops+=(drop,Z.N)
            if drops in self.slots:
                L,D,C=self.slots[drops]
            else:
                L=Stage(D,order[i:])
                special=any(c!=1 for group in L.flags for a,c in group)
                if special:
                    assert i==len(order)-1
                    h=tail(A,L,report)
                    m=next((i for i,r in enumerate(h.tolist())if any(r)),N+1)
                    if m>N:return {}
                    if N-m>6:raise NotImplementedError(('alternating weight',N-m))
                    return normalise(close(L,C,Z,h,N-m,report),d)
                D,C=L.advance(C,Z,drop)
                self.slots[drops]=L,D,C
            if report:print('stage',j,L.n,L.s,len(A),round(time.monotonic()-start,2),flush=True)
            if self.use_left and len(L.order)>1:
                from v20jseven_forward import fast
                A=fast(A,L,report)
            else:A=forward(A,L,report)
        assert all(not n or len(f)==1 for key in A for n,f in zip(key,Set(D).keys))
        vec=sum(A.values(),zero(N+1,C.nrows()))
        assert all(not n for i in range(N-Z.N)for n in vec.tolist()[i])
        return normalise(coefficients(vec,C,Z,N),d)

    def one(self,k,c,v,kind=None,report=False,choice=0):
        if kind is None:kind='fraction' if 4 in k[1] and len(k[1])==2 else 'star'
        if kind=='beta':
            D,E,var=collapse(k,c)
            choices=chart.paths(D,var)
            if not choices:raise NotImplementedError(('no paths',k,kind))
            last,order,n=choices[choice]
            D,E,var=collapse(k,c,order)
            assert all(u.prec>len(order)+3 for u in E.values())
        else:
            D,E,var=chart.geometry(k,c,v,kind)
            choices=chart.paths(D,var)
            if kind.startswith('ratio.'):
                b=int(kind.split('.')[-1])
                choices=[p for p in choices if b in p[1]]
            if not choices:raise NotImplementedError(('no paths',k,kind))
            last,order,n=choices[choice]
            if E is None:
                E=Set(D).input(*k,order,c,scale=kind=='scaled')
            else:assert all(u.prec>len(order)+2 for u in E.values())
        audit=chart.check(D,E,order);correction={}
        q=s.base(k,c,v);q.update(method=kind,order=order,last=last,audit=audit)
        if audit['bad']:
            assert len(audit['bad'])==1
            ray=audit['bad'][0][0]
            if ray==[-int(i==4)for i in order]:
                res=face.residue(D,E,var,report,int(kind=='beta'))
            elif kind in ('star','fraction'):
                res,correction=face.match(D,E,var,order,audit,report)
            else:raise NotImplementedError(('multiscale',k,c,audit['bad']))
            q['u_face']=res
            if not res['zero']:raise ArithmeticError(('nonzero residue',res))
        if report:print('working',kind,order,len(E),audit,flush=True)
        V=self.integral(D,E,order,int(kind=='beta'),report)
        for j,w in correction.items():
            if j<=1:V[j]=V.get(j,0)+w
        return s.result(q,V)

    def nested(self,k,c,v,report=False):
        """1/(A*B)=(1/A-1/B)/x_i, where B-A is the energy of leg i."""
        I,p,J=k
        a,b=J;r=a^b
        assert a&b==a and r.bit_count()==1
        leg=r.bit_length()-1
        rows=[(d,tuple(t-int(i==leg)for i,t in enumerate(x)),f,w,j)for d,x,f,w,j in v]
        out=s.base(k,c,v);methods=[];S={}
        for j,sign in ((a,1),(b,-1)):
            kind='fraction' if 4 in p else 'star'
            w=self.one((I,p,(j,)),c,rows,kind,report)
            methods.append({h:y for h,y in w.items()if h not in ('color','I','edges','count','id')})
            for n,g in w['b'].items():S[int(n)]=S.get(int(n),0)+sign*s.sy.sympify(g)
        out.update(method='nested',leg=leg,parts=methods,
                   audit=dict(rays=sum(u['audit']['rays']for u in methods),
                              bad=[t for u in methods for t in u['audit']['bad']]))
        return s.result(out,S)

    def solve(self,k,c,v):
        if 4 not in k[1]:
            methods=['raw','star','shift','scaled'] if len(k[1])<=1 else ['star','shift','raw','scaled']
            if k[1]==(0,1) and k[2]==(9,13):methods=['shift','star','scaled']
            if len(k[1])==2 and k[1]in ((0,1),(1,2)):
                from v20jseven_order import projected
                viable=[]
                for m in ['star','shift']:
                    D,E,var=chart.geometry(k,c,v,m)
                    for (cost,order,z),axes in projected(D,var):
                        if cost<=180:viable.append((cost,'ratio.%s.%d.%d'%(m,*axes)))
                if len(k[2])==2:methods.insert(0,'nested')
                methods=[name for score,name in sorted(viable)[:2]]+methods
        elif len(k[1])==1:methods=['reverse','star','squeeze','beta']
        else:methods=['fraction','squeeze']
        for method in methods:
            try:
                if method=='nested':return self.nested(k,c,v,'--verbose'in sys.argv)
                return self.one(k,c,v,method,'--verbose'in sys.argv)
            except (NotImplementedError,ValueError,IndexError,ArithmeticError,AssertionError,KeyError)as err:
                print('failed',k,c,method,type(err).__name__,str(err)[:180],flush=True)
        return None

if __name__=='__main__':
    worker=Solver(use_left='--left'in sys.argv)
    s.run(worker.solve,only=lambda k,c:('--no4'not in sys.argv or 4 not in k[1])and('--just4'not in sys.argv or 4 in k[1])
            and('--easy'not in sys.argv or len(k[1])<=1)and('--double'not in sys.argv or len(k[1])==2))

