"""Find simultaneous adjacent decompositions of weight at most six, when available."""
from v20rfseven_guard import install
if __name__=='__main__':install(800)
from v20rhardall import *
from itertools import product,chain
from math import comb,factorial,prod
from flint import fmpq as Q,fmpq_poly as Poly,fmpq_series as Rat
boundfile=results/'v20rhardall_bound.json'
def sharp(ext,matches=()):
    k=ext.count(3);singles,_,_=E.group(ext)
    def cost(bit):
        h=sum(ext.count(v)for v in singles if (v&3)==bit)
        u=sum(ext.count(i)+ext.count(j)-1 for i,j in matches if (i^j)==bit)
        return int(h+u>=3-k)
    return cost(1)+cost(2)
def end_ext(e,matches,chosen):
    keys=set(chain(*matches))
    return tuple(sorted([t for t in e if t not in keys]+list(chosen)))
class Paired(E.Ordinary):
    def __init__(self,e,matches,chosen,g):
        self.pairs=matches;self.chosen=chosen
        assert len(set(chain(*matches)))==2*len(matches)
        for (i,j),u in zip(matches,chosen):
            assert i<j and (i^j)in(1,2) and u in(i,j) and (i&28).bit_count()>=2
        super().__init__(end_ext(e,matches,chosen),g)
        self.original=Counter(e);self.old=sorted(set(e))
        extra=[sum(self.C['r'][i]for i in E.vset(z))for z in chosen]
        for v in extra:
            for f,n in E.facts(v):self.D.setdefault(f,E.zero(1))
        self.K=Set(self.D)
        self.unit={i:self.K.product([(p,1)])for i,p in enumerate([*self.forms,*self.g[:2],*self.axes.values()])}
        self.sums=[self.K.product([(v,1)])for v in extra]
    def collect(self,T):
        # For each pair (i,j) put u_i=z-t and u_j=t, then combine equal
        # powers before the Schwinger integrations. This avoids artificial Gamma poles.
        A=defaultdict(Poly)
        fixed=set(self.old)-set(chain(*self.pairs))
        for (powers,v),c in T.items():
            ex=dict(zip(self.old,v[2:]))
            def edge(i,j):
                h=self.original[i]+ex[i]-1;r=self.original[j]+ex[j]-1
                return [(h-u,r+u,(-1)**u*comb(h,u))for u in range(h+1)]
            for terms in product(*(edge(i,j)for i,j in self.pairs)):
                d=dict(zip(self.chosen,terms))
                z=v[:2]+tuple(ex[m]if m in fixed else d[m][0]for m in self.masks)
                A[powers,z,tuple(t[1]for t in terms)]+=c*prod(t[2]for t in terms)
        return {k:v for k,v in A.items()if v}
    def expression(self,T):
        G=defaultdict(Rat);s=0
        for ((a,b,d),v,degs),p in self.collect(T).items():
            extra=[sum(self.count[i]+v[2+self.masks.index(i)]for i in self.s if i&3==z)for z in (1,2)]
            choices=[range(h+1)if t==pair[1]else (0,)for h,t,pair in zip(degs,self.chosen,self.pairs)]
            for shifts in product(*choices):
                U=[0,0];coef=Q(1);shape=list(v);sum_units=[]
                for z,h,l,u,(i,j)in zip(self.sums,degs,shifts,self.chosen,self.pairs):
                    delta=h+1-l;U[(i^j)-1]+=delta
                    sum_units.append((z,-delta))
                    coef*=Q((-1 if u==j else 1)*factorial(h),factorial(l))
                    shape[2+self.masks.index(u)]+=l
                key,c,den,pole=self.weight(tuple(shape),a,b,d)
                for m,t,l in zip(extra,(a,b),U):
                    for j in range(m+1,m+l+1):
                        if j==t:c/=2;pole+=1
                        else:den*=Poly([t-j,2])
                assert pole<=2
                s=max(s,pole)
                for unit,r in sum_units+[(self.unit[1],U[0]),(self.unit[2],U[1])]:
                    if r:
                        q,key=E.mul((Q(1),key),E.power(unit,r));c*=q
                G[key]+=Rat([0]*(2-pole)+(p*(c*coef)).coeffs())/Rat(den.coeffs())
        return {k:Poly(v.coeffs()[2-s:]) for k,v in G.items()if v},s
def choose(ext,limit=6):
    e=tuple(i for i in ext if i!=3)
    s,p,h=E.group(e);d=2+len(h)+len(p)+any((i&3)==3 for i in s)
    candidates=tuple((i,j)for i,j in combinations(p+h,2)if (i^j)in (1,2))
    for r in range(max(1,d-limit),len(p+h)//2+1):
        for matches in combinations(candidates,r):
            bound=sharp(ext,matches)
            if d-r+bound>limit or len(set(chain(*matches)))!=2*r:continue
            branches=[]
            for chosen in product(*matches):
                e1=end_ext(e,matches,chosen)
                for g in (4,3,2):
                    o=E.Ordinary(e1,g)
                    extra=[sum(o.C['r'][i]for i in E.vset(z))for z in chosen]
                    path,_=E.fullorder(E.getset([*o.forms,*extra]),o.active,True,20,8)
                    if path and not path[0]:
                        branches.append(dict(method='paired',gauge=g,order=path[3],pairs=matches,chosen=chosen))
                        break
                else:break
            if len(branches)==2**r:return branches
def collect_bound():
    P=json.loads(certificate.read_text(encoding='utf8'))
    out={};miss=[];charts=P['charts']
    for row in P['groups']:
        e=row['masks'];branch=row['branches']
        cap=max(len(br['order'])+(sharp(e)if br['method']=='ordinary'else br['gamma_poles_max'])for br in branch)
        if cap<=6:
            if branch[0]['method']=='ordinary':
                assert not sharp(e)
                branch[0]['gamma_poles_max']=0
                branch[0]['finite_weight_max']=len(branch[0]['order'])
            continue
        a=choose(e)
        if a is None:miss.append(row['id'])
        else:
            for b in a:
                g=geometry(tuple(i for i in e if i!=3),b)
                num=len(charts);charts.append(g)
                s=sharp(e,b['pairs'])
                b.update(chart=num,gamma_poles_max=s,finite_weight_max=len(b['order'])+s)
            row['branches']=a
            out[row['id']]=a
        if (len(out)+len(miss))%15==0:print(len(out),len(miss),miss,flush=True);clear()
    print('planned',len(out),'missing',miss,flush=True)
    assert not miss
    used=sorted(set(b['chart']for r in P['groups']for b in r['branches']))
    P['charts']=[charts[j]for j in used];charts=P['charts']
    for r in P['groups']:
        for b in r['branches']:
            b['chart']=used.index(b['chart'])
            assert b['finite_weight_max']<=6
    P['base_sha256']=digest(certificate)
    P['replaced']=sorted(out);P['summary']=[]
    for keys in ((0,1,2),(0,),(1,2),(1,),(2,)):
        W=[r for r in P['groups']if r['k']in keys]
        B=[b for r in W for b in r['branches']]
        P['summary'].append(dict(k=keys,groups=len(W),records=sum(r['records']for r in W),
            methods=Counter(r['branches'][0]['method']for r in W),branches=len(B),
            charts=len(set(b['chart']for b in B)),axes=sum(len(charts[b['chart']]['zero_mass_axes'])for b in B),
            rays=sum(len(charts[b['chart']]['ray_slopes'])for b in B),
            finite_weights=Counter(max(b['finite_weight_max']for b in r['branches'])for r in W)))
    write(boundfile,P)
    print(P['summary'],digest(boundfile))
if __name__=='__main__':collect_bound()
