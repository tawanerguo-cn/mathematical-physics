"""Disjoint coverage and Laurent sums for the q->4 cut.
The key of a unit is (I,negative_angle_indices,J); no inference from counts.
"""
from v20jetledger import read,results,series,classify,matching,json,s,defaultdict,Counter
from functools import lru_cache
colors=['FFF','FFA','FAA','FFf','FAf']
JOIN_COLORS=('FFF','FFA','FAA','FAf')
JOIN_HELP='Allowed q->4 joins: FFF, FFA, FAA, FAf. For FFf run v20jetledger.py. Fff and S have no q->4 tree rows.'
powers=tuple(range(-5,2))
def vec(q,order=None,epsilon=False):
    if isinstance(q,list):
        assert len(order)==len(q)
        q=dict(zip(order,q))
    t={int(i):s.sympify(y) for i,y in q.items()}
    assert not any(t[i]for i in set(t)-set(powers))
    return [s.expand(t.get(i,0)*(-1 if epsilon and i%2 else 1))for i in powers]
def addv(G):
    G=list(G)
    return [s.expand(sum(a[i]for a in G))for i in range(len(powers))]
def source(r):
    return tuple(r['I']),tuple(r.get('p',r.get('edges'))),tuple(r['J'])
@lru_cache(None)
def raw():
    B=defaultdict(Counter)
    for i,(I,J,P)in enumerate(series()):
        for c,n,X,D,p,q in P:
            k=tuple(I),tuple(j for j,a in enumerate(D)if a<0),tuple(J)
            if not I and c>=3:assert classify(D)[1]==0
            B[c][k]+=1
    assert sum(sum(c.values()) for c in B.values())==162425
    return B
class Join:
    def __init__(self,c):
        if c not in (0,1,2,4):raise ValueError(JOIN_HELP)
        self.c=c;self.color=colors[c]
        self.base=raw()[c].copy()
        self.todo=self.base.copy()
        self.parts={}
    def keep(self,name,units,b):
        K=list(units)
        assert name not in self.parts
        for k in K:
            assert k in self.todo,(name,k)
            del self.todo[k]
        self.parts[name]=dict(count=sum(self.base[k]for k in K),units=sorted(K),b=list(map(str,b)))
    def part(self,name,groups,b):
        self.keep(name,(k for k in self.base if k[0] in groups),b)
    def listed(self,name,L):
        L=[t for t in L if int(t.get('color',self.c))==self.c]
        for t in L:
            assert self.base[source(t)]==t['count'],(name,t)
        self.keep(name,map(source,L),addv(vec(t['b'])for t in L))
    def paired(self):
        for name,group in [('jetpair',[()]),('jetind',[(7,11)]),('jetmix',[(7,13)]),('jetdbl_all',[(7,11,15),(7,11,15,15)])]:
            P=read(name)
            if self.color in P['values']:
                V=vec(P['values'][self.color],P['powers'])
            else:
                assert name=='jetpair'and self.c>=3
                V=vec({})
            self.part(name,group,V)
        for name,group in [('jetone_answer',[(7,),(13,),(7,7),(13,13)]),
                           ('jettwin_answer',[(13,14)]),
                           ('jetsquare_answer',[(j,j)+(15,)*n for j in (7,13)for n in (1,2)])]:
            P=read(name)
            v=P['b']
            self.part(name,group,vec(v[str(self.c)]if type(v)==dict else v[self.c],P['powers']))
        self.part('endFAtwin',[(13,14,15),(13,14,15,15)],vec(read('endFAtwin')['epsilon'][self.color],epsilon=True))
    def certain(self):
        self.paired()
        c=self.c
        # The I=7 tree without W has a zero-slope face.  The continuation
        # contributes only on units already entered in jetone_answer.
        correction=read('jthirteen_contact')
        terms=[t for t in correction['rows'] if t['color']==c]
        assert all(source(t)in self.parts['jetone_answer']['units'] and self.base[source(t)]==t['count'] for t in terms)
        extras=addv(vec(t['b']) for t in terms)
        assert extras==vec(correction['values'][self.color],correction['powers'])
        self.keep('jthirteen_contact',[],extras)
        if c<3:
            for prefix in ('jfull','jthirteen','jseven'):
                label=prefix+'_'+self.color
                try:
                    out=read(label)
                except FileNotFoundError:
                    if prefix=='jseven':continue
                    raise
                self.listed(label,out['rows'])
            self.listed('jbeam_colors',[r for r in read('jbeam_colors')['rows']if r['col']==c])
            # Only the native (7,13) face. Descendants of (7,13,15,...) are
            # included with the parent reduction below.
            q=read('endFAmixW_'+str(c))['parts']['native']
            self.keep('endFAmixW_native',[],vec(q['b']))
            try:U=read('endFAall_'+str(c))
            except FileNotFoundError:U=None
            if U is not None:
                mask=[(7,13,15),(7,13,15,15)]
                assert 'r_face_W' in U['parts']
                assert U['color']==self.color and U['master_b1_known']
                assert U['records']==sum(v for k,v in self.base.items()if k[0]in mask)
                for n,(I,J,P) in enumerate(series()):
                    if tuple(I)in mask:
                        assert sum(1 for t in P if t[0]==c)==U['counts'][str(n)]['total']
                self.part('endFAall_'+str(c),mask,vec(U['b']))
        if c==4:
            P=read('jetF_cross')
            self.part('jetF_cross',[(15,),(15,15)],vec(P['b'],P['powers']))
            self.listed('jaf_matched',read('jaf_matched')['rows'])
            over=read('jetdbl_over_60_63')
            self.part('jetdbl_over_60_63',[(7,13,15),(7,13,15,15)],vec(over['b']))
            self.listed('jbeam_total',read('jbeam_total')['rows'])
            P=read('jetF13_af')
            T=[r for r in read('jetF13_partition')['rows']if r['owner']=='uvmaster']
            assert all(self.base[source(t)]==t['count']for t in T)
            assert sum(t['count']for t in T)==P['records']==2466
            self.keep('jetF13_af',map(source,T),vec(P['combined'][0]['b'],P['powers']))
        self.listed('jetF13_sum',read('jetF13_sum')['rows'])
        P=read('jtri_total')
        sub=[r for r in P['inputs']if r['col']==c]
        assert all(self.base[source(t)]==t['records']for t in sub)
        self.keep('jtri_total',map(source,sub),vec(P['total'][str(c)]['b'],P['powers']))
        for k in sorted(self.todo):
            I,p,J=k
            if not (I[0]==13 and 15 in I and p in ((0,3,4),(1,2,4))):continue
            idx,=[i for i,(U,V,W)in enumerate(series())if I==tuple(U)and J==tuple(V)]
            try:
                if J in ((5,),(6,)):
                    t=read(f'cycleeuler_{idx}_{c}')
                    if 'b' not in t:continue
                else:
                    t=read(f'cycle_{idx}_{c}')
                    t['b']=read(f'cycleface_{idx}_{c}')['corrected']
            except FileNotFoundError:continue
            assert k==source(t)and t['id']==idx
            self.listed('cycle_'+str(idx),[t])
    def record(self):
        count=sum(t['count']for t in self.parts.values())
        assert count+sum(self.todo.values())==sum(self.base.values())
        rr=addv(vec(t['b'],powers)for t in self.parts.values())
        d=dict(color=self.color,powers=powers,records=sum(self.base.values()),count=count,
               rows_left=sum(self.todo.values()),uncovered=sorted((*k,n)for k,n in self.todo.items()),
               b=list(map(str,rr)),parts=self.parts)
        if self.c in (0,1,2,4):
            name=self.color
            rv=vec(read('rvjet_audit')['K3q3_epsilon'][name],epsilon=True)
            if self.c==4:assert rv==vec(read('rvjet_exact_FAf')['K3q3_epsilon'],epsilon=True)
            target=vec(read('endface_contact')['colors'][name]['remaining_K3_Laurent_targets'],epsilon=True)
            delta=addv([target,[-v for v in rv],[-v for v in rr]])
            d['uncovered_b_required_through_b0']=list(map(str,delta[:-1]))
            d['rg_ok']=not self.todo and all(a==0 for a in delta[:-1])
            if d['rg_ok']:
                X=s.expand(-(rr[-1]+rv[-1]))
                m=matching(name,full_cut=X)
                d.update(X=str(X),V0=str(m['V0']),W=str(m['W']),J3q=str(m['J3q']),V0_decimal=str(s.N(m['V0'],50)))
        return d
def write(c):
    A=Join(c);A.certain()
    out=A.record()
    print(A.color,out['records'],out['count'],out['rows_left'],out.get('uncovered_b_required_through_b0'),flush=True)
    (results/f'v20jetjoin_{A.color}.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
    return out
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=JOIN_HELP)
    parser.add_argument('colors',nargs='*',default=['FAf'])
    args=parser.parse_args()
    if any(c not in JOIN_COLORS for c in args.colors):parser.error(JOIN_HELP)
    for color in args.colors:
        write(colors.index(color))
