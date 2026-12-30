"""RR region m=3, z^(3b). Assemble only original supports, once each."""
from collections import Counter,defaultdict
from v20rjoin import res,hashlib,json,sp,exact,COLORS,projections,zero
from math import factorial

order=range(-7,1)
def load_capsule(stem,hashes):
    path=res/('v20'+stem+'.json')
    b=path.read_bytes()
    hashes[path.name]=hashlib.sha256(b).hexdigest()
    return json.loads(b)
def vector(row,powers=None):
    if powers is not None and isinstance(row,list):
        row=dict(zip(powers,row,strict=True))
    d={int(k):exact(v)for k,v in row.items()}
    assert all(not(v.free_symbols or v.has(sp.nan,sp.zoo)) for v in d.values()),d
    assert all(not v for k,v in d.items()if k not in order)
    return tuple(d.get(k,zero)for k in order)
def fmt(v):
    return {str(k):str(x)for k,x in zip(order,v,strict=True)if x}
def cnt(g):
    return Counter({int(k):v for k,v in g.items()})
def hist(rows):
    return sum((cnt(r['by_color'])for r in rows),Counter())
def assemble(strict=True):
    sha={}
    def read(name):return load_capsule(name,sha)
    def on_disk(name):return(res/('v20'+name+'.json')).is_file()
    owner=read('rfour_coverage')
    assert owner['power']==1 and owner['exact_inverse']==105
    src=defaultdict(Counter);known=defaultdict(Counter);ids=set()
    for i,I,J,p,c,name,n in owner['rows']:
        key=i,tuple(p),c
        assert key not in ids and n>0
        ids.add(key)
        if name=='cross':assert I in [[7,13,15],[7,13,15,15]]
        src[name][c]+=n
    assert all(src[k]==cnt(v)for k,v in owner['owners'].items())
    assert len(ids)==4615 and len(src)==11
    src['seven']+=src.pop('beam')
    expected=sum(src.values(),Counter())
    assert sum(expected.values())==1841364
    contributions=defaultdict(dict)
    def put(name,i,row,powers=None):
        i=int(i)
        v=vector(row,powers)
        assert name not in contributions[i],(name,i)
        assert src[name][i] or not any(v),(name,i,v)
        known[name][i]=src[name][i]
        contributions[i][name]=v
    a=read('rfone_answer')
    assert a['N']==1 and hist(a['input_groups'])==src['one']
    assert sum(a['records'].values())==sum(src['one'].values())
    for i,c in enumerate(COLORS):put('one',i,a['K_b'][c],a['powers'])
    a=read('rfsquare_N1_answer')
    assert a['N']==1 and hist(a['audit'].values())==src['square']
    for c,v in zip(a['colors'],a['b'],strict=True):put('square',COLORS.index(c),v,a['powers'])
    a=read('rfdbl_1_total')
    assert Counter({COLORS.index(k):q for k,q in a['counts'].items()})==src['dbl']
    for c,v in a['values'].items():put('dbl',COLORS.index(c),v,a['powers'])
    a=read('rfnative_1_native')
    assert a['N']==1 and a['tag']=='native' and a['I']==[7,13]
    assert Counter({int(i):v['count']for i,v in a['values'].items()})==src['native']
    for i,v in a['values'].items():
        assert v['color']==COLORS[int(i)]
        assert not any(vector(v.get('rho_pole',{})))
        put('native',i,v['b'])
    a=read('rfseven_all')
    assert a['N']==1 and a['source']=='native' and cnt(a['counts'])==src['seven']
    assert a['total_records']==395986
    for i,v in a['b'].items():
        assert a['colors'][i]==COLORS[int(i)]
        assert not any(vector(a['rho_minus1'][i]))
        put('seven',i,v)
    a=read('rftwin_1')
    assert a['N']==1 and not a['endpoint_residual'] and hist(a['audit'])==src['twin']
    for i,v in a['b'].items():
        put('twin',i,v,a['powers'])
        for l,x in enumerate(a['finite_log_z'][i]):
            assert sp.expand(exact(x)-exact(v[-1-l])*3**l/(16*factorial(l)))==0
    a=read('rffin_1')
    assert a['N']==1 and a['complete']and a['checked']and not a['missing']
    assert Counter(dict(enumerate(a['counts'])))==src['full']and list(COLORS)==a['colors']
    for i,v in enumerate(a['K']):put('full',i,v,a['powers'])
    a=read('rfthirteen_summary')
    assert a['N']==1
    t=a['tables']['native']
    assert Counter({int(i):v['rows']for i,v in t['by_color'].items()})==src['thirteen']
    for i,v in t['by_color'].items():
        assert COLORS[int(i)]==v['label']
        if v['known_rows']==v['rows']and v['known_units']==v['units']:
            put('thirteen',i,v['b'])
    if strict:assert t['complete']
    if on_disk('rfamix'):
        a=read('rfamix')
        assert a['N']==1 and a['complete']and a['I']==[[7,13,15],[7,13,15,15]]
        cross=a['values']
        assert {int(k)for k in cross}==set(src['cross'])
    else:
        assert not strict
        cross={str(i):read(f'rfamix_color{i}')for i in src['cross']if on_disk(f'rfamix_color{i}')}
    for i,v in cross.items():
        assert len(v['descendants'])==9
        parts=list(v['descendants'].values())+list(v['high'].values())
        assert vector(v['b'])==tuple(sp.expand(sum(a))for a in zip(*map(vector,parts)))
        put('cross',i,v['b'])
    if on_disk('rfcycle_answer'):
        a=read('rfcycle_answer')
        assert a['N']==1 and a['complete']and a['records']==18678
    else:
        assert not strict
        from v20rfcycle_join import merge
        a=merge(False)
    assert cnt(a['total_counts'])==src['cycles']
    for i,v in a['b'].items():
        if src['cycles'][int(i)]:assert a['counts'].get(i,a['counts'].get(int(i)))==src['cycles'][int(i)]
        put('cycles',i,v)
    obtained=sum(known.values(),Counter())
    missing={k:dict(v-known[k])for k,v in src.items()if v-known[k]}
    assert not (obtained-expected)
    if strict:assert not missing,missing
    K={};spectrum={};residual={}
    rv=read('rmv_11_sum')['terms']
    for i,c in enumerate(COLORS):
        if obtained[i]!=expected[i]:continue
        v=tuple(sp.expand(sum(a))for a in zip(*contributions[i].values()))
        K[c]=fmt(v)
        s=[sp.expand(q/16)for q in v]
        spectrum[c]=fmt(s)
        B=projections(0,c)[2]
        w=vector({t:x for cc,n,l,t,x in rv if cc==c and n==0 and not l})
        for k,x in zip(order,s,strict=True):
            if k>=-1:break
            diff=sp.expand(x+w[k+7]-B.get(k,(0,0))[1])
            if diff:residual.setdefault(c,{})[k]=str(diff)
    if strict:assert not residual,residual
    return dict(N=1,power=0,scope='m=3, RR only. Born spectrum = K/16. b=-epsilon. Excludes the exponential z^(3b).',
                records=sum(obtained.values()),complete=not missing and not residual,colors=list(COLORS),
                coverage=src,missing=missing,residual=residual,sha256=sha,K_b=K,spectrum_b=spectrum,
                components={COLORS[i]:{k:fmt(v)for k,v in g.items()}for i,g in contributions.items()})
if __name__=='__main__':
    import sys
    strict='--progress'not in sys.argv
    d=assemble(strict)
    print(d['records'],list(d['K_b']),d['missing'],d['residual'])
    if strict:(res/'v20rfjoin.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
