"""Read-only checkpoint audit and exact colour-identity guards for v20.
The command writes only its own results/v20casecheck.json report.
"""
from pathlib import Path
import json,re,gzip,zlib,hashlib,collections
from fractions import Fraction as Q
from functools import lru_cache
ROOT=Path(__file__).resolve().parents[1]
RES=ROOT/'results'
BUILD=ROOT/'build'
COLORS=('FFF','FFA','FAA','FFf','FAf','Fff','S')

def require_color(label,expected,source):
    """Require a case-sensitive label or its zero-based global row index."""
    def normalize(value):
        if type(value)is int and 0<=value<len(COLORS):return COLORS[value]
        if type(value)is str and value in COLORS:return value
        if type(value)is str and value in tuple(map(str,range(len(COLORS)))):return COLORS[int(value)]
        raise ValueError(f'{source}: unrecognized v20 colour {value!r}')
    if normalize(label)!=normalize(expected):
        raise ValueError(f'{source}: expected colour {expected!r}, found {label!r}')

def jread(name):
    return json.loads((RES/('v20'+name+'.json')).read_text(encoding='utf8'))
def digest(b):return hashlib.sha256(b).hexdigest()
def inventory():
    """Look for literal casing conflicts and mismatched gzip original names.
    Limit JSON tree comparisons to small tables, irrespective of files' names.
    """
    encountered=collections.defaultdict(set);case_lit=collections.defaultdict(set)
    headers=[];seen=collections.Counter();counts=collections.Counter()
    token=re.compile(r'(?<![A-Za-z0-9_])v20[A-Za-z0-9_]+(?:\.(?:json|py|gz|npz|bin|dll|txt|csv))?')
    tags=collections.Counter();mismatch=[];dups=[];keys=collections.Counter()
    def repeated(x):
        if isinstance(x,dict):return any(map(repeated,x.values()))
        if isinstance(x,(list,tuple)):return any(map(repeated,x))
        if isinstance(x,(float,int)):return x!=0
        if isinstance(x,str):
            try:return Q(x)!=0
            except ValueError:return any(s in x for s in ('pi','zeta','log('))
        return False
    def visit(item,path):
        if isinstance(item,list):
            for v in item:
                if type(v) in (list,dict):visit(v,path)
        if not isinstance(item,dict):return
        if ('FFF'in item or 'FFf'in item)and len({'FFF','FFf','Fff'}&item.keys())>1:
            keys['multicolor_objects']+=1
            for a,b in [('FFF','FFf'),('FFF','Fff'),('FFf','Fff')]:
                if a in item and b in item:
                    keys['compared_pairs']+=1
                    u=item[a]
                    if isinstance(u,(list,dict)) and u==item[b] and repeated(u):
                        dups.append((path,a,b))
        for v in item.values():
            if type(v)in (list,dict):visit(v,path)
    for d in ('src','tests','derivations','results','build','data'):
        for base in sorted((ROOT/d).glob('v20*')):
            entries=[base]if base.is_file()else sorted(base.rglob('*'))
            for p in entries:
                if not p.is_file()or p.stem=='v20casecheck' or '__pycache__'in p.parts:continue
                rel=p.relative_to(ROOT).as_posix()
                seen[d]+=1
                encountered[rel.casefold()].add(rel)
                if d in ('src','tests','derivations')and p.suffix in ('.py','.cpp','.hpp','.md','.f90','.ps1'):
                    s=p.read_text(encoding='utf-8-sig')
                    for k in token.findall(s):case_lit[k.casefold()].add(k)
                    counts['literal_sources']+=1
                    if d=='src'and p.name.startswith('v20r'):counts['r_sources']+=1
                    continue
                if p.suffix=='.gz':
                    counts['gzip']+=1
                    with p.open('rb')as f:t=f.read(2048)
                    if len(t)<10 or t[:2]!=b'\x1f\x8b':continue
                    if t[3]&8:
                        i=10
                        if t[3]&4:i+=2+int.from_bytes(t[10:12],'little')
                        name=t[i:].split(b'\0',1)[0].decode('latin1')
                        counts['gzip_with_name']+=1
                        if p.stem!=name and p.stem.casefold()==name.casefold():
                            headers.append([rel,name])
                if not (d in ('build','results','data')and p.suffix in ('.json','.gz')):continue
                m=re.search(r'FFF|FFf|Fff|FF_nf|F_nf2',p.name)
                if m:
                    c={'FF_nf':'FFf','F_nf2':'Fff'}.get(m[0],m[0])
                    tags[c]+=1
                    with (gzip.open(p,'rb')if p.suffix=='.gz'else p.open('rb'))as f:
                        raw=f.read(1024)
                    found=set(re.findall(r'(?<![A-Za-z])(FFF|FFf|Fff)(?![A-Za-z])',raw.decode('utf8','ignore')))
                    if found:
                        counts['label_in_prefix']+=1
                        if c not in found:mismatch.append([rel,c,sorted(found)])
                if p.suffix=='.json' and d=='results':
                    if p.stat().st_size>1<<20:
                        counts['large_json_skipped']+=1
                    else:
                        b=p.read_bytes();counts['small_json']+=1
                        if sum(w in b for w in (b'"FFF"',b'"FFf"',b'"Fff"'))>=2:
                            try:visit(json.loads(b),rel)
                            except (UnicodeDecodeError,json.JSONDecodeError)as e:
                                mismatch.append([rel,'decode error',str(e)])
    return dict(files=dict(seen),counts=dict(counts),color_named=dict(tags),prefix_mismatch=mismatch,
                actual_duplicate_paths=[sorted(x)for x in encountered.values()if len(x)>1],
                literal_case_variants=[sorted(x)for x in case_lit.values()if len(x)>1],
                gzip_header_conflicts=headers,comparison=dict(keys),
                repeated_nonzero_arrays=[[*k,v]for k,v in collections.Counter(dups).items()])

def legacy_tri():
    root=BUILD/'v20r11tri'
    conflicts=[]
    for i in range(3):
        old=root/f'FFF_{i}.gz'
        if not old.exists():continue
        q=zlib.decompressobj(31);b=old.read_bytes();t=q.decompress(b)
        assert q.eof
        info=dict(path=old.name,name_in_gz=b[10:].split(b'\0',1)[0].decode('latin1'),
                  member_rows=t.count(b'\n'),member_sha256=digest(t),trailing_bytes=len(q.unused_data),file_sha256=digest(b))
        for key in ('0_FFF','3_FFf'):
            p=root/f'{key}_{i}.gz'
            if p.exists():
                w=gzip.decompress(p.read_bytes())
                info[key]=dict(rows=w.count(b'\n'),same_member=t==w,sha256=digest(w))
        conflicts.append(info)
    return conflicts
def repaired_tri():
    from v20r11tri import oriented,label,COLORS as palette
    root=BUILD/'v20r11tri'
    if not (root/'input.gz').exists():return {'status':'no build input'}
    names=[f'{label(c)}_{j}'for c in palette for j in range(3)]
    assert len(set(map(str.casefold,names)))==18
    if not all((root/(s+'.gz')).exists()for s in names):return {'status':'incomplete build split'}
    signatures={name:hashlib.sha256()for name in names}
    nr=0
    with gzip.open(root/'input.gz','rt',encoding='utf8')as f:
        for line in f:
            c,M,j,m,Y,Z,d,nu,eta,p=json.loads(line)
            for det,z in oriented(j,m,Y,Z):
                row=json.dumps([M,d,nu,eta,z,p])+'\n'
                signatures[f'{label(c)}_{det}'].update(row.encode());nr+=1
    for name in names:
        b=gzip.decompress((root/(name+'.gz')).read_bytes()).replace(b'\r\n',b'\n')
        assert digest(b)==signatures[name].hexdigest(),name
    n=0
    arc=RES/'v20r11tri_rows.json.gz'
    if arc.exists():
        a=json.loads(gzip.decompress(arc.read_bytes()))
        assert a['counts']==json.loads((root/'counts.json').read_text(encoding='utf8'))
        for c,j,v in a['rows']:
            p=root/f'reduced_{label(c)}_{j}.json'
            if p.exists():
                assert json.loads(p.read_text(encoding='utf8'))==v,(c,j)
                n+=1
    return dict(keys=len(names),oriented_rows=nr,reduced_tables_compared=n)

def labelled_receipts():
    """Check the signed projection receipts without any phase-space calculation."""
    import sympy as sy
    from v20closed import cuts
    from v20jetline import checkpoint_path,checkpoint_rows
    from v20jetjoin import Join
    from v20jetdbl_exact import full
    rv=jread('rvjet_audit');closed=jread('closed')
    assert not rv['missing_families'] and rv['required_count']==rv['covered_count']
    r=closed['colors']
    assert set(r)==set(COLORS)
    assert len({checkpoint_path(7,c).name.casefold()for c in range(7)})==7
    p=checkpoint_path(7,3)
    assert p.name=='v20jetline_7_FFf.json'
    q=checkpoint_rows(p,7,3);h=jread('jetledger_FFf')
    assert sum(t['count']for t in q)==h['by_part']['mixed7']==1324
    for j,c in enumerate(COLORS):
        for tag in [c,j,str(j)]:require_color(tag,c,'self-test')
    rejected=[]
    for label,fn,args in [('FFF on FFf',checkpoint_rows,(p,7,0)),('Fff on FFf',checkpoint_rows,(p,7,5)),
                          ('wrong mask',checkpoint_rows,(p,13,3)),('join FFf',Join,(3,)),('double FFf',full,(3,))]:
        try:
            # A regression must not run a production computation.
            from unittest.mock import patch
            with patch('v20jetdbl_exact.read',side_effect=AssertionError('unsupported column reached source')), \
                 patch('v20jetjoin.raw',side_effect=AssertionError('unsupported colour reached source')):
                fn(*args)
        except ValueError:rejected.append(label)
        else:raise ValueError(f'Accepted {label}')
    def eq(x,y):
        if sy.expand(sy.sympify(x)-sy.sympify(y))!=0:raise AssertionError((x,y))
    counts={}
    for c in COLORS:
        rr,loop,n=cuts(c,rv)
        row=r[c]
        assert n==row['tree_records'] and rv['covered_count'].get(c,0)==row['loop_families']
        for i in range(-5,2):
            for k,v in [('K3q4_epsilon',rr[i]),('K3q3_epsilon',loop[i]),('K3q34_epsilon',rr[i]+loop[i])]:
                eq(row[k][str(i)],v)
        eq(row['X'],rr[1]+loop[1])
        counts[c]=dict(tree=n,loop=row['loop_families'])
        if c in ('FFF','FFA','FAA','FAf'):
            slot=COLORS.index(c)
            u=jread('jetjoin_'+c)
            require_color(u['color'],c,'join')
            for tag in ('','_reverse'):
                t=jread('jetdbl_'+c+tag)
                assert t['terms']
                for v in t['terms']:require_color(v['c'],c,'jetdbl')
                assert sum(v['records']for v in t['terms'])+t['omitted']==jread('jetdbl_all')['records'][c]
            for key in ('jfull','jthirteen','jseven'):
                if slot>=3:continue
                name=key+'_'+c
                a=jread(name)
                for v in a['rows']:
                    if 'color'in v:require_color(v['color'],c,name)
                assert sum(v['count']for v in a['rows'])==u['parts'][name]['count']
        if c=='FFf':
            assert n==sum(h['by_part'].values())
            for i,k in enumerate(h['powers']):
                eq(rr[k],sum(sy.sympify(v[i])for v in h['epsilon'].values()))
    families=set();groups=[]
    for name in ('jrplain','jrrot','jreik','rvjet_box','jpent_all48'):
        u=jread(name);groups.append(u['A3_RV_b'])
        assert len(u['families'])==rv['source_count']['v20'+name]
        for c,I,J in u['families']:
            assert c in COLORS[:3] and (c,tuple(I),tuple(J)) not in families
            families.add((c,tuple(I),tuple(J)))
    for c in COLORS[:3]:
        assert sum(x[0]==c for x in families)==rv['covered_count'][c]
        for k in range(-5,2):
            v=sum(sy.sympify(g.get(c,{}).get(str(k),'0'))for g in groups)
            eq(rv['A3_RV_b'][c].get(str(k),'0'),v)
    return dict(counts=counts,columns=7*7*3,primary_RV_families=len(families),mixed7=1324,
                rejected=rejected,tree=sum(q['tree']for q in counts.values()),
                loop=sum(q['loop']for q in counts.values()))

def low():
    from v20r11low_eik import path
    a=jread('r11low_input');out={}
    for lp in (False,True):
        h='lp'if lp else'nl'
        t=jread('r11low_lp_sum'if lp else'r11low_sum')
        chains={''.join(map(str,N)):tuple(N)for N in a['chains']}
        expected={(n,c)for n,c,r,_ in a['scalar']if not lp or not r}
        names={(c,n,j):path(chains[n],j,c,lp)for n,c in expected for j in range(3)}
        assert len({p.name.casefold()for p in names.values()})==len(names)
        aliases=collections.defaultdict(list)
        for c,n,j in names:aliases[n,j,c.casefold()].append(c)
        alike=0;groups=0;inputs=0
        for (n,j,_),colors in aliases.items():
            if len(colors)<=1:continue
            groups+=1
            sig=[digest(names[c,n,j].read_bytes())for c in colors if names[c,n,j].exists()]
            alike+=len(sig)-len(set(sig));inputs+=len(sig)
        byN={(c,tuple(M))for c,M,v in t['by_N']}
        assert {(c,chains[n])for n,c in expected}==byN
        receipt={}
        for c,N,j,val in jread('r11low_'+h+'_bub'):
            N=tuple(N);receipt[c,N,j,0]=val
            p=names[c,''.join(map(str,N)),j]
            if p.exists():assert val==json.loads(p.read_text(encoding='utf8'))
        for j in range(3):
            for v in (11,15):
                for c,N,val in jread(f'r11low_{h}_{j}_{v}'):receipt[c,tuple(N),j,v]=val
        assert len(receipt)==t['rows']
        assert {(c,N,j,v)for c,N in byN for j in range(3)for v in
            ([0]if 7 in N else [i for i in N if i>7]or[11])}==receipt.keys()
        out[h]=dict(keys=len(names),present=sum(p.exists()for p in names.values()),groups=len(expected),
           former_alias_groups=groups,former_alias_slots=inputs,duplicate_contents=alike,
           receipt_rows=t['rows'],terms=len(t['terms']),checks=len(t.get('LP_checks',[])))
    return out
def aggregates():
    import sympy as s
    out={}
    @lru_cache(None)
    def parse(t):return s.sympify(t)
    for name in ('r11box_lp','r11box_sum','r11low_sum','r11low_lp_sum','r11tri_sum'):
        a=jread(name)
        b=collections.defaultdict(int)
        keys=set()
        if 'charts'in a:
            for c,j,m,x in a['charts']:
                b[c,m]+=parse(x)
                assert (c,j,m)not in keys;keys.add((c,j,m))
        else:
            for c,*key,t in a.get('components',a.get('by_N')):
                label=json.dumps((c,key))
                assert label not in keys;keys.add(label)
                for k,x in t.items():b[c,int(k)]+=parse(x)
        target={(c,m):parse(v)for c,n,j,m,v in a['terms']}
        assert len(target)==len(a['terms'])
        for k in b.keys()|target.keys():assert s.expand(b[k]-target.get(k,0))==0,(name,k)
        out[name]=dict(unique_components=len(keys),nonzero_terms=len(target))
    a=jread('rfone_answer')
    assert tuple(a['colors'])==COLORS
    for i,c in enumerate(COLORS):
        for j,x in enumerate(a['b'][c]):
            assert not s.expand(sum(parse(v.get(str(i),['0']*6)[j])for v in a['source_by_sector'].values())-parse(x))
    out['rfone_answer']=dict(entries=42)
    return out

def numeric():
    from decimal import Decimal as D,localcontext
    import math
    jobs=collections.Counter();mismatch=[]
    for p in sorted(RES.glob('v20rv*/*.json')):
        a=json.loads(p.read_text(encoding='utf8'))
        r=re.search(r'(?:^|_)n(\d+)_r([^_]+)_N(\d+)(?:_M(\d+)_t(\d+))?_j(\d+)\.json$',p.name)
        if not r:continue
        n,t,N,M,u,j=r.groups()
        job=[int(n),t,int(N)]
        if M:job.extend([int(M),int(u)])
        if p.parent.name=='v20rvjet_points':job=job[:2]+job[3:]+job[2:3]
        job.append(int(j))
        real=a['job']if'job'in a else a['config']if'config'in a else [a[h]for h in ('n','r','N','j')]
        if list(map(str,job))!=list(map(str,real)):mismatch.append([p.as_posix(),job,real])
        jobs[p.parent.name]+=1
    r=jread('rrsum')
    w=(Q(64,27),Q(16,3),Q(12),Q(40,9),Q(10),Q(25,3),Q(40,99))
    assert all(Q(r['weights_SU3_nf5'][c])==weight for c,weight in zip(COLORS,w))
    n=0;worst=D(0)
    with localcontext()as ctx:
        ctx.prec=55
        for key in ('values','common_values'):
            for z,v in r[key].items():
                for j,ref in enumerate(v['SU3_nf5']):
                    y=sum(D(v[c][j])*u.numerator/u.denominator for c,u in zip(COLORS,w))
                    worst=max(worst,abs(y-D(ref))/(1+abs(y)));n+=1
    assert worst<D('1e-18'),worst
    h=jread('hard')
    assert tuple(h['columns'])==COLORS
    for z,v in h['points'].items():
        assert len(v['total'])==7 and len(set(v['total'][j]for j in (0,3,5)))==3
    p=jread('threepoints')
    checks=[]
    for f,d in p['hashes'].items():
        if not (RES/f).exists()or digest((RES/f).read_bytes())!=d:checks.append(f)
    for z,v in p['points'].items():
        a=v['Born']['stripped']
        for c,d in v['diagnostics'].items():assert a[c]==d['born']
        for mode in ['Born','total']:
            g=v[mode]
            val=math.fsum(float(x)*g['stripped'][k]for k,x in zip(COLORS,w))
            assert math.isclose(g['EM'],val,rel_tol=2e-14)
            assert math.isclose(g['non_singlet'],val-float(w[-1])*g['stripped']['S'],rel_tol=2e-14)
        assert math.isclose(float(jread('hardff_raw')['points'][z]['total']),a['Fff'],rel_tol=1e-14)
        assert math.isclose(jread('pure_three')['points'][z]['FFF'],a['FFF'],rel_tol=1e-14)
        assert math.isclose(jread('ab_'+{'0.5':'half','0.25':'any_1_4_0','0.75':'any_3_4_0'}[z])['FFf'],a['FFf'],rel_tol=1e-14)
    return dict(filename_config_counts=dict(jobs),filename_config_mismatches=mismatch,RR_SU3_entries=n,
        RR_max_relative_gap=str(worst),H3_open_angles=len(h['points']),threepoint_color_slots=21,
        threepoint_input_hashes=len(p['hashes']),threepoint_changed_inputs=checks)

def cli():
    """Exercise actual argv handling, disallowing source work and all writes."""
    import runpy,sys,io,contextlib
    from unittest.mock import patch
    def forbidden(*a,**k):raise AssertionError('Invalid arguments reached a production operation')
    data=[]
    tests=[('v20jetjoin',['FFF','FFf'],'v20jetledger.py'),
           ('v20jetjoin',['Fff'],'no q->4 tree rows'),
           ('v20jetdbl_exact',['3'],'4=FAf'),
           ('v20jetdbl_exact',['5','reverse'],'4=FAf'),
           ('v20jetline',['7','-1'],'invalid choice')]
    for module,args,message in tests:
        p=ROOT/'src'/(module+'.py')
        s=io.StringIO()
        with contextlib.redirect_stderr(s),patch.object(sys,'argv',[str(p),*args]), \
             patch('v20jetdbl_fast.read',forbidden),patch('v20jetledger.series',forbidden), \
             patch('v20raycalc.cases',forbidden),patch.object(Path,'write_text',forbidden):
            try:runpy.run_path(str(p),run_name='__main__')
            except SystemExit as e:assert e.code==2
            else:raise AssertionError((module,args))
        assert message in s.getvalue(),s.getvalue()
        data.append(dict(module=module,argv=args,diagnostic=s.getvalue().splitlines()[-1]))
    return data

def audit():
    meta=dict(scope='Windows case-fold checkpoint audit. These checks validate file identities and joins, not omitted numerical errors or the physics of self-consistent inputs.',
              old_tri=legacy_tri(),current_tri=repaired_tri(),current_low=low(),
              aggregated=aggregates(),closed=labelled_receipts(),cli=cli(),numeric=numeric())
    meta['inventory']=inventory()
    meta['sha256']={p.name:digest(p.read_bytes())for p in
           [*(ROOT/'src'/('v20'+s+'.py')for s in ('casecheck','jetline','jetjoin','jetdbl_exact','jetdbl_all','jetledger','closed','r11low_eik','r11tri','rfone_orders')),
            *(RES/('v20'+s+'.json')for s in ('closed','threepoints','jetline_7_FFf','jetledger_FFf','jetjoin_FFF','rvjet_audit','r11tri_sum','r11low_sum','r11low_lp_sum'))]}
    return meta
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    x=audit()
    (RES/'v20casecheck.json').write_text(json.dumps(x,indent=1,allow_nan=False)+'\n',encoding='utf8')
    print(x['inventory'])
    print(x['closed'])
