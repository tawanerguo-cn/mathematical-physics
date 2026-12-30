"""Combine only complete unpinched RR families on the original v16 index.

Treat the baseline as one indivisible 86-index sum. Each subsequent quartet
is inserted once per point. Inclusive M0 and M1 and predictions of individual
poles never count towards finite coverage.
"""
from collections import Counter,defaultdict
from decimal import Decimal as D,localcontext
from hashlib import sha256
from pathlib import Path
import json,csv

results=Path(__file__).resolve().parents[1]/'results'
colors=('FFF','FFA','FAA','FFf','FAf','Fff','S')
physical='SU3_nf5'
weights=((64,27),(16,3),(12,1),(40,9),(10,1),(25,3),(40,99))
points=('0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99','C_parameter')
powers=list(range(-4,1))
grid=list(range(-6,1))
limit=D('1e-10')
scope='Unpinched bare RR, Born dz, CDR, mu=Q, a=alpha_s/(2*pi), b=-epsilon. Weighted unordered pairs already summed. C_parameter integrates 6 z (1-z) in d dimensions.'

def get(tag):
    return json.loads((results/(tag+'.json')).read_text(encoding='utf8'))

def save(tag,obj):
    path=results/('v20rrsum'+tag+'.json')
    tmp=path.with_suffix('.part')
    tmp.write_text(json.dumps(obj,ensure_ascii=False,indent=1)+'\n',encoding='utf8')
    tmp.replace(path)

def digest(file):
    with (results/file).open('rb')as f:
        h=sha256()
        for v in iter(lambda:f.read(1<<20),b''):h.update(v)
    return h.hexdigest()

def fmt(v):
    return format(v,'.24g')if v else '0'

def su3(v):
    return [sum(D(v[c][j])*p/q for c,(p,q)in zip(colors,weights))
            for j in range(len(v[colors[0]]))]

def with_weights(v):
    return {c:list(map(fmt,row)) for c,row in {**v,physical:su3(v)}.items()}

def gap(row,ref):
    assert set(row)==set(ref)
    return max(abs(D(a)-D(b))/(1+abs(D(b))) for c,L in row.items()
               for a,b in zip(L,ref[c],strict=True))

def support(rows,ids):
    counts=Counter()
    for i in ids:counts.update(rows[i]['records_by_color'])
    return dict(ids=sorted(ids),families=len(ids),records=sum(counts.values()),
        records_by_color={c:counts[c]for c in colors},
        topologies=dict(Counter(rows[i]['topology']for i in sorted(ids))),
        ids_by_color={c:[i for i in sorted(ids)if c in rows[i]['records_by_color']]for c in colors})

def total(rows):
    return {c:[sum((D(t[c][j])for t in rows if c in t),D(0))for j in range(5)] for c in colors}

class Ledger:
    def __init__(self):
        self.sources={}
        index=self.read('v20ledger_partition')
        assert index['sha256']==digest(index['raw'])
        self.sources[index['raw']]=index['sha256']
        self.rows=index['rows']
        geometries=self.read('v16all')
        assert len(geometries)==len(self.rows)==630
        offset=0
        for i,row in enumerate(self.rows):
            assert row['index']==i and geometries[i]['masks']==row['masks']
            assert row['records']==sum(row['records_by_color'].values())
            assert row['global_range']==[offset,offset+row['records']]
            offset+=row['records']
        assert offset==1128099
        self.all=set(range(len(self.rows)))
        self.old=set(index['summary']['covered']['indices'])
        self.quartets={i for i,r in enumerate(self.rows)if r['topology']=='same14'}
        assert len(self.old)==86 and len(self.quartets)==58 and len(self.old&self.quartets)==11
        self.base=self.read('v20ledger_answer')
        assert self.base['powers']==powers and self.base['colors']==list(colors)
        assert self.base['records']==sum(self.rows[i]['records']for i in self.old)
        assert self.base['weights_SU3_nf5']=={c:f'{p}/{q}'for c,(p,q)in zip(colors,weights)}
        for r in self.base['sources'].values():
            assert r['sha256']==digest(r['file'])
        self.base_shifts=self.read('v20ledger_stability')['absolute_proxy']
        self.integrated=self.moments()
        self.tables={z:{} for z in points}
        self.rechecks=defaultdict(dict)
        self.failed=defaultdict(dict)
        self.fullsources={}
        self.pilot={}
        self.max_extra=D(0)
    def read(self,tag):
        name=tag+'.json'
        b=(results/name).read_bytes()
        self.sources[name]=sha256(b).hexdigest()
        return json.loads(b)
    def moments(self):
        d=self.read('v20master_rr')
        assert d['powers']==grid and d['b']=='-epsilon'
        by_id={}
        for tag in ('v20cl','mass13','other34'):
            g=d['results'][tag]
            for k,x in g['groups'].items():
                i=int(k)
                assert i not in by_id and (tag=='v20cl')==(i in self.old)
                self.check(i,x['masks'],x['records'],x['values'])
                for r in x['values'].values():
                    assert set(r)=={'M0','M1'}and all(len(v)==7 for v in r.values())
                by_id[i]=x['values']
        assert by_id.keys()==self.quartets
        return by_id
    def check(self,i,masks,records,v):
        row=self.rows[i]
        assert i in self.quartets and row['masks']==masks and row['records']==records
        assert set(v)==set(row['records_by_color']),(i,set(v),row['records_by_color'])
    def insert(self,z,i,data,source,shift,overlap=False):
        assert z in points and i in self.quartets-self.old
        assert set(data)==set(self.rows[i]['records_by_color'])
        assert all(len(row)==7 and all(D(x).is_finite()for x in row) for row in data.values())
        tab=self.tables[z]
        if i in tab:
            if not overlap:raise ValueError(f'Duplicate primary raw RR index {i} at {z}')
            d=gap(tab[i]['data'],data)
            assert d<limit,(source,i,z,d)
            self.rechecks[source][str(i)+'@'+z]=str(d)
            return
        assert not overlap or i in self.tables['0.5']
        extra=max(abs(D(x))for row in data.values()for x in row[:2])
        assert extra<limit,(i,z,extra)
        self.max_extra=max(self.max_extra,extra)
        tab[i]=dict(source=source,data=data,shift=str(shift))
    def primary(self):
        for tag in ('v20master_anti','v20master_68','v20master_one'):
            obj=self.read(tag)
            assert obj['b']=='-epsilon'and obj['powers']==grid
            err=D(str(obj['scaled_shift']))
            rel=obj.get('independent_relative_b043')or obj['M1_checks_b043'][-1]['M1_relative']
            assert max(float(err),rel)<float(limit)
            masks={obj['id']:obj['masks']}if 'id'in obj else dict(zip(obj['ids'],obj['masks'],strict=True))
            assert obj['records']==sum(self.rows[i]['records']for i in masks)
            for i,e in masks.items():
                table=obj['values']if 'id'in obj else obj['shapes'][','.join(map(str,e))]
                for z,row in table.items():
                    self.check(i,e,self.rows[i]['records'],row)
                    self.insert(z,i,row,tag,err)
        pool=set()
        for tag in ('v20rb7_total','v20rb9_total','v20rb14_total'):
            obj=self.read(tag)
            assert obj['powers']==grid
            ids=set(map(int,obj['rows']))
            pending=set(map(int,obj['pending']))
            assert not ids&pending and not pool&(ids|pending)
            pool.update(ids|pending)
            originals={}
            assert obj['records']==sum(self.rows[i]['records']for i in ids)
            for k,r in obj['rows'].items():
                i=int(k)
                self.check(i,r['masks'],r['count'],r['b'])
                family=r['source'].removesuffix('.json')
                if family not in originals:originals[family]=self.read(family)
                d=originals[family]
                assert d['b']=='-epsilon'and d['powers']==grid and i in d['ids']
                assert d['masks'][d['ids'].index(i)]==r['masks']
                assert r['b']==d['shapes'][','.join(map(str,r['masks']))]['0.5']
                assert max(r['scaled_shift'],r['M1_relative'])<float(limit)
                self.insert('0.5',i,r['b'],family,r['scaled_shift'])
            recombined={c:[sum((D(row['b'][c][j])for row in obj['rows'].values()if c in row['b']),D(0))
                           for j in range(7)] for c in colors}
            assert gap(recombined,obj['total'])<D('1e-20')
        assert pool==self.quartets-self.old-{68,189,193,451}
        # The independent 281 calculation has its own namespace. If its output
        # also enters rb9_total in a later version, retain only the primary row.
        if (results/'v20pure281.json').is_file():
            d=self.read('v20pure281')
            ready=('ids'in d and 'M1_checks_b043'in d and 'scaled_shift'in d and 'shapes'in d)
            if ready:
                assert d['ids']==[281] and d['b']=='-epsilon'and d['powers']==grid
                m,=d['masks'];key=','.join(map(str,m))
                row=d['shapes'][key]['0.5']
                self.check(281,m,d['records'],row)
                err=max(d['scaled_shift'][key],max(d['M1_checks_b043'][-1]['M1_relative'].values()))
                if err<float(limit):
                    self.insert('0.5',281,row,'v20pure281',err,281 in self.tables['0.5'])
                else:self.pilot[281]=dict(source='v20pure281',scaled_shift=err,included=False)
            else:self.pilot[281]=dict(source='v20pure281',status='no final contour and moment table',included=False)
        self.fullsources={i:t['source']for i,t in self.tables['0.5'].items()}
        for tag in ('v20rb7_296','v20rb7_329','v20rb9_281'):
            if not (results/(tag+'.json')).exists():continue
            d=self.read(tag)
            for i in d['ids']:
                if i not in self.fullsources:
                    self.pilot[i]=dict(source=tag,scaled_shift=d.get('scaled_shift'),included=False)
    def extra(self):
        for path in sorted(results.glob('v20rrsum_eval_*.json')):
            d=self.read(path.stem)
            name=d['source'].removesuffix('.json')
            if name not in self.fullsources.values():continue
            assert d['powers']==grid and set(map(int,d['by_id']))=={i for i,v in self.fullsources.items()if v==name}
            for idx,table in d['by_id'].items():
                i=int(idx)
                assert set(points)==set(table)
                ref=self.tables['0.5'][i]['data']
                mid=gap(table['0.5'],ref)
                for z,t in table.items():
                    err=max(mid,D(d['circle_shifts'][idx][z]))
                    if err>=limit:
                        self.failed[path.stem][idx+'@'+z]=str(err)
                        continue
                    self.insert(z,i,t,path.stem,err,overlap=True)
    def summarize(self):
        coverage={}
        keys={}
        vals={};proxy={};sources={}
        for z,tab in self.tables.items():
            selected=self.old|set(tab)
            assert len(selected)==86+len(tab)
            key=tuple(sorted(selected))
            if key not in keys:
                label='block'+str(len(keys))
                keys[key]=label
                left=self.all-selected
                coverage[label]=dict(points=[],covered=support(self.rows,selected),
                    uncovered=support(self.rows,left),quartet_M0_M1_without_finite=sorted(self.quartets&left))
            coverage[keys[key]]['points'].append(z)
            sources[z]=dict(coverage=keys[key],baseline='v20ledger_answer',
                            additional={i:v['source']for i,v in sorted(tab.items())})
            base=self.base['values'][z]
            assert gap({physical:su3(base)},{physical:base[physical]})<D('1e-19')
            data=total([base]+[{c:row[2:]for c,row in x['data'].items()}for x in tab.values()])
            vals[z]=with_weights(data)
            r={c:[D(u)for u in self.base_shifts[z][c]]for c in colors}
            for v in tab.values():
                for c,row in v['data'].items():
                    for j,y in enumerate(row[2:]):r[c][j]+=(D(v['shift'])+D('1e-21'))*(1+abs(D(y)))
            proxy[z]=with_weights(r)
        common=set.intersection(*(set(d['covered']['ids'])for d in coverage.values()))
        out=dict(scope=scope,powers=powers,colors=colors,weights_SU3_nf5=self.base['weights_SU3_nf5'],
                 values=vals,sources=sources,common_ids=sorted(common),common_values={},
                 max_abs_extra_b_m6_m5=fmt(self.max_extra),
                 stability_note='Absolute proxy from measured two-circle shifts and archive rounding. No rigorous truncation bound.',
                 absolute_proxy=proxy)
        for z,tab in self.tables.items():
            subset=[self.base['values'][z]]+[{c:row[2:]for c,row in tab[i]['data'].items()}for i in sorted(common-self.old)]
            out['common_values'][z]=with_weights(total(subset))
        cov=dict(scope=scope,source_index='v20ledger_partition.json',sha256=self.sources,
            powers=powers,definition='Each covered id has its entire raw numerator, all supported colors and all five powers at that point. Other exact leading residues and inclusive moments are separate.',
            baseline_ids=sorted(self.old),all=support(self.rows,self.all),blocks=coverage,
            all_quartet_M0_M1_only_or_better=sorted(self.integrated),
            primary_source_by_extra_id=self.fullsources,
            compared_not_added=self.rechecks,unaccepted_angles=self.failed,excluded_pilots=self.pilot)
        return out,cov

def build(include_extra=True):
    with localcontext()as ctx:
        ctx.prec=62
        ledger=Ledger()
        ledger.primary()
        if include_extra:ledger.extra()
        return ledger.summarize()

def evaluate(z,subset='common',**kwargs):
    """One angle. Return seven colour rows and SU3_nf5, in b^-4 through b^0.

    'common' fixes the intersection of the ten published projections, 'midpoint'
    fixes every id solved at 1/2, and 'base' fixes the legacy 86 ids.
    """
    from v20rrsum_at import evaluate as many
    return next(iter(many([z],subset,**kwargs)['values'].values()))

def main():
    out,cov=build()
    save('',out)
    save('_coverage',cov)
    with (results/'v20rrsum.csv').open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f)
        w.writerow(['point','b_power','covered_ids_count','weighted_rows',*colors,physical])
        for z,row in out['values'].items():
            tbl=cov['blocks'][out['sources'][z]['coverage']]['covered']
            for j,p in enumerate(powers):
                w.writerow([z,p,tbl['families'],tbl['records'],*[row[c][j]for c in (*colors,physical)]])
            print(z,tbl['families'],tbl['records'],row[physical])
    print('common ids',len(out['common_ids']),'excluded pilots',cov['excluded_pilots'])
if __name__=='__main__':main()

