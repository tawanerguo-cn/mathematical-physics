"""Disjoint full-family coverage in the 630 raw RR geometries, zero-based indices."""
import csv,gzip,hashlib,json
from collections import Counter,defaultdict
from decimal import Decimal as D,localcontext
from itertools import groupby
from pathlib import Path
from v20input import colors,getlines,results
from v18split import components

files={'cross':'v18answer','same23':'v20cl_answer','same14':'v20cl_four_answer','recoil':'v20rec_answer'}
parts=tuple(files)
points=['0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99','C_parameter']
weights=((64,27),(16,3),(12,1),(40,9),(10,1),(25,3),(40,99))
def read(tag):
    return json.loads((results/(tag+'.json')).read_text(encoding='utf-8'))
def write(tag,obj):
    (results/(tag+'.json')).write_text(json.dumps(obj,indent=1,ensure_ascii=False)+'\n',encoding='utf-8')
def digest(name):
    h=hashlib.sha256()
    with open(results/name,'rb')as f:
        for block in iter(lambda:f.read(1<<20),b''):h.update(block)
    return h.hexdigest()
def number(v):
    if not v:return '0'
    return format(v,'.24g')
def su3(row):
    return [sum(D(row[c][p])*a/d for c,(a,d)in zip(colors,weights))for p in range(len(row[colors[0]]))]
def names():
    tags=list(parts)+['uncovered']
    bank=read('v16all')
    G=[tuple(q['masks'])for q in bank]
    assert len(G)==len(set(G))==630
    via_masks={k:set()for k in tags}
    for i,e in enumerate(G):
        P=components(e)
        if len(P)==1:
            key='recoil' if 28 in e and set(e)<={3,5,12,13,20,21,24,28,29,30} else 'uncovered'
        elif not any(0 in p and 1 in p for p in P):key='cross'
        elif len(P[0])==2:key='same23'
        elif e[-2:]==(15,15) and set(e)<={3,5,9,12,13,15}:key='same14'
        else:key='uncovered'
        via_masks[key].add(i)
    via_archive={'cross':{G.index(tuple(e))for e,_ in read('v18disconnected')[0]}}
    for name in ('same23','same14'):
        via_archive[name]={G.index(tuple(map(int,k.split(','))))for k in read(files[name])['shapes']}
    rec=read(files['recoil'])
    via_archive['recoil']=set(rec['indices'])
    assert all(tuple(rec['masks'][str(i)])==G[i] for i in via_archive['recoil'])
    assert set(read('v20rec_already_in_v18')['indices'])<=via_archive['cross']
    assert sum(map(len,via_archive.values()))==len(set.union(*via_archive.values()))
    via_archive['uncovered']=set(range(630))-set.union(*via_archive.values())
    assert via_archive==via_masks
    return G,via_archive

def inventory():
    G,P=names()
    pre=read('v16all')
    owners={i:tag for tag,L in P.items() for i in L}
    rows=[];offset=0
    for i,(e,T) in enumerate(getlines('RR')):
        assert tuple(e)==G[i]
        # Keys (geometry, colour, b power, ten numerator powers) are unique.
        assert len({(c,k,m)for c,k,m,n,d in T})==len(T)
        assert all(len(m)==10 and n!=0 and d>0 for c,k,m,n,d in T)
        assert len({m for c,k,m,n,d in T})<=pre[i]['count']
        runs=[];j=0
        for (c,k),group in groupby(T,key=lambda r:(r[0],r[1])):
            N=sum(1 for _ in group)
            runs.append([colors[c],k,j,j+N]);j+=N
        assert len({(c,k) for c,k,a,d in runs})==len(runs)
        p=components(e)
        key='connected' if len(p)==1 else ('cross' if owners[i]=='cross' else 'same')+''.join(str(len(a)) for a in p)
        count=Counter(colors[c]for c,*_ in T)
        rows.append(dict(index=i,masks=e,group=owners[i],topology=key,records=len(T),
            global_range=[offset,offset+len(T)],records_by_color=dict(count),
            color_numerator_pairs=len({(c,m)for c,k,m,n,d in T}),
            numerator_support=len({m for c,k,m,n,d in T}),premerge_support=pre[i]['count'],local_runs=runs))
        offset+=len(T)
    assert len(rows)==630 and offset==1128099
    def stat(inds):
        L=[rows[i] for i in sorted(inds)]
        cols=Counter();top=Counter()
        for row in L:
            cols.update(row['records_by_color']);top[row['topology']]+=1
        return dict(indices=sorted(inds),families=len(L),records=sum(cols.values()),
            records_by_color={c:cols[c]for c in colors},topologies=dict(top),
            color_numerator_pairs=sum(v['color_numerator_pairs'] for v in L),
            numerator_support=sum(v['numerator_support']for v in L),
            premerge_support=sum(v['premerge_support']for v in L))
    summary={name:stat(L)for name,L in P.items()}
    summary['covered']=stat(set.union(*(P[name]for name in parts)))
    summary['all']=stat(set(range(630)))
    assert summary['cross']['premerge_support']==5877
    for name in ('same23','same14','recoil'):
        assert summary[name]['records']==read(files[name])['records']
    assert summary['uncovered']['records']+summary['covered']['records']==offset
    assert summary['covered']['records_by_color']['S']==0
    obj=dict(scope='Born bare RR unpinched v16 indices with original v20_RR records. Entire weighted numerators per family.',
        raw='v20_RR.jsonl.gz',sha256=digest('v20_RR.jsonl.gz'),geometry='v16all.json',colors=colors,
        indexing='Zero-based [start,stop). Geometry i is line i of gzip source [masks,rows]. local_runs=[color,b_power,local_start,local_stop]. Each row is [color_index,b_power,numerator_exponents,coefficient_numerator,coefficient_denominator].',
        summary=summary,rows=rows)
    write('v20ledger_partition',obj)
    with open(results/'v20ledger_index.csv','w',encoding='utf-8',newline='') as f:
        w=csv.writer(f);w.writerow(['i','masks','owner','topology','record_start','record_stop','records','color_numerator_pairs','numerators']+list(colors))
        for q in rows:
            w.writerow([q['index'],' '.join(map(str,q['masks'])),q['group'],q['topology'],*q['global_range'],q['records'],q['color_numerator_pairs'],q['numerator_support']]+[q['records_by_color'].get(c,0)for c in colors])
    return obj

def records(owner='covered',color=None):
    """Stream (geometry index, local index, color, b power, exponent string, numerator, denominator)."""
    L=set(read('v20ledger_partition')['summary'][owner]['indices'])
    for i,(_,T)in enumerate(getlines('RR')):
        if i in L:
            for j,(c,k,m,n,d)in enumerate(T):
                if color is None or color==colors[c]:yield i,j,colors[c],k,m,n,d

def accumulate(T):
    out={}
    for z in points:
        V={c:[sum(D(q[z].get(c,['0']*7)[j])for q in T)for j in range(7)]for c in colors}
        out[z]={c:list(map(number,u))for c,u in V.items()}
        out[z]['SU3_nf5']=list(map(number,su3(V)))
    return out
def stability(tables,total):
    # Propagate the observed two-circle differences, not a truncation bound.
    pieces=[]
    for key,d in tables.items():
        if key=='cross':pieces.append((D(str(d['scaled'])),d['values']))
        elif key=='recoil':
            for part in d['parts']:
                g=read('v20rec_'+part)
                pieces.extend((D(str(g['scaled_by_family'][i])),v)for i,v in g['by_family'].items())
        else:
            pieces.extend((D(str(d['scaled'][i])),v)for i,v in d['shapes'].items())
    assert len(pieces)==43
    all_delta={};scaled={};su3_scaled={}
    for z in points:
        v={c:[sum((e+D('1e-21'))*(1+abs(D(L[z][c][j]))) for e,L in pieces if c in L[z]) for j in range(2,7)]for c in colors}
        v['SU3_nf5']=su3(v)
        all_delta[z]={c:list(map(number,row))for c,row in v.items()}
        for j in range(5):
            a=max(row[j]/(1+abs(D(total[z][c][j]))) for c,row in v.items())
            scaled[j-4]=max(scaled.get(j-4,D(0)),a)
            b=v['SU3_nf5'][j]/(1+abs(D(total[z]['SU3_nf5'][j])))
            su3_scaled[j-4]=max(su3_scaled.get(j-4,D(0)),b)
    write('v20ledger_stability',dict(scope='Sum of observed per-family maximum two-circle discrepancies scaled back to absolute units, plus rounding allowance. Not a statistical or rigorous truncation bound.',
        powers=list(range(-4,1)),absolute_proxy=all_delta,
        max_scaled_by_power={k:number(x)for k,x in scaled.items()},
        su3_max_scaled_by_power={k:number(x)for k,x in su3_scaled.items()}))
def summarize(index):
    with localcontext()as ctx:
        ctx.prec=65
        tables={k:read(v)for k,v in files.items()}
        archives={};total=defaultdict(dict)
        for name,data in tables.items():
            assert data['powers']==list(range(-6,1)) and set(data['values'])==set(points)
            ids=index['summary'][name]['indices']
            support={c for c,n in index['summary'][name]['records_by_color'].items()if n}
            assert all(set(r)==support for r in data['values'].values())
            if name=='cross':
                S=[data['values']]
                err=D(str(data['scaled']))
            elif name=='recoil':
                sets=[read(f'v20rec_{tag}')for tag in data['parts']]
                S=[L for q in sets for L in q['by_family'].values()]
                assert sorted(i for q in sets for i in q['indices'])==ids and all(q['additive'] for q in sets)
                err=D(str(data['max_family_circle_difference']))
            else:
                S=list(data['shapes'].values())
                err=D(str(max(data['scaled'].values())))
            recalc=accumulate(S)
            discrepancy=max(abs(D(recalc[z][c][j])-D(vals[j]))/(1+abs(D(vals[j]))) for z,row in data['values'].items()for c,vals in row.items()for j in range(7))
            assert discrepancy<D('1e-18'),(name,discrepancy)
            archives[name]=dict(file=files[name]+'.json',sha256=digest(files[name]+'.json'),families=len(ids),
                records=index['summary'][name]['records'],max_scaled_circle_difference=number(err),
                max_rounded_resummation_difference=number(discrepancy) if name!='cross' else None)
        full=accumulate([d['values']for d in tables.values()])
        for z in points:
            for c,x in full[z].items():total[z][c]=x[2:]
        worst=max(abs(D(x))for row in full.values()for L in row.values()for x in L[:2])
        assert worst<D('1e-22')
        obj=dict(scope='86 complete raw families only; Born bare RR, dz, b=-epsilon. C_parameter integrates 6 z (1-z) before Laurent extraction.',
            families=index['summary']['covered']['families'],records=index['summary']['covered']['records'],
            sources=archives,colors=colors,weights_SU3_nf5={c:f'{n}/{d}' for c,(n,d) in zip(colors,weights)},
            powers=list(range(-4,1)),max_absolute_b_minus6_minus5=number(worst),values=total)
        stability(tables,total)
        write('v20ledger_answer',obj)
        with open(results/'v20ledger_values.csv','w',encoding='utf-8',newline='')as f:
            w=csv.writer(f);w.writerow(['point','b_power']+list(colors)+['SU3_nf5'])
            for z in points:
                for j,k in enumerate(obj['powers']):w.writerow([z,k]+[total[z][c][j]for c in list(colors)+['SU3_nf5']])
        return obj
def main():
    index=inventory()
    for k,s in index['summary'].items():print(k,s['families'],s['records'],s['color_numerator_pairs'],s['records_by_color'],flush=True)
    d=summarize(index)
    for z in points:print(z,d['values'][z]['SU3_nf5'])
if __name__=='__main__':main()
