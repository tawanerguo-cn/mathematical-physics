"""Certify coverage and assemble the three full-mass color tables."""
from v20jfull_audit import *
import hashlib
def digest(z):
    return hashlib.sha256(json.dumps(z,separators=(',',':'),sort_keys=True).encode()).hexdigest()
def expand_rows(strict=True):
    wr={};db=tab()
    for name in ['base','signed','tri2','box','cycle']:
        path=results/('v20jfull_'+name+'.json')
        if not path.exists():continue
        for tag,t in read(name).items():
            if 'b'not in t:continue
            assert tag not in wr
            m={k:v for k,v in t.items()if k not in ('terms','parts')}
            m['source']='v20jfull_'+name+'.json'
            wr[tag]=m
    path=results/'v20jfull_energy.json'
    if path.exists()and len(read('energy'))==3:
        k=((15,),(0,3,4),(5,))
        items=db[0,k]
        vv=total(t['b']for t in read('energy').values())
        wr[key0(0,k)]=dict(I=k[0],edges=k[1],J=k[2],id=items[0][-1],count=len(items),
                      method='energy_ibp',source=path.name,b=vv)
    for (c,k),u in sorted(db.items()):
        tag=key0(c,k)
        if tag in wr or not c:continue
        if all(key0(i,k)in wr for i in range(c)):
            m=linear(wr,c,k,db)
            if m:
                wr[tag]=dict(I=k[0],edges=k[1],J=k[2],id=u[0][-1],count=len(u),source='row_span',**m)
    keys={key0(c,k)for c,k in db}
    assert set(wr)<=keys
    if strict:assert keys==set(wr),sorted(keys-set(wr))
    for tag,q in wr.items():
        c,*h=ast.literal_eval(tag);k=tuple(h)
        assert tuple(tuple(q[t])for t in ('I','edges','J'))==k
        U=db[c,k]
        assert q['count']==len(U) and {q['id']}==set(v[-1]for v in U)
        q['rows_sha256']=digest([[n,x,d,str(r),i]for n,x,d,r,i in U])
        assert all(-5<=int(i)<=1 for i in q['b'])
        for v in q['b'].values():
            t=sy.sympify(v)
            assert not t.free_symbols and not t.atoms(sy.Float)
        if q['method']=='linear':
            t=linear(wr,c,k,db)
            checkeq(t,q)
            assert t['coefficients']==q['coefficients']
    return wr,sorted(keys-set(wr))
def main(strict=True):
    wr,missing=expand_rows(strict)
    print('solved',len(wr),'terms',sum(v['count']for v in wr.values()),'missing',missing,flush=True)
    if missing:return
    check=read('audit')
    assert check['warnings']==[] and check['analytic_regulator'] and len(check['cross'])==4
    assert read('identity')['exact'] and read('geometry')['energy']['exact']
    for t in read('energy').values():
        if 'parts'in t:
            assert not total(y.get('div',{})for y in t['parts'].values())
            checkeq(t,{'b':total(b for y in t['parts'].values()for b in(y['raw'],y.get('correction',{})))})
    for t in read('cycle').values():
        if 'parts'in t:
            assert not total(y.get('div',{})for y in t['parts'].values())
            checkeq(t,{'b':total(b for y in t['parts'].values()for b in(y['raw'],y.get('correction',{})))})
        if 'cuts'in t:
            z=[y['b']for y in t['cuts'].values()]
            if 'difference'in t:
                u=t['difference']
                checkeq(u,{'b':total(v['b']for v in u['cuts'].values())})
                z.append(u['b'])
            checkeq(t,{'b':total(z)})
    checkeq(read('linear_check'),read('cycle')[key0(0,((15,),(1,2,4),(13,)))])
    pair=read('cycle')[key0(0,((15,),(1,2,4),(12,13)))]
    assert not total((pair['difference']['b'],read('linear_check')['b']))
    for t in read('box').values():
        checkeq(t,{'b':total(y['b']for y in t['terms'].values())})
    scope='K3q;4 with I=(15) or I=(15,15) only, all external masks J, tree-level CDR.'
    P=list(range(-5,2))
    meta=dict(scope=scope,powers=P,variable='epsilon=-b',complete=True,groups=len(wr),
              records=sum(q['count']for q in wr.values()),colors={})
    for c,name in enumerate(LABEL):
        items=[q for tag,q in sorted(wr.items())if ast.literal_eval(tag)[0]==c]
        S=sumrows(items)
        assert all(sy.sympify(v).is_number for v in S['epsilon'])
        C=dict(label=name,mask=15,powers=P,complete=True,scope=scope,
               total=S,by_n={n:sumrows([q for q in items if len(q['I'])==n])for n in (1,2)},
               by_angles={m:sumrows([q for q in items if len(q['edges'])==m])for m in range(5)})
        print(name,len(items),S['count'],S['values'],flush=True)
        fn='v20jfull_'+name+'.json'
        path=results/fn
        path.write_text(json.dumps(dict(C,rows=items),indent=1)+'\n',encoding='utf8')
        meta['colors'][name]=dict(C,file=fn,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),groups=len(items))
    assert meta['groups']==281 and meta['records']==11463
    (results/'v20jfull.json').write_text(json.dumps(meta,indent=1)+'\n',encoding='utf8')
    return meta
if __name__=='__main__':main()
