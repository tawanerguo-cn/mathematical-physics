"""Check full-mass archives and exact coefficients. Run with src on PYTHONPATH."""
from v20jfull_result import *
def verify():
    wr,missing=expand_rows()
    assert not missing
    meta=json.loads((results/'v20jfull.json').read_text(encoding='utf8'))
    assert meta['complete'] and meta['powers']==list(range(-5,2))
    assert meta['groups']==len(wr)==281 and meta['records']==11463
    assert not read('audit')['warnings']
    assert read('geometry')['energy']['exact'] and len(read('geometry')['points'])==4
    probe=read('identity')
    checkeq({'b':probe['rhs']},{'b':probe['terms']['bubble']})
    checkeq(read('linear_check'),read('cycle')[key0(0,((15,),(1,2,4),(13,)))])
    for n,name in enumerate(LABEL):
        data=meta['colors'][name];path=results/data['file']
        assert hashlib.sha256(path.read_bytes()).hexdigest()==data['sha256']
        tab0=json.loads(path.read_text(encoding='utf8'))
        rows=tab0['rows']
        assert tab0['total']==data['total']==sumrows(rows)
        assert len(rows)==data['groups']
        expected={k for k in wr if ast.literal_eval(k)[0]==n}
        for v in rows:
            key=key0(n,tuple(tuple(v[z])for z in ('I','edges','J')))
            expected.remove(key)
            assert v['rows_sha256']==wr[key]['rows_sha256']
            checkeq(v,wr[key])
        assert not expected
    return meta['groups'],meta['records']
def test_archives():assert verify()==(281,11463)
if __name__=='__main__':print('PASS',verify())
