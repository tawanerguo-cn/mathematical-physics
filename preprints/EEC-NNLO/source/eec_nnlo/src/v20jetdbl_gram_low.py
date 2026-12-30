"""All m3=-1 Gram remainders other than (7,13,15), before division by B."""
from v20jetdbl_gram_tree import *
from v20jetdbl_over_sum import combine

def load(s):
    return json.loads((results/f'v20jetdbl_gram_{s}.json').read_text(encoding='utf8'))
def run0():
    leaf,mix,tree,contact=map(load,('leaf','mix','tree','contact'))
    out={}
    for c in range(3):
        total=sum(len(L)for k,L in source(c).items() if k[0]!=(7,13,15))
        parts=[tree[str((c,i))]for i in range(len(forest(c)))]
        for t,(key,L) in zip(parts,forest(c).items(),strict=True):
            i,p,j=key
            assert i==tuple(t['I'])and p==tuple(t.get('p',t.get('edges')))and j==tuple(t['J'])
            assert t['count']==len(L)
        assert sum(v['count']for v in parts)+leaf[str(c)]['records']+mix[str(c)]['records']==total
        extra=contact[str(c)]['b']
        merged=combine(extra,leaf[str(c)]['b'],mix[str(c)]['b'],*(t['b'] for t in parts))
        adjusted=combine(*(t['face']['correction']for t in parts if 'face' in t))
        assert not any(v.free_symbols for v in merged.values())
        out[c]=dict(records=total,scope='All I != (7,13,15) in v20endFASred. Includes u-face matching. Before division by B.',
                    B='(1-b)*(1-2*b)*(1-3*b)',b={str(i):str(v)for i,v in merged.items()},
                    cancelled_W_contact_included=extra,
                    u_face_correction_included={str(i):str(v)for i,v in adjusted.items()})
        print(c,total,merged,flush=True)
    (results/'v20jetdbl_gram_low.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run0()

