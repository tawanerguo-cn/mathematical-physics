"""Two side angles with the same regulator, subtraction and ordering as v20virt_faf."""
from v20virt_fgrid import *
def main(reuse=True):
    p=root/'results'
    check=json.loads((p/'v20virt_fff.json').read_text(encoding='utf8'))
    sums={}
    for z in (.25,.75):
        rows=[]
        for n,m,ex in [(10,6,(1.5,1.18,2.3)),(14,8,(1.5,1.18,2.3))]:
            fn=p/f'v20virt_fg_{int(100*z)}z_{n}_{m}.json'
            if not fn.exists()or not reuse:
                out=solve(z,n,m,ex)
                fn.write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf8')
            d=json.loads(fn.read_text(encoding='utf8'))
            assert d['z']==z and d['n']==n and d['m']==m and tuple(d['ex'])==ex
            rows.append(d)
        v=np.asarray(rows[1]['H4'])
        delta=np.array(rows[1]['cells'])-np.array(rows[0]['cells'])
        ref=[x['target']for x in check if x['z']==z][-1]
        sums[str(z)]=dict(runs=rows,H4=v.tolist(),difference=delta.sum(axis=0).tolist(),sum_cell_changes=abs(delta).sum(axis=0).tolist(),
             Fff_reference=ref,Fff_delta=v[-1]-ref)
        out=dict(scope='Finite H4 at side angles. Born a^3 density in dz, use together with matched H3 and RR finite H5 only.',
          colors=['FFf','FAf','Fff'],summary=sums,warning='Grid differences are not an error bound.')
        (p/'v20virt_sides.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf8')
        print('summary',z,v,delta.sum(axis=0),abs(delta).sum(axis=0),v[-1]-ref,flush=True)
if __name__=='__main__':main('--rebuild'not in sys.argv)
