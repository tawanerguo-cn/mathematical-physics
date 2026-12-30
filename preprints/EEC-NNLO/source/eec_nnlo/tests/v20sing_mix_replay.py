"""Reproduce the selective precision correction on old quadrature records.
New calls to evaluate() do this inline."""
from v20sing_mix_series import *
def audit(row):
    n,z,kind=row['n'],row['z'],row['kind']
    pts=coords(n,kind)
    st=time.perf_counter();total=0;change=0.;error=0.
    for tag,p,W in chart(z,*pts,tail=row['tail'],low=row['low'],xy=row['xy'],top=row['top']):
        sel=precise(tag,p)
        if not sel.any():continue
        point=[x[sel] for x in p]
        q=stable(point,z,'long')
        count,delta,err=rescue(tag,point,z,q,W[sel])
        total+=count;change+=delta;error+=err
    row.update(acb_points=total,acb_change=change,acb_abs=error,acb_seconds=time.perf_counter()-st)
    row['sum']+=change;row['box']+=change;row['parts']['cross']+=change
    print(z,n,total,change,error,row['sum'],row['box'],flush=True)
if __name__=='__main__':
    for name in ('0_37','0_5','0_75'):
        path=ROOT/'results'/('v20sing_box_'+name+'.json')
        data=json.loads(path.read_text())
        for row in data['steps']:
            if 'acb_change' not in row:audit(row)
        path.write_text(json.dumps(data,indent=1,allow_nan=False)+chr(10),encoding='utf-8')
