"""Compare fresh 4/5-body replicates with earlier v3. VV values are shared."""
import json, math,csv
from v20sing import R
def compare():
    ref=list(csv.DictReader((R/'singlet3_angles.csv').open(encoding='utf-8')))
    rows=[]
    samples=json.loads((R/'v20sing_nine.json').read_text(encoding='utf-8'))['points']
    for row in ref:
        z=row['z'];a=samples[z]
        b,r=a['four'],a['five']
        vv=float(row['VV'])
        total=vv+b['total']+r['total']
        sig=math.hypot(r['se'],b['se'])
        x=total-float(row['S'])
        p=x/math.hypot(sig,float(row['SE']))
        q=(b['mean'][2]-float(row['box_gg']))/b['stderr'][2]
        print(z,total,sig,p,'gg',q,'peaks',b['peak'],r['peak'])
        rows.append(dict(z=z,VV_shared=vv,four=b['total'],four_se=b['se'],five=r['total'],five_se=r['se'],
                         S=total,SE=sig,SU3_nf5=total*40/99,SU3_nf5_SE=sig*40/99,v3=float(row['S']),v3_se=float(row['SE']),
                         difference=x,pull=p,gg_minus_exact_pull=q))
    with (R/'v20sing_nine.csv').open('w',encoding='utf-8',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
if __name__=='__main__':compare()
