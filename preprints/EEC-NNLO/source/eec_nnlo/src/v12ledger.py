"""Integrals subtracted in the minimal connected scheme, no unknown remainder set to zero."""
from v12angles import *
from eec import Cff
import csv
def run():
    sing={float(r['z']):r for r in csv.DictReader((root/'results/singlet_pole_48.csv').open())}
    out={}
    for z,row in pts('v12angles').items():
        d=pts('v12finite')[z]
        rho=pts('v4ledger')[z]
        real=np.array(row['RR'])
        virt=np.array(row['RV'])
        uv=np.array([rho['UV'][c][:4]for c in cols],float)
        V0=np.array(rho['RV_blocks']['Fff'],float)+np.array(rho['UV']['Fff'],float)
        err=max(abs(V0[:4]-virt[5])/(1+abs(virt[5])))
        r0=-d['real3'][5]
        v0=V0[-1]-d['virt3'][5]
        ans=float(r0+v0+d['three_body'][5])
        ref=float(Cff(str(z),digits=17))
        dev=abs(ans-ref)/(1+abs(ref))
        print(z,err,ans,ref,dev,flush=True)
        si=sing[z]
        out[z]=dict(bare_RV_poles_without_four_UV=(virt-uv).tolist(),S_poles_RR_RV=[float(si[k])for k in ('RR_single_pole','RV_single_pole')],
          Fff=dict(pole_difference=float(err),subtracted_real=r0,subtracted_virtual=float(v0),total=ans,analytic=ref,scaled=dev),full_C=None)
    return out
if __name__=='__main__':
    (root/'results/v12ledger.json').write_text(json.dumps(dict(colors=cols,powers=[-4,-3,-2,-1],scope='Only Fff is finite and complete. S from existing singlet pole table. UV removed from RV once.',points=run()),indent=1)+'\n')
