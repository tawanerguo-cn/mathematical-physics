"""Independently verify the old/new exchange branch and all nine covariance blocks."""
from v20ninepair_base import single
if __name__=='__main__':single()
from v20nine import Z,RES,read,check
from v20ninepair_exchange import attach,verify,joint

def run():
    load=lambda f:read(f+'.json',{})
    doc=load('v20cmex_nine')
    verify(doc,Z)
    F=load('v20nine_FFF'if (RES/'v20nine_FFF.json').is_file()else'v20ninepure_progress')
    A=load('v20mixnine')
    other=load('v20mixnine_corrected')if (RES/'v20mixnine_corrected.json').is_file()else {}
    J=joint(doc,Z,A)['side_covariance_H5_FFA']
    for z in Z:
        k=str(z);v=doc['points'][k]
        for i,(c,t,f)in enumerate([('FFF',F,'total'),('FFA',A,'FFA')]):
            u,status=attach(c,t['points'][k],v)
            again,s=attach(c,u,v)
            assert s['state']=='corrected'and not s['applied']
            check(u[f],again[f])
            check(u['H5'],u['H5_3g']+v['total'][i])
            if status['state']=='legacy':check(status['applied'],v['shift'][i])
            if c=='FFA':
                se=u['scramble_se']['combined']
                if z in J['order']:
                    h=J['order'].index(z)
                    check(se**2,J['matrix'][h][h])
                if k in other.get('points',{}):
                    ref=other['points'][k]
                    check(ref['H5'],u['H5'])
                    check(ref['scramble_se']['combined'],se)
        print(z,'verified once and twice',flush=True)
    print('independent updated FFA archive rows',len(other.get('points',{})),flush=True)
if __name__=='__main__':run()
