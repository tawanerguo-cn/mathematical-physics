"""Apply the radial-boundary correction only to channels that explicitly split H5 exchange."""
from copy import deepcopy
from math import hypot,fsum,isclose
from v20threepoints import check,COLORS

def check_matrix(mat):
    for i,row in enumerate(mat):
        for j,v in enumerate(row):check(v,mat[j][i])
        for k in range(0,len(row),3):
            a,b,c=row[k:k+3]
            if abs(a+2*b+4*c)>2e-10*(1+abs(a)+2*abs(b)+4*abs(c)):
                raise ArithmeticError('exchange covariance does not annihilate LC')
def verify(doc,angles):
    if tuple(doc['angles'])!=tuple(angles)or tuple(doc['colors'])!=COLORS[:3]:raise ValueError('exchange order')
    n=len(angles);V=doc['covariance']
    if len(V)!=3*n or any(len(t)!=3*n for t in V):raise ValueError('exchange matrix shape')
    check_matrix(V)
    for i,z in enumerate(angles):
        p=doc['points'][str(z)]
        for a in ('total','old','shift'):
            x,y,t=p[a]
            check(x+2*y+4*t,0.)
        for k in range(3):
            m=3*i+k
            check(p['total'][k],p['old'][k]+p['shift'][k])
            check(V[m][m],p['stderr'][k]**2)
            for j in range(len(V)):
                check(V[m][j],doc['old_covariance'][m][j]+doc['shift_covariance'][m][j])
            for l in range(3):check(p['covariance'][k][l],V[m][3*i+l])

def attach(c,r,p,partial=False):
    """Always assemble H5_3g plus the current exchange value. Never add a shift to a corrected total."""
    i=COLORS.index(c)
    if i not in (0,1):raise ValueError(c)
    field='total'if i==0 else'FFA'
    prior=r['H5_exchange']
    check(r['H5'],r['H5_3g']+prior)
    check(r[field],r['H3']+r['H4']+r['H5'])
    current=p['total'][i];legacy=p['old'][i]
    eq=lambda a,b:isclose(a,b,rel_tol=1.e-11,abs_tol=2.e-8)
    state='corrected'if eq(prior,current)else'legacy'if eq(prior,legacy)else'earlier'
    if state=='earlier'and not partial:raise ValueError(('unexpected exchange value',c,r['z'],prior,legacy,current))
    d=deepcopy(r)
    d['H5_exchange']=current
    d['H5']=d['H5_3g']+current
    d[field]=fsum(d[k]for k in ('H3','H4','H5'))
    receipt=dict(input=prior,state=state,H5_exchange=current,applied=current-prior)
    if i==0:
        a=d['diagnostic']
        a.update(exchange_stderr=p['stderr'][i],random_stderr=hypot(p['stderr'][i],a['GG_stderr']))
        if state!='corrected':
            for k in ('lower_total','total_change','exchange_change'):
                if k in a:a[k+'_at_source']=a.pop(k)
    else:
        a=d['scramble_se']
        a.update(exchange=p['stderr'][i],combined=hypot(p['stderr'][i],a['no_exchange'][-1]))
        d['sources']['identity']='v20cmex_nine'
    return d,receipt

def apply(doc,angles,fff,middle,side,partial):
    verify(doc,angles)
    notes={}
    for z in angles:
        t=doc['points'][str(z)]
        notes[z]=dict(inputs={},exchange=t)
        for c,table in [('FFF',fff),('FFA',middle if z in middle else side)]:
            if z not in table:continue
            r=table[z]
            d,status=attach(c,r,t,partial)
            status['original_total']=r['total'if c=='FFF'else'FFA']
            status['original_H5']=r['H5']
            notes[z]['inputs'][c]=status
            table[z]=d
    return notes

def joint(doc,angles,base):
    """Correct full side H5 covariances from the unchanged gluon contribution."""
    C=doc['covariance']
    g=base.get('side_covariance_H5_3g')
    if not g:return {}
    order=g['order']
    ix=[3*angles.index(z)+j for z in order for j in range(3)]
    exchange=[[C[i][j]for j in ix]for i in ix]
    P=g['parts']['P'];G=g['parts']['GG']
    full=[[P[i][j]+G[i][j]+exchange[3*i+1][3*j+1] for j in range(len(order))]for i in range(len(order))]
    return dict(side_covariance_H5_FFA=dict(order=order,matrix=full,source='H5_3g + v20cmex_nine'),
        side_covariance_exchange=dict(order=[[z,c]for z in order for c in COLORS[:3]],matrix=exchange,source='v20cmex_nine'))
