"""Integrate additive lower-dimensional boundary terms independently of the hard box grid."""
from v20virt_full import *
def edge(z,part,n,m,ex,continuum=False):
    # A dummy axis for X, Y or phi is integrated exactly, unless we reproduce
    # the normalization in the original, uncorrected product rule.
    t,w=quadrature(n)
    (x,wx),(y,wy),(r,wr)=[(t**p,p*w*t**(p-1))for p in ex]
    nx,ny=(1.,1.)if continuum else (wx.sum(),wy.sum())
    if part in (2,3):
        xi=.5*(1+(1+np.sqrt(1-z))/np.sqrt(z))
        bend=np.arccos(-1/np.sqrt(1+xi*xi))/np.pi
        a,b=quadrature(m)
        phi=np.pi*np.r_[a*bend,bend+(1-bend)*a]
        wp=np.r_[b*bend,b*(1-bend)]
    else:
        phi=np.pi*(np.arange(2*m)+.5)/(2*m)
        wp=np.ones(2*m)/(2*m)
    px=part<5
    py=part<2 or part>=4
    zero=np.zeros(6)
    Ex=Ey=Eo=zero
    g=lambda key,x,y,r,phi: angular_data(z,part,x,y,r,phi,key)
    if px and py:
        l,a=g('corner',r*0,r*0,r,r*0)
        t=a(0,0)
        p=a(1,0);q=a(-1,0);w1=a(0,1)
        r0=(p-q)/2;r1=w1-t;r2=(p+q)/2-t;r3=a(1,1)-p-w1+t
        l=l[:,None]
        u=(l*l/8)*(t/2-l/6*(r0/4+r1/2)+l*l/24*(r2/8+r3/8))
        Eo=nx*ny*(wr@u)
    if px:
        Y,R,A=np.meshgrid(y,r,phi,indexing='ij')
        M=np.log(y)[:,None,None]
        s,a=g('soft',0*Y,Y,R,A)
        q=s[...,None]/4
        u=a(0);v=a(1);d=a(-1)
        k=q*(u-q*(v-d)/4+q*q*((v+d)/2-u)/3)
        if py:
            U=(l+2*M)/4
            k-=(U*(t+M*r1-U*(r0+M*r3)/2+U*U*r2/3))[:,:,None,:]
        Ex=nx*np.einsum('i,j,k,ijkl->l',wy/y,wr,wp,k,optimize=True)
    if py:
        X,R=np.meshgrid(x,r,indexing='ij')
        L=np.log(x)[:,None,None]
        if continuum:
            # Use the smaller of both daughter energies to avoid subtracting
            # two almost equal numbers inside ln(1-frac).
            ev,w=g('colraw',X,0*X,R,0*X)
            i,j=(part,2)if part<2 else (2,3)
            k,h=[a for a in range(4) if a not in (i,j)]
            s=lambda i,j: ev[...,idx(i,j)]
            H=s(k,h);B=s(i,k)+s(j,k);C=s(i,h)+s(j,h)
            z0=np.minimum(s(i,k),s(j,k))/B
            den=s(i,j)
            q=np.log(den*z0*(1-z0))[...,None]/2
            a=lambda t: (w/den)[...,None]*col(H,B,C,z0,np.log(den)+2*t)
        else:
            s,a=g('col',X,0*X,R,0*X)
            q=s[...,None]/2
        u=a(0);v=a(1)
        k=q*(u-q*(v-u)/2)
        if px:
            U=(l+4*L)/2
            k-=U*(t+L*r0+L**2*r2-U*(r1+L*r3)/2)
        Ey=ny*np.einsum('i,j,ijk->k',wx/x,wr,k,optimize=True)
    return np.stack([Ex,Ey,Eo])
def edgesum(z,n,m,ex,continuum=False):
    return np.array([edge(z,i,n,m,ex,continuum)for i in range(6)]).sum(axis=1)
def load(path):
    return json.loads((root/'results'/path).read_text(encoding='utf8'))
def trial():
    out={}
    for z in (.5,.25,.75):
        large=[]
        for n,m,ex in ((24,18,(1.6,1.2,3.)),(36,22,(1.7,1.2,3.4)),(44,24,(1.8,1.2,3.6))):
            u=edgesum(z,n,m,ex,True)
            large.append(dict(n=n,m=m,ex=ex,edges=u.tolist()))
            print(z,'edge',n,np.round(np.sum(u,axis=0),6),flush=True)
        res={}
        raw=[x for x in (root/'results').glob('v20virt_fg_*.json')if load(x.name)['z']==z]
        if z==.5:raw+=list((root/'results').glob('v20virt_pg_*.json'))
        for fn in sorted(raw,key=lambda p:load(p.name)['n']):
            d=load(fn.name)
            m,n=d['m'],d['n']
            v=edgesum(z,n,m,d['ex'])
            use=slice(-len(d['H4']),None)
            shift=(u-v)[:,use]
            source=fn.name
            if fn.name.startswith('v20virt_pg_'):
                source=f'v20virt_pguard_{n}.json'
            h4=np.array(load(source)['H4'])+shift.sum(axis=0)
            res[fn.name]=dict(n=n,m=m,source=source,edges=v.tolist(),correction=shift.tolist(),updated=h4.tolist())
            print(z,fn.name,np.round(shift.sum(axis=0),5),np.round(h4,6),flush=True)
        out[str(z)]=dict(continuum=large,grids=res)
    (root/'results/v20virt_pedge.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf8')
if __name__=='__main__':trial()
