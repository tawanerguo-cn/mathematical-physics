"""Integer valuations before evaluation. The signed direction is an odds limit."""
from v20cmab_geometry import *
from collections import Counter
@lru_cache(None)
def values(tag,u):
    T=data(tag)
    h=np.array(u,dtype=np.int32)
    def val(k):
        e,c,t=T[k]
        return int(np.min(e@h)-np.minimum(0,h)@np.asarray(t['deg']))
    out={}
    for k,(_,_,v)in T.items():
        if 'den' in v:out[k]=val(k)-sum(n*val(t)for t,n in v['den'])
    return out
@lru_cache(None)
def ppden():return json.loads((RDIR/'P_den.json').read_text())
@lru_cache(None)
def valuation(kind,axis):
    bits=tuple(int(a<0)for a in axis)
    m=tuple(map(abs,axis))
    K,p,U=atoms(kind,bits)
    e={k:v.val(m)for k,v in K.items()}
    J=sum(m)-1
    g=max(axis[0],0);d=g-axis[0];r=max(axis[1],0);o=r-axis[1]
    t=max(axis[2],0);s=t-axis[2];l=max(axis[3],0);h=l-axis[3]
    a,b,A,B,X,Y,G,S,u=[e[z]for z in ('a','b','A','B','X','Y','G','S','u')]
    if kind=='P':
        common=J+3*t+2*d+S+G-X-Y-l
        m3,m4,m6=e['m3'],e['m4'],e['m6']
        C=e['C34']
        M=dict(am=a,bm=b,au=e['au'],bu=e['bu'],A=A,B=B,m=u,W=S,y=Y,c26=A+e['L26'],c53=B+e['L53'],gram=2*t+2*d,d4=e['d4'])
        shift={'S3':-m3,'S4':-m4,'S6':-m6,'J3161':-e['C36'],'J3141':-C,
               'J3142':min(m3,C+m4-e['d4'])-2*C,'J3241':min(m4,C+m3-e['d3'])-2*C}
        O={k:c+common-sum(M[f]for f in ppden()[k])+shift.get(k[2:],0)for k,c in values('P',axis).items()}
        return [min(v for k,v in O.items()if k[:2]==n)for n in ('pp','pg')]
    q=kind=='q'
    dz=t+g+min(s,d+r)
    dx=g+S+2*t+r+o
    U0=t+min(s+min(g,d+o),t+g+d+r)
    ra={'avg':min(A+U0,2*dz,dx)-X-t,'zz':min(2*dz,dx)-X-t,'xx':dx-X-t,
        'cx':dz+S+G-3*(t+d)-X-t}
    tz={'avg':u,'zz':u+g}
    common=J+t+2*d-g
    shift=dict(S6=-(7 if q else 5)*e['md'],S4=-(5 if q else 1)*e['me'],J4161=-e['co'])
    if not q:
        c=e['cs'];D=e['dD'];E=e['dE'];md=e['md'];me=e['me']
        shift.update(J3141=-c,J3142=min(me-c-E,md-2*c,me+D-3*c),J3241=min(me-2*c,md+E-3*c))
    ans=[100,100]
    for key,k in ra.items():
        for name,v in values(kind+'_'+key,axis).items():
            z=v+common+shift.get(name,0)
            ans[0]=min(ans[0],k+z+(h if q and name!='B0' else 0))
            if q and key in tz and name!='B0':ans[1]=min(ans[1],tz[key]+z)
    return ans if q else ans[:1]
def info(k,z):
    bits,M,mass,e=z
    vals=[valuation(k,tuple((-1)**b*j for b,j in zip(bits,row)))for row in M]
    return [list(v)for v in zip(*vals)]
def check():
    for k in ('P','q','g'):
        t=Counter()
        for j,z in enumerate(charts(k)):
            for col,x in enumerate(info(k,z)):
                for i,(a,m)in enumerate(zip(x,z[2])):
                    if a<0:
                        u=tuple((-1)**b*j for j,b in zip(z[1][i],z[0]))
                        t[col,u,a,m]+=1
            if j in [58,43,24,66]:print(k,j,z[:3],info(k,z))
        print(k,t)


@lru_cache(None)
def virtualval(axis):
    bits=tuple(int(a<0)for a in axis)
    m=tuple(map(abs,axis))
    K,p,U=atoms('H',bits)
    e={k:v.val(m)for k,v in K.items()}
    J=sum(m)-1
    g=max(axis[0],0);d=g-axis[0];r=max(axis[1],0);o=r-axis[1]
    t=max(axis[2],0);s=t-axis[2]
    a,b,A,B,X,Y,G,S,u=[e[z]for z in ('a','b','A','B','X','Y','G','S','u')]
    dz=t+g+min(s,d+r)
    dx=g+S+2*t+r+o
    U0=t+min(s+min(g,d+o),t+g+d+r)
    ra={'avg':min(A+U0,2*dz,dx)-X-t,'zz':min(2*dz,dx)-X-t,'xx':dx-X-t,
        'cx':dz+S+G-3*(t+d)-X-t}
    tz={'avg':u,'zz':u+g}
    common=J+t+2*d-g
    out=[100]*4
    # At g=1 with t generic the dilogarithm and log differences
    # in the triangle numerator each vanish with 1-g.
    tri_den=t+d-int(axis==(-1,0,0))
    for key,v in values('H',axis+(0,)).items():
        c=v+common-(tri_den if key[-1]=='5'else 0)
        h=key[:-1]
        if h=='avg':out[0]=min(out[0],c+S+G-X-Y)
        out[1]=min(out[1],c+ra[h])
        if h in tz:out[2]=min(out[2],c+tz[h])
    out[3]=common+S+G-X-Y+min(G-2*a,G-2*b,S-a-b)
    return out
def virtualinfo(z):
    bits,M,mass,e=z
    vals=[virtualval(tuple((-1)**b*j for b,j in zip(bits,row)))for row in M]
    return [list(v)for v in zip(*vals)]
if __name__=='__main__':check()
