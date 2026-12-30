"""Check regularity at a soft quark x=0 by exact endpoint valuations of the summed kernel."""
from v20mixtri_kernel import t,kernel
from collections import Counter
def audit(hard=False):
    N,D=kernel()
    r,s,q,u=t.x,t.y,t.u,t.v
    X=1+r+s
    m=max(int(p[5]+p[6])for p,w in N.terms())
    out={}
    for i in range(3):
        f=[t.I,t.I,t.I]
        f[i]=q*q;f[(i+1)%3]=1+q*q-2*q*u
        A,B,C=(r*f[0],s*f[1],r*s*f[2])if hard else (r*f[0],r*s*f[1],s*f[2])
        p=sum((w*A**int(j[2])*B**int(j[3])*C**int(j[4])*r**int(j[6]if hard else j[5])*X**int(m-j[5]-j[6])for j,w in N.terms()),t.O)
        rows={}
        corners=[(1,0,0),(0,1,0),(0,0,1),(1,1,0)]
        if i==0:corners.append((0,2,1))
        if i==(1 if hard else 2):corners.append((2,0,1))
        for a,b,c in corners:
            u0=min(int(j[0])*c+int(j[5])*a+int(j[6])*b for j,w in p.terms())
            mass=min(a+2*c*(i==0),b+2*c*(i==(1 if hard else 2)))
            power=u0-2*b+2*c-2*c*(1+(i==2))-2*mass
            tilt=2*b+c*(1+(i==2))-2*mass
            if hard:power-=2*a+2*min(a,b);tilt+=2*a
            assert power>=0 and (power>0 or (tilt>0 and (hard or a==0)))
            rows[str((a,b,c))]=[power,tilt]
        out[i]=rows
    return out
if __name__=='__main__':print(audit(),audit(True))
