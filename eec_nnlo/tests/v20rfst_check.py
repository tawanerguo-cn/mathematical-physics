from v20rfst import *
from v20rfseven_guard import install
install(970);ctx.cap=15
S,D,E=prepare(191,0,True)
order=(2,4,0,6,7,3,8)
y=engine(D,E,order)
db=json.loads(fname(191,0).read_text(encoding='utf8'))
old=next(iter(db['phases'].values()))
H,F=surface(S,D,E)
P=order0(H,tuple(i for i in S.active if i!=3))
q=engine(H,F,P,1)
r=engine(H,F,P,0);assert not r
def delta(a,b):return total([a,{j:'-('+v+')'for j,v in b.items()}])
z=total([y,q]);assert not delta(z,old['b'])
out=dict(id=191,c=0,source='v20rfring_191_0.json',order=order,face_order=P,
         terms=len(E),face=len(F),raw=y,div=r,correction=q,b=z,
         raw_difference=delta(y,old['raw']),difference=delta(z,old['b']))
(results/'v20rfst_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
print('delta',out['difference'])
