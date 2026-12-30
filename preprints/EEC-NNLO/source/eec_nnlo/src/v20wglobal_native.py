"""Single-scale root charts for the (7,13) terms with no integer W pole."""
from v20wglobal_leaf import g,find,cleanup,getset,results
from v20rfguard import guard
import json

def chart(first,second):
    x,y,r,s,a,d,c=g[:7]
    W=[x+y+r+s,x+y+r,x+r+s]
    V=(0,1,2,3)
    if first!='Z':
        k=d if first=='K'else 0
        X=x*(1+a)+y*(1+k)
        W.extend((X,X+r*(1+a)*(1+k)))
        V+=(4,5)if first=='K'else(4,)
    if second=='P':
        W.append(x+r)
    else:
        Y=x+r+(x if second=='L'else r)*c
        W.extend((Y,Y+s*(1+c)))
        V+=(6,)
    return getset(W),V,(0,1,2,3)

def routes():
    for first in ['A','K','Z']:
        for second in ['P','L','M']:
            yield first+second,chart(first,second)
    y,s=g[:2]
    yield 'joint',(getset([1+y,1+s,1+y+s]),(0,1),())

def run():
    plans={}
    for kind,(K,V,G)in routes():
        w=find(K,V,G,1)if G else dict(slots=V,gauge=None,path='ab')
        assert w is not None,kind
        plans[kind]=w
        cleanup()
        print(kind,w['path'])
    (results/'v20wglobal_native.json').write_text(json.dumps(plans,separators=(',',':'))+'\n',encoding='utf8')
if __name__=='__main__':
    guard(830)
    run()
