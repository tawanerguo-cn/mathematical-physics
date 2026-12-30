from v19cover import audit,root,json
from v19angular import compute
from v19insert import symbol,mp
from v19forest import eval5,point,T,np
from v19eval import evaluate
def read(n):return json.loads((root/('results/v19'+n+'.json')).read_text())
def plain(d):return json.loads(json.dumps(d,default=str))
assert plain(audit())==read('cover')
assert plain(compute())==read('angular')
mix=read('mix')
assert mix['rows']==8412 and len(mix['tests'])==24 and not any(i for c,j,i in mix['tests'])
assert plain(symbol())==read('insert')['hard']
for doc in ['insert','col','extend']:
    a=read(doc)['points']
    assert len(a)==10 and max(float(t['scaled'])for t in a.values())<1.e-8
mp.dps=35
z='0.50'
for i,row in enumerate(evaluate(z,16,'.015')):
    x=read('insert')['points'][z]['D'][i]
    y=read('col')['points'][z]['values'][i]
    v=[0,0]+read('extend')['points'][z]['values'][i]
    assert max(abs(t-mp.mpf(a)-mp.mpf(b)-mp.mpf(c))/(1+abs(t))for t,a,b,c in zip(row,x,y,v))<1e-13
Y=read('flag')
assert max(max(w['relative'])for w in Y if w['t']==.005)<.00021
for e,A in [({4:1e-4},{3:(0,1e-4)}),({3:1e-4,4:1e-4},{3:(0,1e-4),4:(0,1e-4)})]:
    v=eval5(point(e,A),T('.137'))
    assert max(abs(v[-1]))/max(abs(v[0]))<.0011
print('v19 exponential soft subtraction, angular flags and direct pole checks passed')
