"""Cross-check scalar pentagons before any pinching, through [b^1]."""
from pathlib import Path
import json
import sympy as s
res=Path(__file__).resolve().parents[1]/'results'
def j(a):return json.loads((res/('v20'+a+'.json')).read_text(encoding='utf8'))
def rowterms(L):return [s.expand(sum(s.sympify(t.get(str(i),'0'))for t in L))for i in range(-6,2)]
def pv(name):
 D=j('penraw_'+name)
 return rowterms([q['b'] for q in D.values()])
def prev(c,es):
 return rowterms([q['A3_RV_b'] for q in j('jpent_lower33')['terms'] if q['color']==c and tuple(q['E'])in es])
powers=list(range(-6,2))
def old(t):return [s.sympify(j('jpent_'+t)[str(i)])for i in powers]
def L(c,I):
 a=[j('pentail_'+c+'_'+str(d)+str(n)+'_7')['b']for n in range(3)for d in I]
 return [s.expand(sum(s.sympify(t[str(i)])for t in a))for i in powers]
def add(*w):return [s.expand(sum(v))for v in zip(*w)]
def mul(q,w):return [s.expand(v*q) for v in w]
def diff(r,t):return add(r,mul(-1,t))

def modes():
 for c in ('FFF','FFA','FAA'):
  yield c,'Fall' if c=='FFF' else c,[(3,11),(3,9,11),(3,10,11)],'cut'+c,None
  yield c,'X'+c,([(5,13)] if c=='FFF'else [(5,13),(5,9,13),(5,12,13)]),'Xcut_'+c,'Xt13_'+c
  if c!='FFF':yield c,'double'+c,[(3,3,11)],'cutdouble'+c,None

def recompute():
 from v20penraw import jobs
 from v20pentail import write
 for c,raw,keys,cut,tail in modes():
  jobs(raw,c,keys)
  jobs(cut,'cut_'+c,keys,todo=(1,))
  if tail:jobs(tail,'t13_'+c,keys,todo=(0,2))
 for d in range(3):
  for k in range(3):
   write('FAA',d,k,7)
   if d==1:write('FFF',d,k,7)
 for k,e in enumerate(next(modes())[2]):jobs('F'+str(k),'FFF',[e])

def check():
 out=[];changed=set()
 for c,raw,es,cut,tail in modes():
  for tag,count in ((raw,5),(cut,1),(tail,4)):
   if not tag:continue
   T=j('penraw_'+tag)
   assert len(T)==count
   for t in T.values():
    assert not t['bad']and not s.sympify(t['b'].get('-7','0'))
    assert t['es']==list(map(list,es))and '1'in t['b']
  for e in es:changed.add((c,e))
  x=pv(raw)
  u=add(pv(cut),pv(tail)if tail else [0]*8)
  w=prev(c,es)
  d=diff(diff(x,u),w)
  assert not any(d),(c,raw,d)
  out.append(dict(color=c,E=list(map(list,es)),keys=[raw,cut,tail],
    unpinched=list(map(str,x)),pentagon_tail=list(map(str,u)),
    reduced=list(map(str,w)),difference=list(map(str,d))))
 assert len(changed)==18 and changed=={(c,tuple(e))for c,e,q in j('jpent_delta11')['changed']}
 R=diff(L('FFF',[1]),mul(2,L('FAA',[1])))
 U=L('FAA',[0,1,2])
 assert R==old('rpole')and U==old('last')
 assert pv('Fall')==add(*[pv('F'+str(i))for i in range(3)])
 return dict(normalization='A3_RV, b=-epsilon',powers=powers,colors_times_E=len(changed),
             groups=out,tail_rpole=list(map(str,R)),tail_last=list(map(str,U)))

if __name__=='__main__':
 import sys
 if '--recompute' in sys.argv:recompute()
 doc=check()
 if '--write' in sys.argv:
  (res/'v20penraw_check.json').write_text(json.dumps(doc,indent=2)+'\n',encoding='utf8')
 else:assert doc==j('penraw_check')
 print(len(doc['groups']),doc['colors_times_E'],'all zero')
