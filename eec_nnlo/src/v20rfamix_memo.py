"""Memoize exact, color-independent integrations of S,U,V used by the N=1 core."""
import json,sqlite3,zlib,hashlib
from pathlib import Path
from flint import fmpq as Q
from v20rfamix_ang import results

class Memo:
    def __init__(self,ring,count=None):
        self.C=ring
        h=hashlib.sha256()
        src=results.parent/'src'
        for m in ('v20rfamix_core','v20rfamix_fast','v20endFApoly','v20endFAvert','v20endFAred','v20endFAcore','v20stage'):
            h.update((src/(m+'.py')).read_bytes())
        self.code=h.hexdigest()
        self.path=results.parent/'build'/'v20rfamix_core.sqlite3'
        self.db=sqlite3.connect(self.path)
        self.db.execute('create table if not exists ray(ver text,k text,data blob,primary key(ver,k))')
        self.hit=self.miss=0
    def __call__(self,key,compute,check=False):
        b=self.db.execute('select data from ray where ver=? and k=?',(self.code,str(key))).fetchone()
        if b:
            self.hit+=1
            tab=json.loads(zlib.decompress(b[0]))
            v={i:(tuple(z),self.C.from_dict({tuple(e):Q(q)for e,q in p}))for i,z,p in tab}
            if check:assert v==compute()
            return v
        v=compute()
        self.miss+=1
        a=[[i,list(z),[[list(map(int,e)),str(q)]for e,q in p.terms()]]for i,(z,p)in v.items()]
        data=zlib.compress(json.dumps(a,separators=(',',':')).encode(),1)
        self.db.execute('insert or ignore into ray values(?,?,?)',(self.code,str(key),data))
        if self.miss%20==0:self.db.commit()
        return v
    def close(self):
        self.db.commit()
        self.db.close()
        print('memo',self.hit,self.miss,flush=True)
