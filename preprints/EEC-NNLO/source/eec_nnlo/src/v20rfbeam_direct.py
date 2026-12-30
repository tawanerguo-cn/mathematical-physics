"""The separate 222-row descendant of (7,13,15) whose mass 13 has cancelled."""
from v20rfbeam import *
from v20rfamix_base import rows
def main():
    grouped=defaultdict(list)
    for I,J,l,V in rows('direct'):
        if I!=(7,15):continue
        assert J==(13,13) and l==1
        for c,m,x,d,a,t,r in V:
            if tuple(i for i,u in enumerate(d)if u<0)!=P2:continue
            assert r==0 and degree(I,J,x)==-1
            grouped[c].append([m,x,d,a,t,r])
    counts={c:len(x)for c,x in grouped.items()}
    assert counts=={0:53,1:77,2:92}
    items={}
    for c,V in grouped.items():
        key=(-1,(7,15),(13,13),P2,c)
        stats,L=reduce(key,V,1)
        items[str(c)]=dict(key=key,**stats,rows=L,input_sha256=fingerprint(key,V))
    values=evaluate_block('plain',items)
    vals={k:dict(zip(powers,v))for k,v in values.items()}
    out=dict(scope='Separate 7,13,15 descendants, direct I=(7,15), J=(13,13), p=02 only. K units. Not included in the 19957-row v20rfbeam sum.',
        order=1,counts=counts,powers=powers,b=vals,spectrum_b={k:{p:v/16 for p,v in row.items()}for k,row in vals.items()},rows=items)
    print(counts,vals,flush=True)
    save('_direct',out)
if __name__=='__main__':main()

