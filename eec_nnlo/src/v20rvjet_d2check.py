"""Compare both complete detector 01 integrations with the corrected H kernel."""
from v20rvjet_assembly import A3,fetch,s
def check():
    name='v20rvjet_d2c_alt'
    a=A3(fetch(name))
    assert not a[-6]and not a[-5]
    assert all(str(x)=='G01111M'for v in a.values()for x in v.free_symbols)
    D=A3(fetch('v20rvjet_d2'))
    assert a==D,{k:s.expand(v-D[k]) for k,v in a.items() if v!=D[k]}
    print('both orderings agree')
    print(a)
if __name__=='__main__':check()

