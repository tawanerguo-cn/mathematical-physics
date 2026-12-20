"""Check which weights of the endpoint system are reached by the apparent lead."""
from v20jric_lastend import *
def run():
    K=Vtable(1)
    data=json.loads(vpath('v',1).read_text(encoding='utf8'))
    vals=[s.expand(sum(s.Rational(v[0])*row[i]for i,g,v in data['rows']if Q(v[0])))for row in K]
    print('leading',vals,flush=True)
    Vtable(2)
if __name__=='__main__':run()
