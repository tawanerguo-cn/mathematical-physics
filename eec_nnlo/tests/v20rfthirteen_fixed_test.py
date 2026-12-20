"""Check the reflected 03/12 primitive with a fixed S5 denominator."""
from v20rfthirteen import json,results,cases,solve
from v20rfthirteen_primitive import solve as primitive
from v20rfthirteen_chain_test import equal

def check():
    table=json.loads((results/'v20rfthirteen_rows.json').read_text('utf8'))
    for i,(key,data)in enumerate(cases()):
        if i==37:
            row=next(t for G in data.values()for t in G if not t[0]and t[2][0]==-2 and t[2][1]+t[2][4]==3)
            print('double pole, cubic numerator',row,flush=True)
            sample={0:[row]}
            value=primitive(key,sample)
            ref=solve(key,sample,show=True)
            equal(value,ref['b']['0'])
            print('fixed denominator, double angular pole equal',flush=True)
        if i==46:
            sample={3:data[3]}
            value=primitive(key,sample)
            equal(value,table[str(i)]['b']['3'])
            print('repeated S5',i,len(sample[3]),'equal',flush=True)
            break
if __name__=='__main__':check()
