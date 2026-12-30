"""Compare both moving poles with the projective transfer of the 12,23 chain."""
import json
from v20rfthirteen import solve,cases,results
from v20rfthirteen_split import fragments
from v20rfthirteen_chain_test import equal

def check():
    key,G=next(v for i,v in enumerate(cases())if i==115)
    bank=json.loads((results/'v20rfthirteen_moving_115.json').read_text('utf8'))
    for sub,T in fragments(key,{6:G[6]}):
        ref=solve(sub,T,M='chain' if sub[-1]==(7,)else None,show=True)
        equal(bank[str((sub[-1],6))],ref['b']['6'])
        print('projective comparison',sub,len(T[6]),ref['method'],'equal',flush=True)

if __name__=='__main__':check()
