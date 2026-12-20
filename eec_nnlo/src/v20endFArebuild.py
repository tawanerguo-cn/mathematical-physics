"""Reconstruct the three leading colors of the 60-63 block.

Use a clean results directory for a fresh derivation. By default this entry
point reuses each complete sector, so a packaged calculation can be checked
without regenerating the large intermediate rational tensors.
"""
import sys
import gc
from v20jet4 import results
from v20endFAmain import previous,run
from v20endFAred import red1
from v20endFAtransport import integrate

def plain(colors):
    for c in colors:
        for i in (60,61,62,63,1060,1062,1063):
            if (results/f'v20endFAcore_{i}_{c}.json').exists():continue
            if not (results/f'v20endFAred_{i}_{c}.json').exists():red1(i,c)
            integrate(i,c)
            gc.collect()

def angular(colors):
    from v20endFAmain import evaluate4,vertical,runh,formwords,exact
    for c in colors:
        for t in range(4 if c==0 else 3):
            for i in previous(c,t):
                if (results/f'v20endFApoleexact_{i}_{t}_{c}.json').exists():continue
                for label,op in (('pole',evaluate4),('vert',vertical),('hor',runh),('word',formwords),('poleexact',exact)):
                    path=results/f'v20endFA{label}_{i}_{t}_{c}.json'
                    if not path.exists():op(i,t,c)
                    gc.collect()
            if not (results/f'v20endFApoleexact_763_{t}_{c}.json').exists():run(c,t)
            gc.collect()

def faces(colors):
    from v20endFAres import evaluate
    from v20endFAmixW import allvalues
    import json
    for c in colors:
        for p in (0,1):
            if not (results/f'v20endFApoleexact_{780+p}_1_{c}.json').exists():
                t=evaluate(c,p)
                if p==0:assert not any(t)
                gc.collect()
        path=results/f'v20endFAmixW_{c}.json'
        if not path.exists():
            data=allvalues(c)
            path.write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')

def assemble(colors):
    from v20endFAcollect import save
    for c in colors:save(c)

if __name__=='__main__':
    functions={'plain':plain,'angular':angular,'faces':faces,'assemble':assemble}
    commands=sys.argv[1:] or list(functions)
    for cmd in commands:
        if cmd not in functions:raise SystemExit('Choose from '+', '.join(functions))
        functions[cmd](range(3))
