"""Run one single-core worker at a time and preserve finished colour leaves."""
from pathlib import Path
import json,subprocess,sys

here=Path(__file__).resolve().parent


def pending():
    import v20rthree_zero as Z
    tasks=[]
    for key,d in sorted(Z.orbits().items(),key=lambda t:(t[1]["cost"],t[0])):
        obj=Z.current(key)
        if obj and obj["complete"]:
            continue
        leaf=key in (58,131,159) or bool(obj and obj.get("partial",{}).get("leaves"))
        tasks.append((key,leaf))
    return tasks


def run():
    todo=json.loads(subprocess.check_output([sys.executable,str(Path(__file__).resolve()),"--pending"],
                                            text=True,encoding="utf8"))
    failed=[]
    for key,leaf in todo:
        if not leaf:
            with subprocess.Popen([sys.executable,str(here/"v20rthree_zero.py"),str(key)],
                                  stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,
                                  encoding="utf8")as child:
                dense=False
                for line in child.stdout:
                    if line.startswith("deferred dense"):
                        dense=True
                    print(line,end="",flush=True)
                status=child.wait()
            if not status:
                continue
            if not dense:
                failed.append(key)
                continue
        code=subprocess.call([sys.executable,str(here/"v20rthree_isolate.py"),str(key)])
        if code:
            failed.append(key)
    if failed:
        raise ArithmeticError(("unresolved orbits",failed))
    subprocess.run([sys.executable,str(here/"v20rthree_total.py"),"--mask-only"],check=True)


if __name__=="__main__":
    if sys.argv[1:]==["--pending"]:
        print(json.dumps(pending()))
    else:
        run()
