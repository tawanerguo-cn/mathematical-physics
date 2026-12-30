"""Replay only the pinned, public Seidel--Tang v0.2 checks in a fresh Colab CPU VM."""
from pathlib import Path
import os, hashlib, subprocess, sys, json, zipfile, traceback, datetime
base = Path('/content/verify-st02')
src = Path('/content/Seidel-Tang-v0.2.zip')
wit = base/'calm17h.npz'
root = base/'published'
envdir = base/'py312'
work = base/'work'
def check(p, size, hexdigest):
    if p.stat().st_size != size:
        raise ValueError(f'wrong size {p.name}: {p.stat().st_size} vs {size}')
    with p.open('rb') as f:
        actual = hashlib.file_digest(f,'sha256').hexdigest()
    if actual != hexdigest:
        raise ValueError(f'wrong digest {p.name}: {actual}')
    print(p.name, size, actual, flush=True)

def run(*args, **kw):
    print('>', *map(str, args), flush=True)
    subprocess.run(list(args),check=True,stdin=subprocess.DEVNULL,**kw)

def replay():
    check(src,8125711,'6bece0d974a66db16f33489660a8e4bd47a0f4236a3092b5042bbe1172074f3e')
    check(wit,651025906,'7da59a876fa9947b12741aed4c3088c736ab157a4cdddbdb122da345265714ca')
    root.mkdir(exist_ok=True)
    with zipfile.ZipFile(src) as z:
        for info in z.infolist():
            if (info.external_attr >> 16) & 0o170000 == 0o120000 or not (root/info.filename).resolve().is_relative_to(root.resolve()):
                raise ValueError('Unsafe entry')
        z.extractall(root)
    repo=root/'aseidelusa-fermionic-moore-read-gap-af77f55'
    run('sha256sum','--check','--strict','--quiet','SHA256SUMS',cwd=repo)
    if not Path('/usr/include/gmpxx.h').exists():
        a=['apt-get','install','-y','--no-install-recommends','libgmp-dev']
        if subprocess.run(a).returncode:
            run('apt-get','update','-qq')
            run(*a)
    if not (envdir/'bin/python').exists():
        run('uv','venv','--python','/usr/bin/python3.12',envdir)
    run('uv','pip','install','--only-binary',':all:','--python',envdir/'bin/python','-r',repo/'requirements.txt')
    work.mkdir(exist_ok=True)
    os.chown(work,65534,65534)
    os.chmod(work,0o700)
    os.chmod(base,0o755)
    os.chmod(wit,0o644)
    args=['setpriv','--reuid=65534','--regid=65534','--clear-groups','--no-new-privs']
    environ={'PATH':str(envdir/'bin')+':/usr/bin:/bin','HOME':str(work),'TMPDIR':str(work),
             'LANG':'C.UTF-8','LC_ALL':'C.UTF-8','PYTHONDONTWRITEBYTECODE':'1'}
    run(*args,'python','-c','import sys, numpy, scipy, flint; print(sys.version,numpy.__version__,scipy.__version__,flint.__version__)',cwd=repo,env=environ)
    run(*args,'bash','verify.sh',wit,'2',cwd=repo,env=environ)

if __name__ == '__main__':
    def utc():
        return datetime.datetime.now(datetime.timezone.utc).isoformat()
    stamp=utc()
    print('Replay started UTC',stamp,flush=True)
    success=False
    try:
        replay()
        success=True
    except Exception:
        traceback.print_exc()
    finally:
        status={'success':success,'started_at':stamp,'ended_at':utc()}
        print(json.dumps(status),flush=True)
        (base/'result.json').write_text(json.dumps(status))
    sys.exit(0 if success else 1)
