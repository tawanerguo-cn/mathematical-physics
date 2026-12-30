"""Optional reproduction of the search. The verifier needs only python-flint."""
import os
for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from scipy.linalg import qr
from verify import BITS, ROOT, build, ctx, generators, json, comb, verify, star


def choose(n):
    ctx.prec = BITS
    blocks = build(n)
    d = comb(2*n+1, n)
    a = np.zeros((len(blocks[0]), d), dtype=complex)
    for i, row in enumerate(blocks[0]):
        for j, z in row.items():
            a[i,j] = complex(z)
    a /= np.maximum(np.linalg.norm(a, axis=1, keepdims=True), 1e-100)
    ri = qr(a.T, mode="economic", pivoting=True)[2][:d-8]
    ci = qr(a[ri], mode="economic", pivoting=True)[2][:d-8]
    data = dict(rows=ri.tolist(), cols=ci.tolist())
    g = generators(n, blocks, data["rows"], data["cols"])
    basis = []
    labels = []
    words = []
    def append(x):
        x = x/np.linalg.norm(x)
        words.append(x)
        for _ in range(2):
            for u in basis:
                x = x-u*np.vdot(u,x)
        basis.append(x/np.linalg.norm(x))
    for w in g:
        append(np.array(w.tolist(), dtype=complex))
    while len(words)<64:
        Q = np.array(basis).reshape(-1,64).T
        indices = [(i,j) for j in range(len(words)) for i in range(j)]
        X = np.array([words[i]@words[j]-words[j]@words[i] for i,j in indices])
        X = X.reshape(-1,64).T
        X /= np.maximum(1e-9,np.linalg.norm(X,axis=0,keepdims=True))
        Z = X - Q @ (Q.conj().T@X)
        scores = np.linalg.norm(Z, axis=0)
        idx = int(np.argmax(scores))
        i,j = indices[idx]
        labels.append([i,j])
        append(words[i]@words[j]-words[j]@words[i])
    data["brackets"] = labels
    print(n, scores[idx],len(set(tuple(v) for v in labels)))
    return data


if __name__ == "__main__":
    data = {}
    for n in (3,4):
        data[str(n)] = choose(n)
        verify(n,data)
    (ROOT/"choices.json").write_text(json.dumps(data,indent=1)+"\n", encoding="utf-8")
