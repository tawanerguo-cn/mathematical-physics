"""Two contractible loops of a mobile pin on a finite Moore–Read torus."""

import argparse
import json
import sys
from itertools import combinations
from pathlib import Path

# Import the existing theta implementation first. It sets BLAS threads to one
# before importing NumPy. Avoid writing a cache into the other topic's folder.
sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "Torus-zero-modes/checks/torus"))
import check_torus as theta
import numpy as np


N, L = 3, 7
TORUS = theta.TORI[1]
_, TAU, ALPHA, BETA = TORUS
FIXED, BASE = theta.PINS[:2]
RADIUS, DISK = 0.11, 0.24
STEPS = (16, 32, 64, 128, 256, 512, 1024)
BASIS = list(combinations(range(L), N))
HAS_ZERO = np.array([0 in occ for occ in BASIS])
I8 = np.eye(8)


def orbital_gram_error():
    """Check unit-normalized orbitals using measure dx dy and the LLL weight."""
    grid = np.arange(32) / 32 - 0.5
    points = [(x, y) for x in grid for y in grid]
    phi = (2 * L * TAU.imag)**0.25 * theta.jets(L, TORUS, points, 0)[0]
    return float(np.linalg.norm(phi.conj().T @ phi / len(points) - np.eye(L)))


def kernel(matrix):
    """Return an orthonormal kernel frame and the relative SVD gap, in batches."""
    _, s, vh = np.linalg.svd(matrix, full_matrices=True)
    s = s / s[..., :1]
    rank = int(np.count_nonzero(s.reshape(-1, s.shape[-1])[0] > 1e-8))
    for tol in (1e-8, 1e-11):
        np.testing.assert_equal(np.count_nonzero(s > tol, axis=-1), rank)
    frame = vh[..., rank:, :].conj().swapaxes(-2, -1)
    return frame, dict(rank=rank, min_kept=float(s[..., rank-1].min()),
                       max_dropped=float(s[..., rank].max()))


def loop_xy(sign):
    """z = z0 +/- r(1 - exp(i theta)), with z = x + tau*y."""
    t = 2 * np.pi * np.arange(STEPS[-1]) / STEPS[-1]
    dz = sign * RADIUS * (1 - np.exp(1j * t))
    dy = dz.imag / TAU.imag
    return BASE + np.column_stack([dz.real - TAU.real * dy, dy])


def moving_pin(points):
    rows = theta.jets(L, TORUS, points, 1)
    active = list(combinations(range(L), 2))
    spectators = list(combinations(range(L), N-2))
    return theta.lift(theta.minors(rows, active), active, spectators, BASIS)


def transport(frames):
    """Polar part of the next projection, including the link back to frame 0."""
    overlap = np.roll(frames, -1, axis=0).conj().swapaxes(1, 2) @ frames
    u, s, vh = np.linalg.svd(overlap)
    if s.min() < 0.9:
        raise ArithmeticError("Adjacent frames are too far apart")
    prefix = np.empty((len(frames)+1, 8, 8), dtype=complex)
    prefix[0] = I8
    for i, link in enumerate(u @ vh):
        prefix[i+1] = link @ prefix[i]
    return prefix, float(s.min())


def compare(a, b, base, initial, previous):
    ab, ba = b @ a, a @ b  # Labels refer to the order in which loops are walked.
    phase = np.vdot(ba, ab)
    phase /= abs(phase)
    end_ab, end_ba = base @ ab @ initial, base @ ba @ initial
    return dict(
        projective_distance=float(np.linalg.norm(ab - phase * ba) / np.sqrt(8)),
        unitarity_fro=[float(np.linalg.norm(w.conj().T @ w - I8)) for w in (a, b)],
        change_from_previous=None if previous is None else float(
            max(np.linalg.norm(w - old) for w, old in zip((a, b), previous)) / np.sqrt(8)),
        fidelity=float(abs(np.vdot(end_ab, end_ba))**2),
        n0_A_then_B=float(np.linalg.norm(end_ab[HAS_ZERO])**2),
        n0_B_then_A=float(np.linalg.norm(end_ba[HAS_ZERO])**2),
    )


def trajectory(order, coords, frames, prefixes, fixed_frame, initial):
    """Sample orbital-0 occupation every 16 fine links in the physical basis."""
    stride = STEPS[-1] // 64
    state = initial
    path = []
    for key in order:
        v = frames[key][::stride] @ prefixes[key][:-1:stride] @ state
        occupied = np.linalg.norm(v @ fixed_frame[HAS_ZERO].T, axis=1)**2
        path.extend(np.column_stack([coords[key][::stride], occupied]).tolist())
        state = prefixes[key][-1] @ state
    final = fixed_frame[HAS_ZERO] @ frames[order[-1]][0] @ state
    path.append([*BASE, float(np.linalg.norm(final)**2)])
    return path


def complex_pairs(a):
    return np.stack([a.real, a.imag], axis=-1).tolist()


def run():
    gram = orbital_gram_error()
    triples, pins = theta.contact_matrices(N, L, TORUS, 1)
    fixed = np.vstack([triples, pins[0][0]])
    v, fixed_gap = kernel(fixed)
    np.testing.assert_equal(v.shape, (35, 11))
    coords = {"A": loop_xy(1), "B": loop_xy(-1)}
    frames, gaps = {}, {}
    for key in coords:
        move = moving_pin(coords[key])
        frames[key], gaps[key] = kernel(move @ v)
        np.testing.assert_equal(frames[key].shape, (STEPS[-1], 11, 8))
        # Cross-check against the full 35-column stack at the common base.
        direct, _ = kernel(np.vstack([fixed, move[0]]))
        f = v @ frames[key][0]
        np.testing.assert_allclose(f @ f.conj().T, direct @ direct.conj().T, atol=1e-12, rtol=0)
        gaps[key]["max_pin_residual_fro"] = float(
            np.linalg.norm(move @ v @ frames[key], axis=(1, 2)).max())
    frames["B"][0] = frames["A"][0]  # same basepoint gauge for both loop products
    base = v @ frames["A"][0]
    initial = base[0].conj() / np.linalg.norm(base[0])  # normalized P0 |0,1,2>
    checks = dict(orbital_gram_fro=gram, fixed=fixed_gap, moving=gaps,
                  fixed_residual_fro=float(np.linalg.norm(fixed @ v)))
    residuals = [gram, checks["fixed_residual_fro"]]
    residuals.extend(gap["max_pin_residual_fro"] for gap in gaps.values())
    if max(residuals) > 1e-12:
        raise ArithmeticError(checks)

    refinements, previous = [], None
    for steps in STEPS:
        prefixes, links = {}, {}
        for key in coords:
            prefixes[key], links[key] = transport(frames[key][::STEPS[-1] // steps])
        a, b = prefixes["A"][-1], prefixes["B"][-1]
        row = compare(a, b, base, initial, previous)
        refinements.append(dict(steps_per_loop=steps, min_link_sv=min(links.values()), **row))
        previous = a, b
    if (max(max(r["unitarity_fro"]) for r in refinements) > 1e-10
            or row["change_from_previous"] > 2e-5 or row["projective_distance"] < 0.2):
        raise ArithmeticError("Unexpected transport or convergence", row)
    paths = {order: trajectory(order, coords, frames, prefixes, v, initial)
             for order in ("AB", "BA")}
    for order in paths:
        np.testing.assert_allclose(paths[order][-1][-1], row[f"n0_{order[0]}_then_{order[1]}"],
                                   rtol=0, atol=1e-12)
    model = dict(N=N, L=L, tau=[TAU.real, TAU.imag], alpha=ALPHA, beta=BETA,
                 fixed_xy=FIXED, base_xy=BASE, disk_radius=DISK, loop_radius=RADIUS,
                 center_offset_z={"A": RADIUS, "B": -RADIUS})
    return dict(model=model, checks=checks, refinements=refinements,
                trajectory_columns=["x", "y", "n0"], trajectories=paths, slaters=BASIS,
                base_frame=complex_pairs(base), U_A=complex_pairs(a), U_B=complex_pairs(b))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", type=Path, help="Save diagnostics, trajectories and raw matrices.")
    args = parser.parse_args()
    data = run()
    if args.json:
        args.json.write_text(json.dumps(data, allow_nan=False, indent=2) + "\n",
                             encoding="utf-8", newline="\n")
    for record in data["refinements"]:
        print(json.dumps(record, allow_nan=False))
