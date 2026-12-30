"""Run with python ward.py (NumPy only). All calculations are in memory.

Finite tori with t=1, U=0 for paper 08, Sections 2.1 and 3.2. The response
uses two filled negative bands (one per spin, ell=0), with the flat and
positive bands empty. These checks do not test the interacting spectral
flow or establish a thermodynamic stiffness at interior filling.
"""

import numpy as np


def shifts(L):
    cells = np.arange(L * L).reshape(L, L)
    return np.array([np.eye(L * L)[np.roll(cells, -1, i).ravel()] for i in range(2)])


def intercell(S, weights):
    """Row z, column z+e_i in edge block i. Weights are indexed by bond origin."""
    return np.hstack(weights[:, :, None] * S)


def hopping(D):
    m = D.shape[0]
    return np.block([[np.zeros((m, m)), D], [D.conj().T, np.zeros((2 * m, 2 * m))]])


def flat_frame(S, r, A):
    """Construct V_0 on the two edge sublattices for arbitrary real bond phases."""
    m = S.shape[1]
    eye = np.eye(m)
    D = np.hstack((eye, eye)) + r * intercell(S, np.exp(1j * A))
    energies = np.linalg.eigvalsh(hopping(D))
    np.testing.assert_allclose(energies[m:2 * m], 0, atol=1e-12)
    gap = min(-energies[m - 1], energies[2 * m])
    if not gap >= np.sqrt(2) * (1 - r) - 1e-12:
        raise ArithmeticError(f"dispersive gap too small: {gap}")

    P = np.eye(2 * m) - D.conj().T @ np.linalg.solve(D @ D.conj().T, D)
    F = np.vstack((eye, -eye)) / np.sqrt(2)
    values, vectors = np.linalg.eigh(F.T @ P @ F)
    if not values[0] >= ((1 - r) / (1 + r))**2 - 1e-12:
        raise ArithmeticError("flat-frame overlap bound failed")
    V = P @ F @ (vectors / np.sqrt(values)) @ vectors.conj().T
    np.testing.assert_allclose(D @ V, 0, atol=1e-11)
    np.testing.assert_allclose(V.conj().T @ V, eye, atol=1e-11, rtol=0)
    return V


def check_bands():
    rng = np.random.default_rng(41942)
    errors = []
    for L in (2, 3, 4, 5):
        S = shifts(L)
        for r in (0.01, 0.4, 0.99):
            A = rng.normal(size=(2, L * L))
            chi = rng.normal(size=L * L)
            V = flat_frame(S, r, A)
            shifted = flat_frame(S, r, A + chi - S @ chi)
            phase = np.exp(1j * chi)
            expected = np.tile(phase, 2)[:, None] * V * phase.conj()
            errors.append(np.linalg.norm(shifted - expected))
    np.testing.assert_allclose(errors, 0, atol=1e-11)
    print(f"{len(errors)} nonuniform fields: max frame covariance error {max(errors):.3e}")


def check_response(L):
    m, r = L * L, 0.6
    q = np.array([1, -1]) * (2 * np.pi / L)
    angles = q @ np.indices((L, L)).reshape(2, m)
    # Order the four real fields as C_x, C_y, S_x, S_y.
    axes = np.eye(2)[:, :, None]
    fields = np.concatenate((axes * np.cos(angles), axes * np.sin(angles)))
    S = shifts(L)
    intra = np.tile(np.eye(m), (1, 2))

    def energy(A):
        D = intra + r * intercell(S, np.exp(1j * A))
        return -2 * np.linalg.svd(D, compute_uv=False).sum() / m

    # Independently differentiate the occupied energy sum of the 3m-site matrix.
    e, v = np.linalg.eigh(hopping(intra + r * np.hstack(S)))
    sea, rest = v[:, :m], v[:, m:]
    gap = e[m:, None] - e[None, :m]
    J = [rest.conj().T @ hopping(1j * r * intercell(S, f)) @ sea for f in fields]
    H = np.empty((4, 4))
    finite = np.empty_like(H)
    for i, f in enumerate(fields):
        for j, g in enumerate(fields):
            T = hopping(-r * intercell(S, f * g))
            diam = np.trace(sea.conj().T @ T @ sea).real
            H[i, j] = 2 / m * (diam - 2 * np.vdot(J[i], J[j] / gap).real)

            # E(-A)=E(A). Polarize the curvature and cancel the O(h^2) error.
            def mixed(h):
                return (energy(h * (f + g)) - energy(h * (f - g))) / (2 * h**2)

            finite[i, j] = (4 * mixed(0.005) - mixed(0.01)) / 3
    np.testing.assert_allclose(H, finite, atol=2e-9, rtol=0)
    K = H[:2, :2] + H[2:, 2:] + 1j * (H[:2, 2:] - H[2:, :2])
    gauge = 1 - np.exp(1j * q)
    np.testing.assert_allclose(K, K.conj().T, atol=1e-12, rtol=0)
    np.testing.assert_allclose(K @ gauge, 0, atol=1e-12)
    # Negative control: same-phase curvatures alone must violate the identity.
    missing = np.max(np.abs(K.real @ gauge))
    if not (abs(K[0, 1].imag) > 1e-3 and missing > 1e-3):
        raise ArithmeticError("insensitive test for the mixed sine/cosine terms")
    print(f"L={L}: K_xy={K[0, 1]:.9g}, Hessian error={np.max(abs(H - finite)):.3e}, "
          f"Ward residual={np.max(abs(K @ gauge)):.3e}, without mixed terms={missing:.3e}")


if __name__ == "__main__":
    check_bands()
    for size in (3, 4, 5):
        check_response(size)
