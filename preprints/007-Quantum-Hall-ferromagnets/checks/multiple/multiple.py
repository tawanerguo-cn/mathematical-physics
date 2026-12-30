"""Finite-sphere Slater determinants for fixed charges k >= 2. Python 3.10+, NumPy."""

import argparse
import sys
from math import comb, sqrt
from pathlib import Path

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "conformal"))
from conformal import compare, errors, sectors, spin_waves  # imports check before NumPy
from check import ATOL, archive, check, coulomb
import numpy as np
from numpy.polynomial.legendre import leggauss


# Rows give coefficients of u^(k-j) v^j in the two components, j = 0,...,k.
SHAPES = {
    "axial2": [[1, 0, 0], [0, 0, 1]],
    "skew2": [[1, 0, 0], [(1 + 2j)/5, 0, 1]],
    "skew3": [[1, 0, 0, 0], [1/4, (1 + 2j)/6, 0, 1]],
    "axial4": [[1, 0, 0, 0, 0], [0, 0, 0, 0, 1]],
}
SIZES = (2, 3, 4, 6, 8, 16, 32, 64, 128)


def slater(m, coeff):
    """Multiply the normalized degree m-k basis by the spinor and orthonormalize."""
    M, k = m + 1, coeff.shape[1] - 1
    i = np.arange(M-k)
    a = np.zeros((2, M, M-k), complex)
    for j, pair in enumerate(coeff.T):
        scale = [sqrt(comb(m-k, r) / comb(m, r+j)) for r in i]
        a[:, i+j, i] = pair[:, None] * scale
    q, r = np.linalg.qr(a.reshape(2*M, M-k))
    check(np.min(np.abs(r.diagonal())) > ATOL, "rank")
    proj = q @ q.conj().T
    compare("projector", proj @ proj, proj)
    compare("particle number", proj.trace(), M-k)
    return proj


def bloch(g):
    return np.stack((2*g[..., 1, 0].real, 2*g[..., 1, 0].imag,
                     (g[..., 0, 0] - g[..., 1, 1]).real), axis=-1)


def texture(coeff, t, phi, verify=False):
    """Local spin projector and absolute area Jacobian on t = cos(theta), phi."""
    k = coeff.shape[1]-1
    u = np.sqrt((1+t[:, None])/2)
    v = np.sqrt((1-t[:, None])/2) * np.exp(-1j*phi)
    j = np.arange(k+1)

    def monomials(d):
        a = np.arange(d+1)
        return u[..., None]**(d-a) * v[..., None]**a

    z = monomials(k)
    f = z @ coeff.T
    h = np.sum(abs(f)**2, axis=-1)
    check(h.min() > ATOL, "vanishing spinor")
    g = f[..., :, None] * f[..., None, :].conj() / h[..., None, None]
    y = monomials(k-1)
    du = y @ (coeff[:, :-1] * (k-j[:-1])).T
    dv = y @ (coeff[:, 1:] * j[1:]).T
    jac = abs((du[..., 0]*dv[..., 1] - du[..., 1]*dv[..., 0]) / (k*h))**2
    if verify:
        # Differentiate the normalized Bloch field in the two angular coordinates.
        def derivative(df):
            b = df[..., :, None] * f[..., None, :].conj() / h[..., None, None]
            dg = b + b.conj().swapaxes(-1, -2)
            return bloch(dg - g * dg.trace(axis1=-2, axis2=-1)[..., None, None])

        s = t[:, None, None]
        dt = derivative((z*((k-j)/(1+s) - j/(1-s))/2) @ coeff.T)
        dp = derivative((z*(-1j*j)) @ coeff.T)
        # The area form in these coordinates is -dt dphi.
        compare("oriented Jacobian", np.sum(bloch(g)*np.cross(dt, dp), axis=-1), jac)
    return g, jac


def multipoles(t, w, fourier):
    """Coulomb energy by rank from positive azimuthal Fourier modes, including q=0."""
    cutoff = fourier.shape[1]-1
    energy = np.zeros(cutoff+1)
    # Normalized associated Legendre functions sqrt((l-q)!/(l+q)!) P_l^q(t).
    prev, curr, work = np.zeros((3, cutoff+1, len(t)))
    curr[0] = 1.
    for ell in range(cutoff+1):
        if ell:
            q = np.arange(ell)[:, None]
            work[:ell] = ((2*ell-1)*t*curr[:ell]
                          - np.sqrt((ell-1)**2-q*q)*prev[:ell]) / np.sqrt(ell**2-q*q)
            work[ell] = -np.sqrt((1-1/(2*ell))*(1-t*t))*curr[ell-1]
            prev, curr, work = curr, work, prev
        moments = np.einsum("qt,tq,t->q", curr[:ell+1], fourier[:, :ell+1], w)
        energy[ell] = abs(moments[0])**2 + 2*np.vdot(moments[1:], moments[1:]).real
    return energy


def continuum(coeff, order, cutoff):
    t, w = leggauss(order)
    w /= 2
    phi = 2*np.pi*np.arange(2*order+1)/(2*order+1)
    g, jac = texture(coeff, t, phi)
    modes = np.fft.rfft(jac, axis=1, norm="forward")[:, :cutoff+1]
    mass = w @ modes[:, 0].real
    compare("Jacobian integral", mass, coeff.shape[1]-1)
    p = np.linalg.norm(w @ bloch(g).mean(axis=1))
    direct = multipoles(t, w, modes)[1:].sum()
    return np.array([mass, p, direct])


def symbols(blocks, coeff):
    """Evaluate all four spin blocks on a tensor product sphere rule and both poles."""
    M = blocks.shape[-1]
    m, k = M-1, coeff.shape[1]-1
    t, w = leggauss(M)
    t, w = np.r_[1., t, -1.], np.r_[0., w/2, 0.]
    phi = 2*np.pi*np.arange(2*m+1)/(2*m+1)
    i = np.arange(M)
    a = np.sqrt([float(comb(m, j)) for j in i])
    a = a * np.sqrt((1+t[:, None])/2)**(m-i) * np.sqrt((1-t[:, None])/2)**i
    compare("coherent norm", (a*a).sum(axis=1), 1.)
    modes = np.empty((len(t), len(phi), 2, 2), complex)
    for q in range(M):
        band = blocks.diagonal(offset=q, axis1=2, axis2=3)
        modes[:, q] = np.einsum("ti,abi->tab", a[:, :M-q]*a[:, q:], band)
        if q:
            modes[:, -q] = modes[:, q].conj().swapaxes(1, 2)
    spin = np.fft.ifft(modes, axis=1, norm="forward")
    rho = M*(1-spin.trace(axis1=2, axis2=3).real)
    check(rho.min() >= -ATOL, "negative hole density")
    g, jac = texture(coeff, t, phi)
    compare("spin symbol", spin, (1-rho/M)[..., None, None]*g)
    avg = blocks.trace(axis1=2, axis2=3) / M
    compare("spin average", np.einsum("t,tab->ab", w, spin.mean(axis=1)), avg)
    compare("hole integral", w @ rho.mean(axis=1), k)
    direct = multipoles(t, w, np.fft.rfft(rho, axis=1, norm="forward"))
    compare("constant harmonic", direct[0], k*k)
    return np.linalg.norm(bloch(avg)), np.max(abs(rho-jac)), direct


def ladder(b0, b1):
    """Compare the first-difference basis with an independently diagonalized band."""
    M = len(b0)
    i, ell = np.arange(M-1)[:, None], np.arange(1, M)
    u = (b0[:-1, 1:]-b0[1:, 1:]) * np.sqrt((i+1)*(M-1-i)/(ell*(ell+1)))
    cumulative = b0[:-1, 1:].cumsum(axis=0) * np.sqrt(ell*(ell+1)/((i+1)*(M-1-i)))
    compare("U cumulative", u, cumulative)
    compare("U orthogonal", u.T @ u, np.eye(M-1))
    compare("U first band", abs(u.T @ b1), np.eye(M-1))
    t = (M-2*i-2)/M
    l = ell[1:].astype(float)
    link = np.sqrt((l*l-1)*(M*M-l*l)/(4*l*l-1))/M
    compare("U height", abs(u.T @ (t*u)), np.diag(link, 1)+np.diag(link, -1))


def weights(blocks, hole, bases):
    """Sum squared rank-ell coefficients over magnetic indices and spin blocks."""
    M = len(hole)
    spin, charge = np.zeros((2, M))
    for q, basis in enumerate(bases):
        band = blocks.diagonal(offset=q, axis1=2, axis2=3).reshape(4, M-q)
        mult = 1 if q == 0 else 2
        spin[q:] += mult * np.sum(abs(band @ basis)**2, axis=0)
        charge[q:] += mult * abs(hole.diagonal(q) @ basis)**2
    ell = np.arange(M)
    form = np.cumprod((M-ell)/(M+ell))
    return spin, charge * (M*form/(2*ell+1))


def commutator(m, proj):
    i = np.arange(m)
    j = np.diag(np.sqrt((m-i)*(i+1)), -1)
    generators = ((j+j.T)/2, (j.T-j)/(2j), np.diag(m/2-np.arange(m+1)))
    out = 0.
    for a in generators:
        b = np.kron(np.eye(2), a)
        c = b @ proj - proj @ b
        out += np.vdot(c, c).real
    return out


def wick(v, k, proj, C, direct, exchange):
    """Independent contractions in units of g at both particle numbers."""
    M, m = len(v), len(v)-1
    for sign in (1, -1):
        N = M - sign*k
        mat = proj if sign == 1 else np.eye(2*M) - proj
        p = mat.reshape(2, M, 2, M)
        n = p[0, :, 0, :] + p[1, :, 1, :]
        hartree = np.einsum("abcd,ca,db->", v, n, n)/2
        fock = np.einsum("abcd,sdta,tcsb->", v, p, p)/2
        W = hartree - fock - (sqrt(2/m)*N*N - C*N)/2
        compare("Wick direct", sqrt(2*m)*hartree - N*N, direct)
        compare("Wick exchange", C*N/2 - fock, exchange)
        compare("Wick total", sqrt(2*m)*(W-k*C/4), direct+sqrt(2*m)*(exchange-k*C/4))


def samples():
    for m in SIZES:
        M = m+1
        C = M * 2 * 4**m / ((2*m+1)*comb(2*m, m)) / sqrt(2*m)
        bases = [sectors(m, q) for q in range(M)]
        ladder(*bases[:2])
        ell = np.arange(M, dtype=float)
        L = ell*(ell+1)
        waves = spin_waves(m, C)
        v = coulomb(m) if m <= 8 else None
        for name, rows in SHAPES.items():
            coeff = np.array(rows, complex)
            k = coeff.shape[1]-1
            if k > m:
                continue
            proj = slater(m, coeff)
            blocks = proj.reshape(2, M, 2, M).transpose(0, 2, 1, 3)
            hole = np.eye(M) - blocks[0, 0] - blocks[1, 1]
            compare("hole trace", hole.trace(), k)
            p, err, powers = symbols(blocks, coeff)
            norms, energies = weights(blocks, hole, bases)
            compare("harmonic energies", powers, energies)
            compare("rank sum", norms.sum(), M-k)
            D = commutator(m, proj)
            compare("Casimir sum", D, L @ norms)
            exchange = waves @ norms / 2
            upper = C*D/(4*(m+2))
            lower = upper - 3*C*((L*(L-2)) @ norms)/(32*(m+2)*(m+3))
            check(max(0., lower)-ATOL <= exchange <= upper+ATOL, "exchange bounds")
            direct = powers[1:].sum()
            shift = sqrt(2*m)*(exchange-k*C/4)
            if v is not None:
                wick(v, k, proj, C, direct, exchange)
            yield dict(shape=name, k=k, m=m, p_m=p, rho_sample_error=err, D=D,
                       kM_minus_D=k*M-D, hole_HS2=np.vdot(hole, hole).real,
                       direct=direct, exchange=exchange, lower=lower, upper=upper,
                       exchange_shift=shift, scaled_energy=direct+shift)


def run(write):
    limits = []
    for name, rows in SHAPES.items():
        coeff = np.array(rows, complex)
        texture(coeff, np.linspace(-.95, .95, 13), np.arange(17)*.37, verify=True)
        base = continuum(coeff, 128, 80)
        fine = continuum(coeff, 192, 128)
        compare("continuum grids", base, fine)
        limits.append(dict(shape=name, k=coeff.shape[1]-1, mass=fine[0],
                           p=fine[1], direct=fine[2], coarse_direct=base[2]))
    slaters = list(samples())
    archive("multiple/continuum.csv", limits, write)
    archive("multiple/slater.csv", slaters, write)
    for name, error in errors.items():
        print(f"{name:22s} {error:.3g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate both CSV files")
    run(parser.parse_args().write)
