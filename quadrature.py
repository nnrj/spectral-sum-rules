"""Numerical cross-checks using angular wave functions and Gauss-Jacobi quadrature."""
import numpy as np
from scipy import special
from numpy.polynomial.legendre import leggauss

from exact import require, weights

DEGREE = 5
GRID = (20, 41)
SEED = 384
TOL = 5e-11


def harmonics(ell, theta, phi):
    """Real harmonics orthonormal for probability measure on the sphere."""
    def real(m):
        k = abs(m)
        if hasattr(special, "sph_harm_y"):
            v = special.sph_harm_y(ell, k, theta[:, None], phi[None, :])
        else:
            v = special.sph_harm(k, ell, phi[None, :], theta[:, None])
        v = np.sqrt(4*np.pi)*v
        if m == 0:
            return v.real
        return np.sqrt(2)*(v.real if m > 0 else v.imag)
    return np.array([real(m).ravel() for m in range(-ell, ell + 1)])


def charged(spin, j, theta, phi):
    """Fixed right index j. Columns run from m=-spin to +spin."""
    m = np.arange(-spin, spin + 1)
    raising = np.diag(np.sqrt((spin-m[:-1])*(spin+m[:-1]+1)), -1)
    eigen, u = np.linalg.eigh((raising - raising.T) / (2.0j))
    state = u[int(spin + j), :].conj()[:, None]
    d = (u @ (np.exp(-1j*eigen[:, None]*theta)*state)).T
    phase = np.exp(1j*phi[:, None]*m)
    return (np.sqrt(2*spin+1)*d[:, None, :]*phase[None, :, :]).reshape(-1, len(m))


def matrices(N, y, modes, measure, source):
    """Return A and shell-by-shell K^*K, B^*B with their unweighted norms."""
    zero = modes[0]
    initial = (measure*source)[:, None]*zero
    A = zero.conj().T @ initial
    density = (zero.conj()[:, :, None]*initial[:, None, :]).reshape(len(source), -1)
    scalars, fermions = [], []
    for bases in y[1:N+DEGREE+1]:
        K = (bases @ density).reshape(len(bases), N, N)
        scalars.append(np.sum(K.conj().transpose(0, 2, 1) @ K, axis=0))
    for basis in modes[1:]:
        B = basis.conj().T @ initial
        fermions.append(B.conj().T @ B)
    # Both lists include a guard shell one level beyond the exact cutoff.
    require(max(np.linalg.norm(scalars[-1]), np.linalg.norm(fermions[-1])) < 1e-21,
            ("outer shell", N))
    p = measure @ abs(source)**2
    require(abs(np.trace(sum(scalars)).real+np.linalg.norm(A)**2-N*N*p) < TOL, "scalar closure")
    require(abs(np.trace(sum(fermions)).real+np.linalg.norm(A)**2-N*p) < TOL, "spin closure")
    return A, scalars, fermions


def inverse_moments(N, blocks):
    A, scalars, fermions = blocks
    S = sum((s / (ell*(ell+1)/2) for ell, s in enumerate(scalars, 1)), np.zeros_like(A))
    D = sum((2*d / (n*(n+N)) for n, d in enumerate(fermions, 1)), np.zeros_like(A))
    return S, D


def verify():
    x, w = leggauss(GRID[0])
    theta = np.arccos(x)
    phi = np.arange(GRID[1])*2*np.pi/GRID[1]
    measure = np.broadcast_to(w[:, None]/(2*GRID[1]), GRID).ravel()
    z = np.broadcast_to(x[:, None], GRID).ravel()
    xy = (np.sin(theta)[:, None]*np.exp(1j*phi)[None, :]).ravel()
    y = [harmonics(ell, theta, phi) for ell in range(DEGREE+6)]
    rng = np.random.default_rng(SEED)

    def sample(real=False):
        f = sum(rng.normal(size=len(v)) @ v for v in y[:DEGREE+1])
        if not real:
            f = f + 1j*sum(rng.normal(size=len(v)) @ v for v in y[:DEGREE+1])
        return f/np.sqrt(measure @ abs(f)**2)

    cases, probes, integrals = [], [], []
    for N in range(1, 6):
        j = (N-1)/2
        modes = [charged(j+n, j, theta, phi) for n in range(DEGREE+2)]
        for U in modes:
            require(np.linalg.norm(U.conj().T @ (measure[:, None]*U) -
                                   np.eye(U.shape[1])) < TOL, ("basis", N))
        c = 2*sum(1/r for r in range(2, N+1))
        inputs = (("complex", sample()), ("real", sample(True)),
                  ("constant", np.ones_like(measure)), ("degree5", y[DEGREE][0]))
        for label, f in inputs:
            # The original calculation drew one extra complex profile per case.
            # Keep that draw so that the published seed specifies identical inputs.
            sample()
            R = matrices(N, y, modes, measure, f)
            L = matrices(N, y, modes, measure, f.conj())
            A = R[0]
            S, D = inverse_moments(N, R)
            Sl, Dl = inverse_moments(N, L)
            e1 = float(np.linalg.norm(S-N*D-c*A.conj().T @ A))
            e2 = float(np.linalg.norm(Sl-N*Dl-c*A @ A.conj().T))
            require(max(e1, e2) < TOL, ("matrix identity", N, label))
            if label == "degree5":
                require(np.linalg.norm(A) < TOL and np.trace(D).real > 0, "invisible source")
            cases.append(dict(N=N, source=label, right=e1, left=e2))

        # A deliberately noncanonical, signed test. The product of the highest
        # zero mode with (x+iy)^r belongs to level r. Test the Rayleigh quotient.
        a = [0.0] + [(-1)**ell/(ell+1) for ell in range(1, N+DEGREE+1)]
        b = [0.0] + [1/(n+2) for n in range(1, DEGREE+2)]
        offset = 1/7
        for r in range(DEGREE+1):
            f = xy**r
            A, ss, dd = matrices(N, y, modes, measure, f)
            numerator = sum(a[l]*q for l, q in enumerate(ss, 1))
            numerator -= N*sum(b[n]*q for n, q in enumerate(dd, 1))
            numerator -= offset*A.conj().T @ A
            norm = measure @ abs(f*modes[0][:, -1])**2
            measured = numerator[-1, -1]/norm
            pred = N*sum(float(q)*a[r+k] for k, q in enumerate(weights(N, r)))
            pred -= N*b[r] if r else offset
            err = float(abs(measured-pred))
            require(err < TOL, ("shell test", N, r, err))
            probes.append(dict(N=N, r=r, predicted=pred, quotient=float(measured.real), error=err))

        if N == 3:
            # Use S from the original source and D and A from the altered source.
            original = 0.8 + 0.4*z + 0.2*(3*z**2 - 1)
            altered = original + 10*xy**3
            p = matrices(N, y, modes, measure, original)
            q = matrices(N, y, modes, measure, altered)
            S, _ = inverse_moments(N, p)
            _, D = inverse_moments(N, q)
            shift = float(np.linalg.norm(p[0]-q[0]))
            mismatch = float(np.linalg.norm(S-N*D-c*q[0].conj().T @ q[0]))
            require(shift < TOL and mismatch > 1, "unequal-source control")

    for N in range(1, 13):
        for n in range(31):
            ws = weights(N, n)
            x, measure = special.roots_jacobi(n+N+4, 0, N-1)
            poly = special.eval_jacobi(n, 0, N-1, x)
            err = 0.0
            for ell in range(max(0, n-2), n+N+2):
                val = (2*ell+1)*(measure @ (poly*special.eval_legendre(ell, x)))/2**N
                expected = float(ws[ell-n]) if n <= ell < n+N else 0.0
                err = max(err, float(abs(val-expected)))
            require(err < TOL, ("quadrature", N, n))
            integrals.append(dict(N=N, n=n, error=err))
    require((len(cases), len(probes), len(integrals)) == (20, 30, 372), "wrong case count")
    return dict(seed=SEED, grid=list(GRID), degree=DEGREE, matrices=cases,
                probes=probes, jacobi=integrals, light_block_change=shift,
                different_source_residual=mismatch,
                max_matrix=max(max(d["right"], d["left"]) for d in cases),
                max_probe=max(d["error"] for d in probes),
                max_jacobi=max(d["error"] for d in integrals))
