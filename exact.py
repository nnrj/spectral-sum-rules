"""Exact checks of spectral weights and flux tests. Python standard library only."""
from fractions import Fraction as Q
from math import comb, factorial as fac


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def weights(N, n):
    """Repeated parameter shifts, indexed by k=ell-n."""
    if not (N >= 1 and n >= 0):
        raise ValueError("Need N >= 1 and n >= 0")
    row = [Q(1)]
    for b in range(N - 1, 0, -1):
        v = [Q(0)] * (len(row) + 1)
        for k, w in enumerate(row):
            j = n + k
            v[k] += w * Q(j + b, 2 * j + b + 1)
            v[k + 1] += w * Q(j + 1, 2 * j + b + 1)
        row = v
    return row


def closed_form(N, n, k):
    b = N - 1
    if k < 0 or k > b:
        return Q(0)
    return Q((2*n + 2*k + 1)*fac(2*n + k)*fac(b)*fac(n + b),
             fac(2*n + b + k + 1)*fac(b - k)*fac(n)*fac(k))


def by_integral(N, n, ell):
    # Each power of t is integrated against the Jacobi polynomial by parts.
    total = Q(0)
    for r in range(n, ell + 1):
        q = (-1)**(ell - r)*comb(ell, r)*comb(ell + r, ell)
        total += Q(q*comb(r, n), (N + r)*comb(N + n + r, n))
    return (2*ell + 1)*total


def residual(N, n, shift):
    # F(x)=1/x+shift[x]. The canonical part cancels.
    return shift.get(n*(n+N), Q(0)) - sum(
        w*shift.get(ell*(ell+1), Q(0)) for ell, w in enumerate(weights(N, n), n)
    )


def finite_set_example():
    """Choose a single high scalar degree for the eight-flux counterexample."""
    degree = 72
    locations = {}
    for N in range(1, 9):
        for n in range(degree - N + 1, degree + 1):
            node = n*(n + N)
            require(node not in locations, ("collision", N, n))
            locations[node] = weights(N, n)[degree - n] / (5*degree*(degree + 1))
    # At n >= 78 all eight charged spectra lie above the changed nodes
    # and the scalar windows miss degree 72. Check the low shells explicitly.
    require(max(locations) < 78*79,
            "Unexpected support of the perturbation")
    for N in range(1, 9):
        for n in range(1, 78):
            require(residual(N, n, locations) == 0, ("finite flux test", N, n))
        require(degree >= N, "The zero shell would change")
    return dict(scalar_degree=degree, fluxes=list(range(1, 9)),
                shifts={str(k): str(v) for k, v in sorted(locations.items())})


def verify():
    rows = []
    for N in [*range(1, 16), 20, 25, 32]:
        for n in [*range(31), 41, 50]:
            w = weights(N, n)
            tag = N, n
            require(min(w) > 0 and sum(w) == 1, ("probabilities", tag))
            require(w == [closed_form(N, n, k) for k in range(N)], ("factorials", tag))
            require(w == [by_integral(N, n, n+k) for k in range(N)], ("moments", tag))
            require(by_integral(N, n, n+N) == 0, ("upper boundary", tag))
            if n:
                require(by_integral(N, n, n-1) == 0, ("lower boundary", tag))
            avg = sum((c/(ell*(ell+1)) for ell, c in enumerate(w, n) if ell), Q(0))
            target = Q(1, n*(n+N)) if n else sum((Q(1, j) for j in range(2, N+1)), Q(0))/N
            require(avg == target, ("inverse spectrum", tag))
            rows.append(dict(N=N, n=n, weights=list(map(str, w)), average=str(avg)))
    require(len(rows) == 594, "wrong number of exact rows")

    shift = {4: Q(1, 300), 10: Q(1, 120), 12: Q(1, 60), 18: Q(1, 216)}
    for N in (1, 3):
        for n in range(1, 7):
            require(residual(N, n, shift) == 0, ("selected flux", N, n))
    # Above n=6 both sides miss all modified nodes.
    expected = {(2, 2): -Q(1, 120), (9, 1): Q(323, 85800),
                (11, 1): Q(1, 78), (17, 1): Q(47, 20520)}
    for tag, val in expected.items():
        require(residual(*tag, shift) == val, ("excluded flux", tag))
    for N in range(4, 36):
        require(residual(N, 1, shift) != 0, ("first level", N))
    w = weights(3, 1)
    require(w == [Q(3,10), Q(1,2), Q(1,5)], "N=3 weights")
    require(sum(c/Q(m2) for c, m2 in zip(w, (9,27,54))) == Q(1,18), "mass example")
    # Compare both expressions for the Jensen deficit of a pure shifted pole.
    s = 2
    u = [Q(1, ell*(ell+1)) for ell in (1, 2, 3)]
    mean = sum(c*x for c, x in zip(w, u))
    gap = mean/(1+s*mean) - sum(c*x/(1+s*x) for c, x in zip(w, u))
    positive = sum(c*s*(x-mean)**2/((1+s*mean)**2*(1+s*x)) for c, x in zip(w, u))
    require(gap == positive == Q(5, 336), "single pole deficit")
    return dict(count=len(rows), rows=rows, shifted_pole_gap=str(gap),
                finite_set=finite_set_example(),
                four_node_residuals={f"{N},{n}": str(x) for (N, n), x in expected.items()})
