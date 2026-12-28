"""Reconstruction, thermal constraints and a collision of four-level channels.

Run with Python 3 and mpmath 1.3.0. All checks are deterministic. The integer
determinant is exact. High-precision tests illustrate the analytical proofs.
"""

from itertools import combinations, permutations

import mpmath as mp

mp.mp.dps = 180
eps = mp.mpf("1e-55")


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def unit(d, i, j):
    x = mp.zeros(d)
    x[i, j] = 1
    return x


def tr(x):
    return sum(x[k, k] for k in range(x.rows))


def stationary(q, trace):
    # The trace functional also represents the identity in an orthonormal basis.
    p = mp.lu_solve(q + trace * trace.T, trace)
    require(mp.norm(q * p) < eps and abs((trace.T * p)[0] - 1) < eps,
            "bad fixed point")
    return p


def reconstruct(p, lag, energies, ratios, coherent):
    """Input is the sampled zero-frequency map, lag and known model data.

    Coordinates are orthonormal Hermitian matrices, each within one energy.
    Use the enlarged real affine model. Fit no positivity or trace constraints.
    """
    n = len(energies)
    eig, v = mp.eig(p)
    inv = v ** -1
    gap = min(abs(a - b) for a, b in combinations(eig, 2))
    require(gap > mp.mpf("1e-30"), "unresolved sampled eigenvalues")
    # Parameterize all symmetric diagonal blocks and all paired off-blocks.
    basis = [unit(n, i, i) for i in range(n)]
    for i, j in combinations(range(n), 2):
        if energies[i] > energies[j]:
            i, j = j, i
        w = energies[j] - energies[i]
        ratio = ratios[w] if w else 1
        basis.append(unit(n, i, j) + ratio * unit(n, j, i))

    def constraints(d):
        m = inv * d * v
        return list(d * p - p * d) + [mp.re(m[j, j]) for j in range(n)]

    lhs = mp.matrix([constraints(d) for d in basis]).T
    rhs = mp.matrix([0] * (n * n) + [mp.log(abs(z)) / lag for z in eig])
    target = rhs - mp.matrix(constraints(coherent))
    coeff = mp.cholesky_solve(lhs.T * lhs, lhs.T * target)
    resid = mp.norm(lhs * coeff - target)
    require(resid < eps, "inconsistent real system")
    result = sum((a * d for a, d in zip(coeff, basis)), coherent)
    principal = v * mp.diag([mp.log(z) / lag for z in eig]) * inv
    return result, principal, gap


def wrapped_qutrit():
    ratios = {1: mp.mpf(3) / 4, 2: mp.mpf(1) / 64}
    q = mp.matrix([["-0.7734375", 1, "1.5"],
                   ["0.75", "-1.375", "0.5"],
                   ["0.0234375", "0.375", -2]])
    lag = 17
    phase = lag * mp.sqrt(5591) / 256
    require(mp.pi < phase < 2 * mp.pi, "test misses branch cut")
    p = mp.expm(q * lag)
    fitted, principal, gap = reconstruct(p, lag, [0, 1, 2], ratios, mp.zeros(3))
    error = mp.norm(fitted - q)
    require(error < eps, "wrapped qutrit reconstruction")
    # Check that the principal log fits the data and has positive off-diagonals.
    require(mp.norm(mp.expm(lag * principal) - p) < eps, "principal exponential")
    require(mp.norm(principal - principal.conjugate()) < eps, "principal realness")
    require(mp.norm(mp.ones(1, 3) * principal) < eps, "principal column sums")
    require(all(mp.re(principal[i, j]) > 0 for i in range(3) for j in range(3)
                if i != j), "principal transition rates")
    defect = abs(principal[1, 0] - ratios[1] * principal[0, 1])
    require(defect > mp.mpf("0.24"), "thermal calibration should distinguish logs")
    rho = stationary(fitted, mp.ones(3, 1))
    hot = sum(fitted[i + 1, i] * rho[i] - fitted[i, i + 1] * rho[i + 1]
              for i in range(2))
    require(hot > 0 and abs(hot + 2 * (fitted[2, 0] * rho[0]
                                      - fitted[0, 2] * rho[2])) < eps, "heat")
    print("Wrapped qutrit: phase, sampled gap, fit error, thermal defect, J_hot")
    print(mp.nstr([phase, gap, error, defect, hot], 12))


def degenerate_doublet():
    # Energies 0,1,1,2. Include both coherences inside the degenerate space.
    diag = [unit(4, i, i) for i in range(4)]
    f = unit(4, 1, 2)
    frame = diag + [(f + f.H) / mp.sqrt(2), 1j * (f - f.H) / mp.sqrt(2)]
    energies = [0, 1, 1, 2, 1, 1]
    ratios = {1: mp.mpf(3) / 4, 2: mp.mpf(1) / 64}
    h = mp.diag([0, 1, 1, 2])
    k = h + (f + f.H) / 3 + diag[1] / 5
    jumps = [(1, unit(4, 0, 1) + unit(4, 0, 2) / 2),
             (1, unit(4, 0, 2) / 2),
             (1, unit(4, 1, 3) + 1j * unit(4, 2, 3) / 3),
             (1, unit(4, 2, 3) / 2),
             (2, unit(4, 0, 3))]

    def dissipator(a, x):
        m = a.H * a
        return a * x * a.H - (m * x + x * m) / 2

    def bath(w, x):
        return sum((dissipator(a, x) + ratios[w] * dissipator(a.H, x)
                    for freq, a in jumps if freq == w), mp.zeros(4))

    def matrix(action):
        cols = [[tr(y * action(x)) for y in frame] for x in frame]
        require(all(abs(mp.im(z)) < eps for col in cols for z in col), "frame")
        return mp.matrix([[mp.re(z) for z in col] for col in cols]).T

    coherent = matrix(lambda x: -1j * (k * x - x * k))
    generator = coherent + matrix(lambda x: bath(1, x) + bath(2, x))
    lag = mp.mpf("0.9")
    fit, _, gap = reconstruct(mp.expm(lag * generator), lag, energies,
                              ratios, coherent)
    error = mp.norm(fit - generator)
    require(error < eps, "degenerate reconstruction")
    trace = mp.matrix([1, 1, 1, 1, 0, 0])
    state = stationary(fit, trace)
    rho = sum((a * x for a, x in zip(state, frame)), mp.zeros(4))
    require(min(mp.eighe(rho, eigvals_only=True)) > 0, "stationary state")
    hot = tr(h * bath(1, rho))
    from_fit = sum((energies[i] - energies[j]) * trace[i] * fit[i, j] * state[j]
                   for i in range(6) for j in range(6)
                   if abs(energies[i] - energies[j]) == 1)
    require(abs(hot - from_fit) < eps and abs(hot + tr(h * bath(2, rho))) < eps,
            "current from gain blocks")
    diagonal_only = tr(h * bath(1, mp.diag([rho[i, i] for i in range(4)])))
    lost = abs(hot - diagonal_only)
    require(abs(rho[1, 2]) > mp.mpf("1e-3") and lost > mp.mpf("1e-4"),
            "example needs energy-block coherences")
    print("Degenerate doublet: gap, fit error, |rho_12|, J_hot, diagonal bias")
    print(mp.nstr([gap, error, abs(rho[1, 2]), mp.re(hot), lost], 12))


LEVELS = [0, 1, 3, 7]
EDGES = list(combinations(range(4), 2))
BATHS = [2, 2, 1, 1, 1, 1]
DROPS = [LEVELS[j] - LEVELS[i] for i, j in EDGES]
TANGENT = [-357, 35, 133, -97, 163, 123]


def exact_minor():
    """Build the six rows independently, clearing denominators first."""
    n = [[int(i == k) - int(j == k) for i, j in EDGES] for k in range(4)]
    g = [-b * d for b, d in zip(BATHS, DROPS)]
    ng = [sum(a * b for a, b in zip(row, g)) for row in n]
    c4 = [4 * a - ng[i] + ng[j] for a, (i, j) in zip(g, EDGES)]
    require(c4 == [1, -5, 4, 2, -1, -3], "projected flow")
    w2 = [0, -3, 1, 2]
    axial = [0] * 4
    for (i, j), a in zip(EDGES, c4):
        axial[i] -= a * w2[j]
        axial[j] += a * w2[i]
    require(axial == [0] * 4 and sum(w2) == 0, "axis")
    rows = [[a * b for a, b in zip(row, c4)] for row in n[:3]]
    rows += [[1] * 6, [(w2[i] - w2[j]) ** 2 for i, j in EDGES],
             [a ** 2 for a in c4]]
    determinant = 0
    for perm in permutations(range(6)):
        product = 1
        for k, j in enumerate(perm):
            product *= rows[k][j] * (-1) ** sum(a > j for a in perm[:k])
        determinant += product
    scale = 4 ** 3 * 4 * 16
    require(64 * determinant == -441 * scale, "constraint minor")
    slopes = [sum(a * b for a, b in zip(row, TANGENT)) for row in rows]
    hot16 = sum(d * a * v for d, a, v, b in zip(DROPS, c4, TANGENT, BATHS)
                if b == 1)
    require(slopes[:5] == [0] * 5 and slopes[5] == 4 * hot16 and hot16 == 882,
            "null tangent and hot-current slope")
    dr = [sum(v for edge, v in zip(EDGES, TANGENT) if i in edge)
          for i in range(4)]
    require(dr == [-189, -291, 61, 419] and sum(dr) == 0, "exit tangent")
    require(sum(-g * d for g, d in zip(ng, dr)) == -4 * 2987, "activity slope")
    weights = dict(zip(EDGES, BATHS))
    bounds = []
    for i, j in EDGES:
        middle = set(range(4)) - {i, j}
        paths = [(i, *seq, j) for size in range(3)
                 for seq in permutations(middle, size)]
        sums = [sum(weights[tuple(sorted((a, b)))] * (LEVELS[b] - LEVELS[a])
                    for a, b in zip(path, path[1:])) for path in paths]
        bounds.append((min(sums), max(sums)))
    require(bounds == [(1, 4), (3, 6), (7, 10), (1, 5), (3, 8), (1, 4)],
            "tree path bounds")
    print("Exact activity slope = -2987/4, path bounds =", bounds)
    print("Exact augmented determinant = -441/64, scaled hot slope = 441/8")


def resonance():
    h = mp.mpf("0.2")
    radius = mp.mpf("0.25")
    identity, ones = mp.eye(4), mp.ones(4, 1)
    t = mp.matrix([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]) / 2
    incidence = mp.matrix([[int(i == k) - int(j == k) for i, j in EDGES]
                           for k in range(4)])

    def rates(x):
        q = mp.zeros(4)
        for a, (i, j), b, d in zip(x, EDGES, BATHS, DROPS):
            q[i, j] = (1 + h * a) * mp.exp(h * b * d / 2)
            q[j, i] = (1 + h * a) * mp.exp(-h * b * d / 2)
        return q - mp.diag(list(ones.T * q))

    def block(q):
        return t.T * (q + 4 * identity) * t / h

    def symmetric(*x):
        m = block(rates(x))
        return [m[i, j] + m[j, i] for i in range(3) for j in range(i, 3)]

    def solve(function, seed):
        solution = mp.findroot(function, tuple(seed), tol=mp.mpf("1e-150"),
                               maxsteps=40)
        require(mp.norm(mp.matrix(function(*solution))) < eps, "root residual")
        return solution

    center = solve(symmetric, [0] * 6)
    q0 = rates(center)
    rho = stationary(q0, ones)
    require(min(rho) > 0, "positive stationary probability")
    base = block(q0)
    f = -tr(base * base) / 2 - radius ** 2
    require(f > 0, "nonzero oscillation")
    omega = h * mp.sqrt(f)
    lag = 2 * mp.pi / omega

    def constraints(*x):
        q = rates(x)
        m = block(q)
        return list(t.T * q * rho / h ** 2) + [tr(m), mp.det(m), tr(m * m) / 2 + f]

    s = -t.T * incidence * mp.diag(TANGENT) * incidence.T * t
    v = mp.matrix(TANGENT) / mp.sqrt(tr(s * s) / 2)
    pair, currents = [], []
    r = 4
    for sign in [-1, 1]:
        q = rates(solve(constraints, center + sign * radius * v))
        require(mp.norm(q * rho) < eps and mp.norm(ones.T * q) < eps,
                "population constraints")
        hot = cold = 0
        for (i, j), b, d in zip(EDGES, BATHS, DROPS):
            require(min(q[i, j], q[j, i]) > 0, "positive rates")
            require(abs(q[j, i] / q[i, j] - mp.exp(-h * b * d)) < eps,
                    "thermal ratio")
            flow = d * (q[j, i] * rho[i] - q[i, j] * rho[j])
            if b == 1:
                hot += flow
            else:
                cold += flow
        require(abs(hot + cold) < eps and hot > 0, "heat conservation")
        # Compare coherence exponents before exponentiation.
        gamma = [r + q[i, i] for i in range(4)]
        require(min(gamma) > 0, "positive dephasing")
        for i, j in EDGES:
            decay = (gamma[i] + gamma[j] - q[i, i] - q[j, j]) / 2
            require(abs(decay - r) < eps, "coherence decay")
        pair.append(q)
        currents.append(hot)

    q1, q2 = pair
    intensity = [-sum(rho[i] * q[i, i] for i in range(4)) for q in pair]
    require(intensity[0] - intensity[1] > mp.mpf("0.02"), "mean activity")
    print("Stationary click rates", mp.nstr(intensity, 15))
    for t0, expected in [(1, ["0.07461556657537", "0.07648499780015"]),
                         (lag, ["2.58172598023e-45", "6.08235863271e-45"])]:
        empty = [sum(rho[i] * mp.exp(t0 * q[i, i]) for i in range(4)) for q in pair]
        require(max(abs(z / mp.mpf(ref) - 1) for z, ref in zip(empty, expected))
                < mp.mpf("1e-10"), "empty-window probabilities")
        print("No clicks over", mp.nstr(t0, 12), mp.nstr(empty, 15))
    require(abs(currents[0] - currents[1]) > mp.mpf("0.001"), "hot separation")
    bare = max(abs((q1 - q2)[i, i] + (q1 - q2)[j, j]) / 2 for i, j in EDGES)
    require(bare > mp.mpf("0.04"), "this pair needs adjusted dephasing")
    proj = rho * ones.T
    shifted = [q + 4 * (identity - proj) for q in pair]
    # A direct double-precision test of exp(lag*Q) would lose the entire signal.
    residual = max(mp.norm(mp.expm(lag * a) - identity) for a in shifted)
    require(residual < eps, "scaled resonant identity")
    decay = mp.exp(-4 * lag)
    common = proj + decay * (identity - proj)
    require(max(mp.norm(mp.expm(lag * q) - common) for q in pair) < eps * decay,
            "direct population channels at the signal scale")
    # Unnormalized Choi matrix. Block on |ii> is diagonal plus a rank-one PSD term.
    choi_bound = min(common[i, j] - (mp.exp(-r * lag) if i == j else 0)
                     for i in range(4) for j in range(4))
    require(choi_bound > mp.mpf("0.09"), "strict Choi positivity")
    print("Resonance: lag, common decay, scaled residual, J_hot pair, Choi bound")
    print(mp.nstr([lag, decay, residual, *currents, choi_bound], 12))

    # Both exact channels have the same coherent exponents for every lag.
    # Check linear splitting and the gap after removal of the common damping.
    slope = mp.norm(q1 - q2)
    for dt in [mp.mpf("0.01"), mp.mpf("0.001"), mp.mpf("0.0001")]:
        maps = [mp.expm((lag + dt) * a) for a in shifted]
        distance = mp.norm(maps[0] - maps[1])
        gap = 2 * abs(mp.sin(omega * dt / 2))
        require(abs(distance / (dt * slope) - 1) < dt, "linear separation")
        require(abs(gap / (omega * dt) - 1) < dt ** 2, "linear gap")
        print("Delay offset, scaled map distance, scaled population gap:",
              mp.nstr([dt, distance, gap], 12))


if __name__ == "__main__":
    exact_minor()
    wrapped_qutrit()
    degenerate_doublet()
    resonance()
    print("All checks passed.")
