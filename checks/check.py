"""Reproduce the coefficient table and check finite-dimensional identities."""

from math import asin, cos, pi, sin, sqrt, tan
import numpy as np

rng = np.random.default_rng(476233)
norm = np.linalg.norm
tol = 1e-10


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def le(a, b):
    if not a <= b + tol * max(1.0, abs(b)):
        raise AssertionError((a, b))


def unitary(n):
    x = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return np.linalg.qr(x)[0]


def phi(z):
    return 1 - max(0, 1 - z / 2) ** 2


def coefficients(q):
    """Solve the angle equation by bisection. Arrays A and B start at zero."""
    lo, hi = 0.0, pi / 2
    for _ in range(70):
        d = (lo + hi) / 2
        if asin(sin(d) / 2) + (q - 0.5) * d > pi / 4:
            hi = d
        else:
            lo = d
    x = asin(sin(d) / 2)
    close(x + (q - 0.5) * d, pi / 4)
    r = 1 / np.tan(x + np.arange(q) * d)
    s = 2 * x + (2 * np.arange(q) + 1) * d
    a = np.r_[0.0, np.sin(s) / sin(d)]
    b = np.r_[0.0, 2 * np.sin((s + d) / 2) * np.sin((s - d) / 2) / sin(d)]
    f = r * (a[:-1] + a[1:])
    k = b[:-1] + b[1:]
    L = 1 / tan(x) + (4 * q - 2) / tan(d)
    C = 2 * q / tan(pi / (8 * q))
    if not (0 < L < C < 16 * q**2 / pi and min(f) > 0 and min(k) > 0):
        raise AssertionError("coefficient order or weight sign")
    close((1 + a[:-1])**2 + b[:-1]**2, (1 - a[1:])**2 + b[1:]**2)
    close(L, sum(f + k))
    close(L, 2 * (sum(k) + a[-1] * b[-1]))
    close(L, completed(r, np.ones(q), np.ones(q)))
    return L, C, r, f, k, a, b


def completed(r, p, t):
    """Quadratic upper bound before linearizing the cross terms."""
    u, v = r * np.sqrt(p), np.sqrt(t)
    pair = (u[:-1] + u[1:])**2 + (v[:-1] + v[1:])**2
    last = r[-1] * (u[-1]**2 + v[-1]**2) + 2 * u[-1] * v[-1]
    return sum(pair / (r[:-1] - r[1:])) + last / (r[-1]**2 - 1)


def rotation(a, b, j, sign):
    x = np.array([1 + a[j], sign * b[j]])
    y = np.array([1 - a[j + 1], -sign * b[j + 1]])
    c, s = x @ y, x[0] * y[1] - x[1] * y[0]
    O = np.array([[c, -s], [s, c]]) / (norm(x) * norm(y))
    close(O @ x, y)
    return O


def gap(a, b, N, full=False):
    """Evaluate both signs exactly up to rounding, without using an expansion."""
    g = 1 / N
    if full:
        u = np.ones(N) / sqrt(N)
        F = (np.eye(N) - np.outer(u, u)) / sqrt(1 - g)
        S = 2 * np.outer(u, u) - np.eye(N)
    else:
        # The active part of the first tensor factor has basis (u, f_s).
        u = np.array([1.0, 0.0])
        F = np.array([[0.0], [1.0]])
        S = np.diag([1.0, -1.0])
    values = []
    for sign in (+1, -1):
        state = np.outer(u, [1.0, 0.0])
        for j in range(len(a) - 1):
            Z = (-1)**j * sqrt(g) * u[:, None] + sqrt(1 - g) * F
            if full:
                close(Z.T @ Z, np.eye(N))
                close((u @ Z)**2, np.full(N, g))
            z = Z[:, 0]
            O = rotation(a, b, j, sign)
            state += np.outer(z, (O - np.eye(2)) @ (z @ state))
        close(norm(state), 1.0)
        # Subtract the common 1/2 offset before computing tiny gaps.
        values.append(state[:, 0] @ S @ state[:, 1])
    return abs(values[0] - values[1])


def table():
    print(" q      L_q          L_q/q^2        C_q/q^2      D/(q^2 g) at g=2^-44")
    for q in (1, 2, 3, 4, 8, 16, 32, 64, 128, 256, 512):
        L, C, _, _, _, a, b = coefficients(q)
        if q <= 16:
            for N in (3, 17):
                close(gap(a, b, N), gap(a, b, N, full=True))
        coarse = 2**30 * gap(a, b, 2**30)
        fine = 2**44 * gap(a, b, 2**44)
        le(coarse, L)
        le(fine, L)
        le(abs(1 - fine / L), 1e-7)
        le(abs(fine - L), abs(coarse - L))
        print(f"{q:3d} {L:14.7f} {L/q**2:13.9f} {C/q**2:13.9f} {fine/q**2:17.11f}")


def shared_test(q, sparse):
    """Check both weightings on the same pairs of complex matrix products."""
    _, C, r, f, k, _, _ = coefficients(q)
    n = 9
    v = np.eye(n, dtype=complex)[:, 0]
    c = rng.uniform(-1, 1)
    s = sqrt(1 - c**2)
    S = np.diag(rng.choice([-1., 1.], n))
    S[:2, :2] = [[c, s], [s, -c]]
    M = (np.eye(n) + S) / 2
    states = np.stack([v, v])
    p, t = np.empty(q), np.empty(q)
    old = 0.
    for j in range(q):
        rank = int(rng.integers(1, n - 1))
        H = unitary(n)[:, :rank]
        if sparse:
            H[:2] *= 0.01 / q
            H = np.linalg.qr(H)[0]
        p[j], t[j] = norm(H.conj().T @ v)**2, norm(H.conj().T @ S @ v)**2
        for x in states:
            x += H @ (unitary(rank) - np.eye(rank)) @ (H.conj().T @ x)
        theta = (j + 0.5) * pi / (4 * q)
        old += (cos(theta)**2 * p[j] + sin(theta)**2 * t[j]) / q
    diff = abs(norm(M @ states[0])**2 - norm(M @ states[1])**2)
    le(diff, completed(r, p, t))
    le(completed(r, p, t), f @ p + k @ t)
    le(diff, phi(C * old))


def event_test(q):
    """Test a variable event angle on products with a compressed support."""
    n = 8
    v, w = np.eye(n, dtype=complex)[:2]
    y = v.copy()
    theta = rng.uniform(0.01, pi / 2 - 0.001)
    target = cos(theta) * v + sin(theta) * w
    steps = rng.uniform(0.5, 1.5, q)
    steps *= theta / sum(steps)
    costs = []
    for _ in steps:
        block = unitary(n)[:, :2]
        block[:2] *= 0.07 / q
        block = np.linalg.qr(block)[0]
        costs.append(np.linalg.norm(block[:2], ord=2)**2)
        y += block @ ((unitary(2) - np.eye(2)) @ (block.conj().T @ y))
    root = abs(np.vdot(target, y))
    le(cos(theta) - sin(theta) * (np.array(costs) @ (1 / np.tan(steps / 2))), root)
    g = max(costs)
    le((1 - 2 * q**2 * g) * cos(theta), root + q * g / tan(pi / (4 * q)))


def advice_test(q):
    """Compressed support, a POVM on advice, and the two angle inequalities."""
    N = 64
    # Equiprobable nonorthogonal unit vectors give a tight frame in C^2.
    # With one label per address, (2/N)|a_s><a_s| is a POVM with success
    # 2/N. The trace bound for any qubit POVM shows this value is optimal.
    g = 2 / N
    a = np.stack([np.ones(N), np.exp(2j * pi * np.arange(N) / N)]) / sqrt(2)
    close(g * a @ a.conj().T, np.eye(2))
    Q = unitary(N)
    J, Jp = Q[:, :2], Q[:, 2:4]
    M = (J + Jp) @ (J + Jp).conj().T / 2
    close(J.conj().T @ M @ J, np.eye(2) / 2)
    close((2 * M - np.eye(N)) @ J, Jp)
    v, w = J @ a / sqrt(N), Jp @ a / sqrt(N)
    y = v.copy()
    overlap = 0.
    alpha, beta = unitary(2)[:, 0]
    T = alpha * J + beta * Jp
    for _ in range(q):
        H = unitary(N)
        # The s-th column lives in the s-th summand. Its support is H[:,s].
        def projection(x):
            return np.sum(H.conj() * x, axis=0)
        compressed = np.column_stack([projection(v), projection(w)])
        gram = compressed.conj().T @ compressed
        le(np.linalg.eigvalsh(gram)[-1], g)
        overlap = max(overlap, abs(gram[0, 1]))
        F = H.conj().T @ T
        close(F.conj().T @ F, np.eye(2))  # rows define POVM elements
        close(norm(np.diag(F @ a))**2 / N,
              norm(projection(alpha * v + beta * w))**2)
        phase = np.exp(2j * pi * rng.random(N))
        y += H * ((phase - 1) * projection(y))
    if overlap == 0:
        raise AssertionError("test only covered orthogonal compressions")
    close(norm(y), 1.0)
    gap0 = abs(norm(M @ y)**2 - 0.5)
    le(2 * gap0, phi(2 * q * g / tan(pi / (8 * q))))
    le(gap0, sin(min(pi / 2, 2 * q * asin(sqrt(g))))**2)


def angle_test(q):
    """Check the local quadratic identity for a nonuniform angle partition."""
    angles = rng.uniform(0.2, 1.0, q)
    angles *= pi / (4 * sum(angles))
    left = a = total = budget = 0.
    for d in angles:
        b = rng.random() * 2
        z = rng.random()
        delta = b - a
        r = 1 / tan(left + d)
        lhs = r * b**2 + (a + b) * z
        if left:
            lhs -= a**2 / tan(left)
        theta = left + d / 2
        c, s = cos(theta), sin(theta)
        rhs = (c * delta + s * z)**2 / (2 * tan(d / 2))
        rhs -= tan(d / 2) * (c * z - s * delta)**2 / 2
        le(lhs, rhs)
        lam = 2 * tan(d / 2)
        total += delta**2 / lam - lam * ((a + b) / 2)**2
        if left:
            budget += (a * sin(left + d) - b * sin(left))**2 / (
                sin(d) * sin(left) * sin(left + d))
        left, a = left + d, b
    close(total, budget + a**2)


def xor_test(q):
    """Check the first-layer ellipse and the explicit finite-q surplus."""
    L, _, lam, _, _, a, b = coefficients(q)
    c = a[1] - 1
    kappa = lam[0] - (lam[1] if q > 1 else 1.)
    close(a[1]**2 + 3*b[1]**2, 4 + 2*c*(1-c))
    penalty = kappa * (sqrt(4 + 2*c*(1-c)) - 2)**2 / 3
    if not 0 < penalty < L:
        raise AssertionError("expected positive first-pair penalty")
    for _ in range(60):
        v = unitary(8)[:, 0]
        # Simultaneous eigenbasis of the two relative XOR queries.
        signs = rng.choice([-1, 1], size=(2, 8))
        signs[:, 4:] = 1
        x, y = (1 - signs) * v
        A, B = norm((x+y)/2), norm((x-y)/2)
        marked = norm(v[:4])**2
        le(A*A + 3*B*B, 4*marked)
        le(penalty, kappa*((A/sqrt(marked)-a[1])**2 + (B/sqrt(marked)-b[1])**2))


def interpolation_test(q):
    """Check the alternating Lagrange envelope on its first interval."""
    _, C, *_ = coefficients(q)
    n = 2*q
    a = cos(pi/(2*n))
    close((1+a)*n/sin(pi/(2*n)), C)
    nodes = np.r_[0., (a-np.cos(np.arange(1, n+1)*pi/n))/(1+a)]
    for t in np.linspace(0., nodes[1], 51)[1:-1]:
        weights = []
        for j in range(1, n+1):
            rest = np.delete(nodes, j)
            weights.append(np.prod((t-rest)/(nodes[j]-rest)))
        envelope = -cos(n*np.arccos(a-(1+a)*t))
        close(sum(abs(z) for z in weights), envelope)
        le(envelope, C*t)


def exception_test():
    """Check the scalar estimate after imposing the prefix inequalities."""
    q = int(rng.integers(1, 100))
    d = int(rng.integers(0, 200))
    N = 2.**int(rng.integers(10, 90))
    eb = rng.random() * d / N
    ea = rng.random() * min(1., (sqrt(eb) + 2 * q / sqrt(N))**2)
    le(N * (-eb / 2 + sqrt(2 * eb * ea)), (sqrt(2) - 0.5) * d + 2 * q * sqrt(2 * d))


if __name__ == "__main__":
    table()
    for q in (1, 2, 3, 4, 8, 13):
        for i in range(100):
            shared_test(q, i % 2 == 0)
            angle_test(q)
    for q in (1, 2, 3, 4):
        for i in range(8):
            advice_test(q)
    for i in range(2000):
        exception_test()
    for q in (1, 2, 3, 4, 8, 13):
        for i in range(100):
            event_test(q)
    for q in (1, 2, 3, 4, 8, 13):
        xor_test(q)
        interpolation_test(q)
    print("All numerical checks passed.")
