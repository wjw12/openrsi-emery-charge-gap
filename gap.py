"""Exact charge gaps E(N+1) + E(N-1) - 2 E(N) of the undoped three-band (Emery) model on small periodic clusters.

Hole language, one hole per Cu in the parent (N = number of Cu). Needs numpy and scipy only.

  python3 gap.py check                      controls (seconds)
  python3 gap.py 2x2 [P1 P2 P3]             4 Cu, 12 orbitals (seconds)
  python3 gap.py twist [P1 P2 P3]           4 Cu, boundary phases on an 8 x 8 grid (10 seconds)
  g++ -O3 -march=native -ffast-math -fopenmp-simd -std=c++17 -o big big.cpp
  python3 gap.py spin   [P1 P2 P3]          8 Cu, lowest 9-hole state with spin 3/2 or more (about 5 minutes each)
  python3 gap.py tilted [P1 P2 P3]          8 Cu, 24 orbitals, with big.cpp (about 40 minutes and 1 GB per parameter set)
"""
import itertools
import os
import subprocess
import sys
import time

import numpy as np
from scipy.sparse import csr_matrix

#        U_d      t_pd   t_pp   t'_pp  Delta = eps_p - eps_d   (eV)
SETS = {'P1': (6.5429, 1.335, 0.654, 0.126, 6.0019),
        'P2': (6.5429, 1.500, 0.654, 0.126, 7.1079),
        'P3': (9.4000, 1.500, 0.654, 0.126, 6.5480)}


def torus(name):
    """Cu positions and the map from any integer position to (Cu index, winding numbers along the two periods)."""
    a, b = {'2x2': ((2, 0), (0, 2)), 'tilted': ((2, 2), (2, -2)), '4x2': ((4, 0), (0, 2))}[name]
    det = a[0] * b[1] - a[1] * b[0]
    def reduce(x, y):
        m = (x * b[1] - y * b[0]) // det
        n = (a[0] * y - a[1] * x) // det
        return (x - m * a[0] - n * b[0], y - m * a[1] - n * b[1]), (m, n)
    cells = sorted({reduce(x, y)[0] for x in range(-4, 5) for y in range(-4, 5)})
    assert len(cells) == abs(det)
    return cells, lambda x, y: (cells.index(reduce(x, y)[0]), reduce(x, y)[1])


def one_body(name, p, phase=(0., 0.)):
    """Hole hopping matrix: orbitals 0..n-1 Cu d, n..2n-1 O p_x at +x/2, 2n..3n-1 O p_y at +y/2.
    A hop that winds m times around the first and n times around the second period gets exp(i (m phase1 + n phase2)).
    Hops between the same two orbitals through different images add."""
    U, tpd, tpp, tppp, delta = p
    cells, at = torus(name)
    n = len(cells)
    h = np.zeros((3 * n, 3 * n), complex)
    h[range(n, 3 * n), range(n, 3 * n)] = delta
    def hop(i, orb, x, y, v):                       # v c+_i c_j + h.c., j = orbital orb of the cell at (x, y)
        j, w = at(x, y)
        z = v * np.exp(1j * (w[0] * phase[0] + w[1] * phase[1]))
        h[i, orb * n + j] += z
        h[orb * n + j, i] += np.conj(z)
    for i, (x, y) in enumerate(cells):
        hop(i, 1, x, y, -tpd); hop(i, 1, x - 1, y, tpd)          # d - p_x at +x/2 and -x/2
        hop(i, 2, x, y, -tpd); hop(i, 2, x, y - 1, tpd)          # d - p_y
        hop(n + i, 2, x, y, -tpp); hop(n + i, 2, x, y - 1, tpp)      # p_x at (x+1/2, y) - p_y at (x, y +- 1/2)
        hop(n + i, 2, x + 1, y, tpp); hop(n + i, 2, x + 1, y - 1, -tpp)
        hop(n + i, 1, x + 1, y, -tppp)                           # p_x - p_x across Cu
        hop(2 * n + i, 2, x, y + 1, -tppp)                       # p_y - p_y across Cu
    return h if abs(h.imag).max() > 1e-14 else h.real


def many_body(h, k):
    """Hopping of k equal-spin holes as a sparse matrix, and the occupation table."""
    n = len(h)
    states = np.array([sum(1 << i for i in c) for c in itertools.combinations(range(n), k)], dtype=np.int64)
    states.sort()
    occ = (states[:, None] >> np.arange(n)) & 1
    rows, cols, vals = [], [], []
    for i in range(n):
        for j in range(n):
            if h[i, j] == 0: continue
            src = np.flatnonzero(occ[:, j] if i == j else occ[:, j] * (1 - occ[:, i]))
            if i == j:
                rows.append(src); cols.append(src); vals.append(np.full(len(src), h[i, i])); continue
            lo, hi = min(i, j), max(i, j)
            sign = 1 - 2 * (occ[src, lo + 1:hi].sum(1) % 2)
            rows.append(np.searchsorted(states, states[src] ^ (1 << i) ^ (1 << j))); cols.append(src); vals.append(h[i, j] * sign)
    m = csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(states),) * 2)
    return m, occ


def lowest(h, U, ncu, nup, ndn, tol=1e-9, itmax=400, block=64, seed=1):
    """Lowest energy with nup + ndn holes: two-vector Lanczos on Psi[up state, down state]."""
    A, ou = many_body(h, nup)
    B, od = many_body(h, ndn)
    Bt = B.T.tocsr()
    du, dd = U * ou[:, :ncu].astype(float), od[:, :ncu].T.astype(float)
    dtype = A.dtype
    rng = np.random.default_rng(seed)
    v = np.empty((A.shape[0], B.shape[0]), dtype)
    for r in range(0, len(v), block): v[r:r + block] = rng.normal(size=v[r:r + block].shape)
    norm = lambda x: np.sqrt(sum(float(np.vdot(x[r:r + block], x[r:r + block]).real) for r in range(0, len(x), block)))
    nv = norm(v)
    for r in range(0, len(v), block): v[r:r + block] /= nv
    w = np.zeros_like(v)                                  # holds -beta * previous vector, then H v - beta * previous
    al, be, last = [], [], np.inf
    for it in range(itmax):
        for c in range(0, v.shape[1], block): w[:, c:c + block] += A @ v[:, c:c + block]
        for r in range(0, len(v), block):
            x = v[r:r + block]
            w[r:r + block] += (Bt @ x.T).T + (du[r:r + block] @ dd) * x
        a = sum(float(np.vdot(v[r:r + block], w[r:r + block]).real) for r in range(0, len(v), block))
        for r in range(0, len(v), block): w[r:r + block] -= a * v[r:r + block]
        b = norm(w)
        al.append(a); be.append(b)
        T = np.diag(al) + np.diag(be[:-1], 1) + np.diag(be[:-1], -1)
        e, y = np.linalg.eigh(T)
        if abs(b * y[-1, 0]) < tol ** .5 * 1e-1 and abs(last - e[0]) < tol: break
        last = e[0]
        for r in range(0, len(v), block):
            t = w[r:r + block] / b
            w[r:r + block] = -b * v[r:r + block]
            v[r:r + block] = t
    else:
        raise RuntimeError('Lanczos did not converge')
    return e[0], abs(b * y[-1, 0]), it + 1


def gap(name, p, phase=(0., 0.), verbose=False):
    h = one_body(name, p, phase)
    n = len(h) // 3
    E = {}
    for N, up, dn in ((n - 1, n // 2, n // 2 - 1), (n, n // 2, n // 2), (n + 1, n // 2 + 1, n // 2)):
        t = time.time()
        E[N], res, it = lowest(h, p[0], n, up, dn)
        if verbose: print(f'  N = {N}: E = {E[N]:.6f} eV  (residual {res:.0e}, {it} steps, {time.time() - t:.0f} s)', flush=True)
    return E[n + 1] + E[n - 1] - 2 * E[n], E


def big(name, p, nup, ndn, chi=(0, 0)):
    """Lowest energy from big.cpp (single precision, about 1e-5 eV): all states, or one symmetry block of the two
    translations of order 2, a = (1, 1), b = (1, -1) on 'tilted' and (1, 0), (0, 1) on '2x2', with characters chi."""
    h = one_body(name, p)
    cells, at = torus(name)
    n = len(cells)
    moves = [[o * n + at(x + dx, y + dy)[0] for o in range(3) for x, y in cells]
             for dx, dy in {'tilted': ((1, 1), (1, -1)), '2x2': ((1, 0), (0, 1))}[name]]
    assert all(np.allclose(h[np.ix_(m, m)], h) for m in moves)
    text = '\n'.join([f'{len(h)} {n} {p[0]!r}', ' '.join(repr(float(x)) for x in h.ravel())] + [' '.join(map(str, m)) for m in moves])
    exe = os.environ.get('BIG', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'big'))
    out = subprocess.run([exe, *map(str, (nup, ndn, *chi))], input=text, capture_output=True, text=True, check=True).stdout.split()
    return float(out[0]), float(out[1]), int(out[2])


def gap_tilted(p):
    """8 Cu. With 9 holes three of the four blocks are enough: (1, -1) and (-1, 1) are mirror images."""
    E = {}
    for N, up, dn, blocks in ((7, 4, 3, [(0, 0)]), (8, 4, 4, [(0, 0)]), (9, 5, 4, [(1, 1), (-1, 1), (-1, -1)])):
        for chi in blocks:
            e, res, it = big('tilted', p, up, dn, chi)
            print(f'  N = {N}{"" if chi == (0, 0) else f", block {chi}"}: E = {e:.6f} eV  (residual {res:.0e}, {it} steps)', flush=True)
            E[N] = min(E.get(N, np.inf), e)
    return E[9] + E[7] - 2 * E[8]


def bloch(k, p):
    U, tpd, tpp, tppp, delta = p
    x, y = k
    f, g = 1 - np.exp(-1j * x), 1 - np.exp(-1j * y)
    h = np.array([[0, -tpd * f, -tpd * g], [0, delta - 2 * tppp * np.cos(x), -tpp * np.conj(f) * g], [0, 0, delta - 2 * tppp * np.cos(y)]])
    return h + np.triu(h, 1).conj().T


def check():
    p = SETS['P1']
    # 1. cluster hopping matrices against the Bloch matrix
    for name, ks in (('2x2', [(a, b) for a in (0, np.pi) for b in (0, np.pi)]),
                     ('tilted', [(0, 0), (np.pi, np.pi), (np.pi, 0), (0, np.pi)] + [(s * np.pi / 2, t * np.pi / 2) for s in (1, -1) for t in (1, -1)])):
        a = np.sort(np.concatenate([np.linalg.eigvalsh(bloch(k, p)) for k in ks]))
        b = np.linalg.eigvalsh(one_body(name, p))
        print(f'{name}: one-body levels against the Bloch matrix, largest difference {abs(a - b).max():.1e} eV')
    # 2. U = 0: many-body energies are sums of one-body levels
    e = np.linalg.eigvalsh(one_body('2x2', p))
    d = [abs(lowest(one_body('2x2', p), 0., 4, a, b)[0] - e[:a].sum() - e[:b].sum()) for a, b in ((2, 1), (2, 2), (3, 2))]
    print(f'2x2: U = 0 energies against filled levels, largest difference {max(d):.1e} eV')
    if os.path.exists(os.environ.get('BIG', 'big')):
        e = lowest(one_body('2x2', p), p[0], 4, 3, 2)[0]
        print(f"2x2, P1, 5 holes: big.cpp against this program {abs(big('2x2', p, 3, 2)[0] - e):.1e} eV, "
              f"lowest of the four blocks {abs(min(big('2x2', p, 3, 2, c)[0] for c in itertools.product((1, -1), (1, -1))) - e):.1e} eV")
    # 3. singlet-triplet splitting of the parent
    for s, q in SETS.items():
        h = one_body('2x2', q)
        print(f"2x2, {s}: E(S_z = 1) - E(S_z = 0) = {1000 * (lowest(h, q[0], 4, 3, 1)[0] - lowest(h, q[0], 4, 2, 2)[0]):.2f} meV")


if __name__ == '__main__':
    what, names = sys.argv[1], sys.argv[2:] or list(SETS)
    if what == 'check': check()
    elif what == 'twist':
        g = 2 * np.pi * np.arange(8) / 8
        for s in names:
            add, rem, gaps = [], [], []
            for a, b in itertools.product(g, g):
                if a > np.pi or (a in (0, np.pi) and b > np.pi) or b > a and b <= np.pi: continue      # inversion and x <-> y
                d, E = gap('2x2', SETS[s], (a, b))
                gaps.append((d, a / np.pi, b / np.pi)); add.append(E[5] - E[4]); rem.append(E[4] - E[3])
            print(f'{s} 2x2, {len(gaps)} boundary phases: gap from {min(gaps)[0]:.3f} to {max(gaps)[0]:.3f} eV; '
                  f'lowest addition minus highest removal energy {min(add) - max(rem):.3f} eV', flush=True)
    elif what == 'spin':
        for s in names:                             # 3 up and 6 down holes: contains only states with total spin 3/2 or more
            e, res, it = big('tilted', SETS[s], 3, 6, (1, 1))
            print(f'{s} tilted: N = 9, S_z = -3/2, block (1, 1): E = {e:.6f} eV  (residual {res:.0e}, {it} steps)', flush=True)
    elif what == 'tilted':
        for s in names: print(f'{s} tilted: gap {gap_tilted(SETS[s]):.4f} eV', flush=True)
    else:
        for s in names:
            print(f'{s} {what}: gap {gap(what, SETS[s], verbose=True)[0]:.4f} eV', flush=True)
