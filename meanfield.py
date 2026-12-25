"""Antiferromagnetic Hartree-Fock gap (collinear, two Cu per cell) for the parameter sets of gap.py.

  python3 meanfield.py        clusters 2x2 and tilted, L x L tori, and the limit of large L
"""
import numpy as np

from gap import SETS, bloch



def folded(ks):
    """One of each pair k, k + (pi, pi)."""
    out, seen = [], set()
    key = lambda k: tuple(np.round(np.mod(np.array(k) + 1e-9, 2 * np.pi), 6))
    for k in ks:
        if key(k) not in seen:
            out.append(k); seen |= {key(k), key((k[0] + np.pi, k[1] + np.pi))}
    return out


def gap(ks, p):
    """Self-consistent n (holes per Cu) and m (staggered moment) with one hole per CuO2; returns gap, n, m."""
    U = p[0]
    ks = folded(ks)
    h0 = np.zeros((len(ks), 6, 6), complex)
    for i, k in enumerate(ks):
        h0[i, :3, :3], h0[i, 3:, 3:] = bloch(k, p), bloch((k[0] + np.pi, k[1] + np.pi), p)
    n, m = .8, .7
    for it in range(2000):
        h = h0.copy()
        h[:, 0, 0] += U * n / 2; h[:, 3, 3] += U * n / 2
        h[:, 0, 3] -= U * m / 2; h[:, 3, 0] -= U * m / 2       # up spins; the down spins have the opposite sign and equal levels
        e, v = np.linalg.eigh(h)
        assert e[:, 0].max() < e[:, 1].min(), 'no gap'          # lowest band full: one hole per Cu
        a, b = v[:, 0, 0], v[:, 3, 0]
        n1 = (abs(a)**2 + abs(b)**2).mean()                     # n_up + n_down per Cu = 2 * (1/2) sum
        m1 = 2 * (a.conj() * b).real.mean()
        if abs(n1 - n) + abs(m1 - m) < 1e-11: break
        n, m = n1, m1
    return e[:, 1].min() - e[:, 0].max(), n, m


if __name__ == '__main__':
    pi = np.pi
    ks = {'2x2': [(a, b) for a in (0, pi) for b in (0, pi)],
          'tilted': [(0, 0), (pi, pi), (pi, 0), (0, pi)] + [(s * pi / 2, t * pi / 2) for s in (1, -1) for t in (1, -1)]}
    for L in (4, 8, 16, 64): ks[f'{L}x{L}'] = [(2 * pi * i / L, 2 * pi * j / L) for i in range(L) for j in range(L)]
    for s, p in SETS.items():
        print(s, '  '.join(f'{name} {gap(k, p)[0]:.3f}' for name, k in ks.items()), ' eV;  64x64: n_d = %.3f, moment %.3f' % gap(ks['64x64'], p)[1:])
