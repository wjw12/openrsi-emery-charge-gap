# Drafting excerpts (redacted)

Reviewed excerpts of the agent run that drafted this problem (Pi coding agent, Claude Opus 5.6), 25 December 2026, times in US Eastern. Local paths and scheduler output are removed. Commands run from the materials folder.

**10:06 · First run of `gap.py`.** The controls pass and the 4 Cu gaps come out in a second:

```
2x2: one-body levels against the Bloch matrix, largest difference 8.9e-15 eV
2x2, P1: E(S_z = 1) - E(S_z = 0) = 209.76 meV
P1 2x2: gap 2.3253 eV
P2 2x2: gap 2.5859 eV
P3 2x2: gap 3.0119 eV
```

**10:09 · Hartree–Fock gap** on the clusters and in the limit:

```
P1 2x2 3.768  tilted 3.220  4x4 3.183  8x8 3.181  16x16 3.181  64x64 3.181  eV
```

**12:04 · The NumPy version is too slow for 8 Cu** on a busy machine (set P2):

```
  N = 7: E = -10.103202 eV  (residual 3e-06, 247 steps, 1600 s)
  N = 8: E = -10.866741 eV  (residual 3e-04, 137 steps, 505 s)
```

`big.cpp` was written with two translations of order 2. Test on 4 Cu with 5 holes, all states and the four blocks:

```
P1 full -3.905941  blocks -3.276340 -3.905942 -3.905942 -3.851280  NumPy -3.905941693
```

**12:56 · The added hole on 8 Cu is not where expected.** The block with momenta (0,0) and (π,π) is lowest:

```
  N = 9, block (1, 1): E = -9.089715 eV
  N = 9, block (-1, 1): E = -8.952463 eV
```

**13:10 · It has high spin.** Only states with total spin 3/2 or more enter here, and the energy is the same:

```
P1 tilted: N = 9, S_z = -3/2, block (1, 1): E = -9.089715 eV
```
