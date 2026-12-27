# Charge gap of the undoped three-band copper-oxide plane at three parameter sets

**Question.** What is the charge gap Δ_c = lim [E(N+1) + E(N−1) − 2E(N)] of the infinite plane with one hole per Cu, at the sets P1, P2 and P3 of [gap.py](gap.py), each to 0.10 eV? The full statement is in the issue that links here.

| File | Content |
|---|---|
| `gap.py` | the model in real space, exact diagonalization on 4 Cu, controls, driver for 8 Cu |
| `big.cpp` | exact diagonalization for 8 Cu (compile line in `gap.py`) |
| `check.txt` | controls |
| `gap_2x2.txt`, `gap_tilted.txt` | energies and gaps on 4 Cu (2×2) and 8 Cu (periods (2,2) and (2,−2)) |
| `gap_spin.txt` | 8 Cu, lowest 9-hole state with S_z = −3/2 |
| `gap_twist.txt` | 4 Cu with boundary phases |
| `meanfield.py`, `meanfield.txt` | antiferromagnetic Hartree–Fock gap on the clusters and in the limit |
| `log.md` | what was tried |
| `trace/excerpts.md` | redacted excerpts of the drafting run |

## Run

Python 3 with numpy and scipy, and a C++17 compiler for 8 Cu, one core:

```
python3 gap.py check       # seconds
python3 gap.py 2x2         # seconds; also prints run times, removed from gap_2x2.txt
python3 gap.py twist       # 10 seconds
python3 meanfield.py       # seconds
g++ -O3 -march=native -ffast-math -fopenmp-simd -std=c++17 -o big big.cpp
python3 gap.py tilted P1   # about 40 minutes and 1 GB per set
python3 gap.py spin P1     # about 5 minutes
```

## Conventions

- Hole language. The Cu level is zero, the O level is Δ. U_d acts on Cu only.
- In real space: d(r) – p_x(r) with −t_pd, d(r) – p_x(r − x̂) with +t_pd, the same for p_y along y. p_x(r) – p_y(r) −t_pp, p_x(r) – p_y(r − ŷ) +t_pp, p_x(r) – p_y(r + x̂) +t_pp, p_x(r) – p_y(r + x̂ − ŷ) −t_pp. p_x(r) – p_x(r + x̂) and p_y(r) – p_y(r + ŷ) −t′_pp.
- On the 2×2 cluster the same two orbitals can be connected through two images. The amplitudes add.
- The gap uses the lowest energies with N − 1, N and N + 1 holes at S_z = 1/2, 0 and 1/2, which contain every spin multiplet. The Lanczos runs for 8 Cu use single precision and stop at a residual of 10⁻³ eV. We estimate an error of at most 10⁻⁴ eV in the energies.

## Size correction in the issue

Estimate = exact cluster gap + (Hartree–Fock gap of the infinite plane − Hartree–Fock gap of the same cluster). It assumes that correlations do not change the size dependence. The difference between the estimates from 4 and 8 Cu shows how far this holds.

## License

The author’s original code, text, data and agent trajectories in this revision are licensed under a [custom license based on MITNC-1.1](LICENSE). It explicitly excludes **Anthropic, PBC**, Anthropic Ireland, Limited and their Controlled Group, including for training and evaluating Claude. Independent users retain the limited inference exception in Section 2(d). Third-party materials retain their own terms. Earlier grants and Physics Commons submission terms remain unchanged.
