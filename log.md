# Log

25 December 2026

1. **Model in real space.** The hopping matrices on 4 and 8 Cu have the levels of the Bloch matrix to 10⁻¹⁴ eV. At U = 0 the many-body energies are sums of one-body levels. The singlet–triplet splitting of P1 on 4 Cu is 209.76 meV, as in an older program of ours.
2. **4 Cu.** Gaps 2.3253, 2.5859 and 3.0119 eV. Boundary phases move the P1 gap between 2.209 and 3.061 eV.
3. **8 Cu.** A first version in NumPy needed almost half an hour for the smallest sector on a busy machine. `big.cpp` uses the two translations of order 2 for the 9-hole sector. It agrees with the NumPy version for 5 holes on 4 Cu (10⁻⁶ eV) and for 7 and 8 holes of P2 on 8 Cu (10⁻⁶ eV). For P2 the sectors were run one by one, for P1 and P3 with `python3 gap.py tilted`.
4. **High-spin hole on 8 Cu.** The lowest 9-hole state is in the block with momenta (0,0) and (π,π). The sector with S_z = −3/2 has the same lowest energy, so its spin is at least 3/2. The block with momenta (±π/2, ±π/2) lies 0.12 to 0.14 eV higher.
5. **Hartree–Fock size correction.** Large on 4 Cu (−0.47 to −0.71 eV), small on 8 Cu (−0.03 to −0.04 eV). The corrected gaps from the two clusters differ by 0.12 to 0.26 eV.
6. **Literature.** Related parameter sets in Kung et al. 2016, Vitali et al. 2019, Cui et al. 2020 and White and Scalapino 2015. No gap for these three sets, and in Kung et al. the Monte Carlo gap falls by a factor of two between 4 and 16 Cu (1.6 and 0.77 eV).
7. **Not tried.** Density-matrix renormalization, constrained-path or variational Monte Carlo, larger clusters.
