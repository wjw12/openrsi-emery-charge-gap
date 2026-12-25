// Lowest energy of one (N_up, N_dn, symmetry) block by two-vector Lanczos in single precision. Called by gap.py.
//   big NUP NDN CHI_A CHI_B < input       input: n ncu U, the real matrix h (n x n), then two commuting permutations of order 2 (n numbers each)
// CHI_A, CHI_B = 1 or -1: symmetry characters. 0 0: no symmetry (all states). With symmetry NUP must be odd, so that no state is mapped to itself.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>
using namespace std;
typedef vector<float> F;
int n, ncu; double U; vector<double> h; int perm[4][64];

struct Strings {                                     // all states of k equal-spin holes
    vector<int> s, at; vector<vector<pair<int, float>>> hop; vector<double> e; vector<int> to[4]; vector<float> sg[4];
    Strings(int k) {
        at.assign(1 << n, -1);
        for (int x = 0; x < 1 << n; x++) if (__builtin_popcount(x) == k) { at[x] = s.size(); s.push_back(x); }
        hop.resize(s.size()); e.assign(s.size(), 0.);
        for (size_t a = 0; a < s.size(); a++) for (int j = 0; j < n; j++) if (s[a] >> j & 1) {
            e[a] += h[j * n + j];
            for (int i = 0; i < n; i++) if (!(s[a] >> i & 1) && h[i * n + j] != 0.) {      // c+_i c_j
                int lo = min(i, j), hi = max(i, j), between = s[a] & ((1 << hi) - 1) & ~((1 << (lo + 1)) - 1);
                hop[a].push_back({at[s[a] ^ (1 << i) ^ (1 << j)], float(__builtin_parity(between) ? -h[i * n + j] : h[i * n + j])});
            }
        }
        for (int g = 0; g < 4; g++) {                // g |a> = sg |to>
            to[g].resize(s.size()); sg[g].resize(s.size());
            for (size_t a = 0; a < s.size(); a++) {
                int out = 0, seen[64], m = 0, c = 0;
                for (int i = 0; i < n; i++) if (s[a] >> i & 1) { seen[m] = perm[g][i]; out |= 1 << seen[m++]; }
                for (int x = 0; x < m; x++) for (int y = x + 1; y < m; y++) c += seen[x] > seen[y];
                to[g][a] = at[out]; sg[g][a] = c & 1 ? -1 : 1;
            }
        }
    }
};

int main(int argc, char** argv) {
    int nu = atoi(argv[1]), nd = atoi(argv[2]), ca = atoi(argv[3]), cb = atoi(argv[4]); bool sym = ca;
    if (scanf("%d %d %lf", &n, &ncu, &U) != 3) return 1;
    h.resize(n * n); for (auto& x : h) if (scanf("%lf", &x) != 1) return 1;
    for (int i = 0; i < n; i++) perm[0][i] = i;
    for (int g = 1; g < 3; g++) for (int i = 0; i < n; i++) if (scanf("%d", &perm[g][i]) != 1) return 1;
    for (int i = 0; i < n; i++) perm[3][i] = perm[1][perm[2][i]];
    float chi[4] = {1, float(ca), float(cb), float(ca * cb)};
    Strings u(nu), d(nd); const size_t D = d.s.size();
    vector<int> rep, k(u.s.size(), -1), by(u.s.size(), 0);            // representative up states; every up state is by |rep>
    for (size_t a = 0; a < u.s.size(); a++) if (k[a] < 0) {
        for (int g = 0; g < (sym ? 4 : 1); g++) {
            int t = u.to[g][a]; if (g && k[t] >= 0) { fprintf(stderr, "state mapped to itself\n"); return 1; }
            k[t] = rep.size(); by[t] = g;
        }
        rep.push_back(a);
    }
    const size_t R = rep.size(); const int cu = (1 << ncu) - 1, W = 8;
    // a term h |a'> of the representative a: a' = g rep', psi(a', d') = chi(g) sg_u(g, rep') sg_d(g, d) c(rep', d) with d' = g d
    struct Term { int k; float x; }; vector<vector<Term>> term(R * 4);
    for (size_t r = 0; r < R; r++) for (auto& t : u.hop[rep[r]]) { int g = by[t.first]; term[r * 4 + g].push_back({k[t.first], t.second * chi[g] * u.sg[g][rep[k[t.first]]]}); }
    vector<int> h0(D + 1, 0), hi; F hx;
    for (size_t e = 0; e < D; e++) { for (auto& t : d.hop[e]) { hi.push_back(t.first); hx.push_back(t.second); } h0[e + 1] = hi.size(); }
    F v(R * D), w(R * D, 0.f); mt19937_64 rng(1); normal_distribution<float> gauss;
    for (auto& x : v) x = gauss(rng);
    auto dot = [&](const F& a, const F& b) { double s = 0; for (size_t r = 0; r < R; r++) { float t = 0; const float *p = &a[r * D], *q = &b[r * D];
        #pragma omp simd reduction(+ : t)
        for (size_t e = 0; e < D; e++) t += p[e] * q[e]; s += t; } return s; };
    double nv = sqrt(dot(v, v)); for (auto& x : v) x /= nv;
    vector<double> al, be; double last = 1e9, E = 0, res = 0; F t(D), X(D * W), Y(D * W);
    for (int it = 0; it < 500; it++) {
        for (size_t r0 = 0; r0 < R; r0 += W) {                        // w += H v, tiles of W rows for the down hops
            size_t m = min<size_t>(W, R - r0); fill(X.begin(), X.end(), 0.f);
            for (size_t q = 0; q < m; q++) { const float* p = &v[(r0 + q) * D]; for (size_t e = 0; e < D; e++) X[e * W + q] = p[e]; }
            for (size_t e = 0; e < D; e++) {
                float y[8] = {0};
                for (int z = h0[e]; z < h0[e + 1]; z++) { const float* p = &X[size_t(hi[z]) * W]; float x = hx[z];
                    #pragma omp simd
                    for (int q = 0; q < 8; q++) y[q] += x * p[q]; }
                memcpy(&Y[e * W], y, sizeof y);
            }
            for (size_t q = 0; q < m; q++) {
                size_t r = r0 + q; float* o = &w[r * D]; const float* p = &v[r * D]; int us = u.s[rep[r]]; double eu = u.e[rep[r]];
                for (size_t e = 0; e < D; e++) o[e] += Y[e * W + q] + float(eu + d.e[e] + U * __builtin_popcount(us & d.s[e] & cu)) * p[e];
                for (int g = 0; g < 4; g++) {
                    auto& T = term[r * 4 + g]; if (T.empty()) continue;
                    float* a = g ? t.data() : o; if (g) fill(t.begin(), t.end(), 0.f);
                    for (auto& s : T) { const float* p = &v[size_t(s.k) * D]; float x = s.x;
                        #pragma omp simd
                        for (size_t e = 0; e < D; e++) a[e] += x * p[e]; }
                    if (g) { const int* to = d.to[g].data(); const float* sg = d.sg[g].data(); for (size_t e = 0; e < D; e++) o[to[e]] += sg[e] * t[e]; }
                }
            }
        }
        double a = dot(v, w); for (size_t x = 0; x < w.size(); x++) w[x] -= float(a) * v[x];
        double b = sqrt(dot(w, w)); al.push_back(a); be.push_back(b);
        // lowest eigenvalue of the tridiagonal matrix by bisection, last component of its vector by recursion
        size_t M = al.size(); double lo = 1e9, up = 1e9;
        for (size_t i = 0; i < M; i++) { lo = min(lo, al[i] - (i ? be[i - 1] : 0) - (i + 1 < M ? be[i] : 0)); up = min(up, al[i]); }
        up += 1e-9; for (int z = 0; z < 80; z++) { double mid = (lo + up) / 2, q = 1; bool below = false;
            for (size_t i = 0; i < M; i++) { q = al[i] - mid - (i ? be[i - 1] * be[i - 1] / q : 0); if (q == 0) q = 1e-300; if (q < 0) { below = true; break; } }
            (below ? up : lo) = mid; }
        E = (lo + up) / 2; double y0 = 0, y1 = 1, s = 1; for (size_t i = 0; i + 1 < M; i++) { double y2 = -((al[i] - E) * y1 + (i ? be[i - 1] : 0) * y0) / be[i]; y0 = y1; y1 = y2; s += y1 * y1; if (s > 1e200) { y0 /= 1e100; y1 /= 1e100; s /= 1e200; } }
        res = fabs(b * y1) / sqrt(s);
        if (it > 20 && res < 1e-3 && fabs(E - last) < 1e-6) { printf("%.6f %.1e %zu\n", E, res, M); return 0; }
        last = E;
        for (size_t x = 0; x < w.size(); x++) { float z = w[x] / float(b); w[x] = -float(b) * v[x]; v[x] = z; }
    }
    fprintf(stderr, "not converged\n"); return 1;
}
