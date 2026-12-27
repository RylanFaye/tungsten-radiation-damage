// Fast version of kmc_accumulate.py: same physics, hundreds of times quicker.
// kmc_fast.py compiles and runs this for you.
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#define METAL 1                                      // this grid point is a tungsten site
#define SURF 2                                       // this site is on a surface
#define VAC 4                                        // this site is empty (a vacancy)
static const double KB = 8.617e-5, NU = 1e13, EM_V = 1.7, EM_I = 0.05, E_ROT = 0.38, A0 = 3.165;  // same numbers as kmc.py

typedef struct { uint64_t s[4]; } Rng;               // random number generator (xoshiro256+)
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t next(Rng *r) {
    uint64_t *s = r->s, out = s[0] + s[3], t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return out;
}
static inline double uni(Rng *r) { return (next(r) >> 11) * 0x1.0p-53; }  // random number from 0 to 1
static inline uint32_t below(Rng *r, uint32_t n) { return (uint32_t)(((next(r) >> 32) * (uint64_t)n) >> 32); }  // random whole number
static void seed_rng(Rng *r, uint64_t x) {
    for (int i = 0; i < 4; i++) { x += 0x9e3779b97f4a7c15ULL; uint64_t z = x;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; r->s[i] = z ^ (z >> 31); }
}
static inline int wrap(int a, int M) { return a < 0 ? a + M : (a >= M ? a - M : a); }  // go around the edge of the box
static inline int modp(int a, int M) { int r = a % M; return r < 0 ? r + M : r; }
#define AT(x, y, z) (((int64_t)(x) * M + (y)) * M + (z))

static const int8_t SH[14][3] = {{-1,-1,-1},{-1,-1,1},{-1,1,-1},{-1,1,1},{1,-1,-1},{1,-1,1},{1,1,-1},{1,1,1},
                                 {2,0,0},{-2,0,0},{0,2,0},{0,-2,0},{0,0,2},{0,0,-2}};  // 8 nearest + 6 next-nearest sites
static const int8_t D111[4][3] = {{1,1,1},{1,1,-1},{1,-1,1},{-1,1,1}};  // directions interstitials glide

typedef struct { int16_t x, y, z; } Site;

static inline int vac_neighbors(const uint8_t *g, int M, int x, int y, int z) {  // vacancies right next to this site
    int n = 0;
    for (int k = 0; k < 8; k++) n += (g[AT(wrap(x + SH[k][0], M), wrap(y + SH[k][1], M), wrap(z + SH[k][2], M))] & VAC) != 0;
    return n;
}

// mode 0: cascades only at symmetry-equivalent spots (nops > 0), or anywhere in bulk (nops == 0)
// mode 1: cascades anywhere in the metal; near a surface (closer than near_cells) use the second cascade set
// tot: cascades, vac_in, recombined, sia_surface, sia_escaped, vac_surface, vac_gb, hops, steps, vac_left
int simulate(int M, uint8_t *g, double h, int nlib, const int *voff, const int *vac, const int *soff, const int *sia,
             int nlib_deep, int nops, const int *ops, int mode, const uint8_t *near_surface,
             double T, double rate, double dose_max, double grain_nm, double eb, uint64_t seed, int64_t max_steps,
             int nsamp, double *samples, int *nsamples, int64_t *tot) {
    Rng R; seed_rng(&R, seed);
    int64_t n_sites = 0, G = (int64_t)M * M * M;
    for (int64_t i = 0; i < G; i++) { g[i] &= ~VAC; n_sites += g[i] & METAL; }
    double kT = KB * T, r_hop = NU * exp(-EM_V / kT), D = A0 * A0 * r_hop;
    double k_gb = grain_nm <= 0 ? 0 : D * 60.0 / ((grain_nm * 10) * (grain_nm * 10));
    double dt_c = (0.8 * 10000 / 180.0) / (n_sites * rate);
    int64_t nc = llround(dose_max / rate / dt_c);
    double r_glide = 2 * NU * exp(-EM_I / kT), r_rot = 3 * NU * exp(-E_ROT / kT), p_rot = r_rot / (r_glide + r_rot);
    double esc2 = (150.0 / h) * (150.0 / h), per = 8 * r_hop + k_gb, p_gb = k_gb / per;
    double boltz[16]; for (int i = 0; i < 16; i++) boltz[i] = exp(-eb * i / kT);
    int64_t cap = 1 << 16, n = 0; Site *V = malloc(cap * sizeof(Site));
    int se = nc / nsamp > 0 ? nc / nsamp : 1; *nsamples = 0; memset(tot, 0, 10 * sizeof(int64_t));
    int maxsia = 0; for (int i = 0; i < nlib; i++) if (soff[i + 1] - soff[i] > maxsia) maxsia = soff[i + 1] - soff[i];
    int *order = malloc((maxsia + 1) * sizeof(int)); int64_t left = max_steps;
    for (int64_t c = 0; c < nc; c++) {
        int which = below(&R, nlib_deep), p[3] = {0, 1, 2}, s[3] = {1, 1, 1}, t[3] = {0, 0, 0};
        if (mode == 1) {                                 // pick any metal site as the middle of the cascade
            int x, y, z; do { x = below(&R, M); y = below(&R, M); z = below(&R, M); } while (!(g[AT(x, y, z)] & METAL));
            if (nlib > nlib_deep && near_surface[AT(x, y, z)]) which = nlib_deep + below(&R, nlib - nlib_deep);
            for (int i = 2; i > 0; i--) { int j = below(&R, i + 1), q = p[i]; p[i] = p[j]; p[j] = q; }  // random rotation
            for (int i = 0; i < 3; i++) s[i] = below(&R, 2) ? 1 : -1;
            t[0] = x; t[1] = y; t[2] = z;
        } else if (nops == 0) {                          // bulk: anywhere
            int b = below(&R, 2); for (int i = 0; i < 3; i++) t[i] = below(&R, M / 2) * 2 + b;
        } else { const int *o = ops + 9 * below(&R, nops); for (int i = 0; i < 3; i++) { p[i] = o[i]; s[i] = o[3 + i]; t[i] = o[6 + i]; } }
        for (int i = voff[which]; i < voff[which + 1]; i++) {  // add the new vacancies
            const int *v = vac + 3 * i; int x = modp(v[p[0]] * s[0] + t[0], M), y = modp(v[p[1]] * s[1] + t[1], M), z = modp(v[p[2]] * s[2] + t[2], M);
            uint8_t *q = g + AT(x, y, z); if (!(*q & METAL) || (*q & (SURF | VAC))) continue;
            *q |= VAC; if (n == cap) V = realloc(V, (cap *= 2) * sizeof(Site)); V[n++] = (Site){x, y, z}; tot[1]++;
        }
        int ns = soff[which + 1] - soff[which];
        for (int i = 0; i < ns; i++) order[i] = i;
        for (int i = ns - 1; i > 0; i--) { int j = below(&R, i + 1), q = order[i]; order[i] = order[j]; order[j] = q; }
        for (int m = 0; m < ns; m++) {                   // interstitials glide until they are gone
            const int *v = sia + 3 * (soff[which] + order[m]);
            int st[3], w[3], d = below(&R, 4); for (int i = 0; i < 3; i++) st[i] = w[i] = modp(v[p[i]] * s[i] + t[i], M);
            for (int k = 0;; k++) {
                int x = modp(w[0], M), y = modp(w[1], M), z = modp(w[2], M); uint8_t q = g[AT(x, y, z)];
                if (!(q & METAL) || (q & SURF)) { tot[3]++; break; }  // reached a surface
                int hit = 0;
                for (int j = 0; j < 14 && !hit; j++) {
                    int a = wrap(x + SH[j][0], M), b = wrap(y + SH[j][1], M), e = wrap(z + SH[j][2], M);
                    if (g[AT(a, b, e)] & VAC) {          // fell into a vacancy, both disappear
                        g[AT(a, b, e)] &= ~VAC; hit = 1;
                        for (int64_t i = n - 1; i >= 0; i--) if (V[i].x == a && V[i].y == b && V[i].z == e) { V[i] = V[--n]; break; }
                    }
                }
                if (hit) { tot[2]++; break; }
                double r2 = 0; for (int i = 0; i < 3; i++) r2 += (double)(w[i] - st[i]) * (w[i] - st[i]);
                if (r2 > esc2 || k > 2000000) { tot[4]++; break; }  // got far away
                if (uni(&R) < p_rot) d = below(&R, 4);
                else { int sg = below(&R, 2) ? 1 : -1; for (int i = 0; i < 3; i++) w[i] += sg * D111[d][i]; }
            }
        }
        tot[0]++;
        double time = 0;
        while (n > 0 && left > 0) {                      // vacancies hop until the next cascade
            time += -log(1.0 - uni(&R)) / (n * per); if (time > dt_c) break;
            left--; tot[8]++;
            int64_t i = below(&R, (uint32_t)n); Site v = V[i];
            if (uni(&R) < p_gb) { g[AT(v.x, v.y, v.z)] &= ~VAC; V[i] = V[--n]; tot[6]++; continue; }  // lost to a grain boundary
            const int8_t *d = SH[next(&R) >> 61];
            int x = wrap(v.x + d[0], M), y = wrap(v.y + d[1], M), z = wrap(v.z + d[2], M); uint8_t q = g[AT(x, y, z)];
            if (!(q & METAL) || (q & VAC)) continue;     // blocked
            if (eb > 0) {                                // sticking to other vacancies makes it harder to leave
                int lost = vac_neighbors(g, M, v.x, v.y, v.z);
                if (lost > 0) { lost -= vac_neighbors(g, M, x, y, z) - 1; if (lost > 0 && uni(&R) > boltz[lost]) continue; }
            }
            tot[7]++; g[AT(v.x, v.y, v.z)] &= ~VAC;
            if (q & SURF) { V[i] = V[--n]; tot[5]++; continue; }  // reached a surface and disappeared
            g[AT(x, y, z)] |= VAC; V[i] = (Site){x, y, z};
        }
        if (left <= 0) break;
        if (c % se == 0 || c == nc - 1) { samples[2 * *nsamples] = (c + 1) * dt_c * rate; samples[2 * *nsamples + 1] = 1e6 * n / n_sites; ++*nsamples; }
    }
    tot[9] = n; free(V); free(order); return left <= 0;
}
