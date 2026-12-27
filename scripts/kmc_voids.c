// Vacancies walk around until they find a void, a surface or a grain boundary. Voids grow when they catch one.
// kmc_voids.py compiles and runs this for you.
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
typedef struct { uint64_t s[4]; } Rng;               // random number generator (xoshiro256+), same as kmc_fast.c
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t next(Rng *r) {
    uint64_t *s = r->s, out = s[0] + s[3], t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
    return out;
}
static inline double uni(Rng *r) { return (next(r) >> 11) * 0x1.0p-53; }  // random number from 0 to 1
static void seed_rng(Rng *r, uint64_t x) {
    for (int i = 0; i < 4; i++) { x += 0x9e3779b97f4a7c15ULL; uint64_t z = x;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; r->s[i] = z ^ (z >> 31); }
}
static inline int wrap(int a, int M) { return a < 0 ? a + M : (a >= M ? a - M : a); }  // go around the edge of the box
#define AT(x, y, z) (((int64_t)(x) * M + (y)) * M + (z))

// grid: 0 = empty space, 1 = tungsten, 2 = tungsten within 5 nm of a surface, 10 and up = inside void number (value - 10)
static void paint(uint8_t *g, int M, const int *c, double radius, uint8_t id) {  // mark every point inside a void
    int k = (int)ceil(radius);
    for (int x = -k; x <= k; x++) for (int y = -k; y <= k; y++) for (int z = -k; z <= k; z++)
        if (x * x + y * y + z * z <= radius * radius) {
            uint8_t *q = g + AT(wrap(c[0] + x, M), wrap(c[1] + y, M), wrap(c[2] + z, M));
            if (*q == 1 || *q == 2) *q = id;         // only metal can turn into void
        }
}

// h = grid step in nm, walkers = how many loose vacancies to release, boost = extra vacancies made near a surface
// fate: caught by voids, reached a surface, reached a grain boundary
int grow(uint8_t *g, int M, double h, int nv, double r0, int64_t walkers, double boost, double p_grain,
         uint64_t seed, double *radius, int64_t *fate) {
    Rng R; seed_rng(&R, seed);
    double site = pow(2 * h, 3) / 2;                 // space taken by one tungsten atom in nm3
    double shape = 3 / (4 * 3.14159265358979);
    int (*c)[3] = malloc((nv + 1) * sizeof *c);
    double *vol = malloc((nv + 1) * sizeof(double)), *drawn = malloc((nv + 1) * sizeof(double));
    for (int i = 0; i < nv; i++) {                   // put starter voids at random places inside the metal
        for (;;) {
            int ok = 1, k = (int)ceil(r0 / h);
            for (int j = 0; j < 3; j++) c[i][j] = (int)(uni(&R) * M);
            for (int j = 0; j < 27 && ok; j++) {     // the whole void has to fit in the metal
                int a = wrap(c[i][0] + (j % 3 - 1) * k, M), b = wrap(c[i][1] + (j / 3 % 3 - 1) * k, M), e = wrap(c[i][2] + (j / 9 - 1) * k, M);
                uint8_t q = g[AT(a, b, e)]; ok = q == 1 || q == 2;
            }
            if (ok) break;
        }
        vol[i] = r0 * r0 * r0 / shape; drawn[i] = r0; paint(g, M, c[i], r0 / h, 10 + i);
    }
    fate[0] = fate[1] = fate[2] = 0;
    for (int64_t w = 0; w < walkers; w++) {
        int x, y, z; uint8_t q;
        for (;;) {                                   // start on a random atom, more often near a surface if boost > 1
            int b = next(&R) >> 63;                  // tungsten atoms sit at all-even or all-odd grid points
            x = 2 * (int)(uni(&R) * (M / 2)) + b; y = 2 * (int)(uni(&R) * (M / 2)) + b; z = 2 * (int)(uni(&R) * (M / 2)) + b;
            q = g[AT(x, y, z)];
            if (q == 2 || (q == 1 && uni(&R) * boost < 1)) break;
        }
        for (;;) {                                   // hop until something catches it
            uint64_t r = next(&R);
            x = wrap(x + ((r >> 63) ? 1 : -1), M); y = wrap(y + ((r >> 62 & 1) ? 1 : -1), M); z = wrap(z + ((r >> 61 & 1) ? 1 : -1), M);
            q = g[AT(x, y, z)];
            if (q == 0) { fate[1]++; break; }        // reached a surface and disappeared
            if (q >= 10) {                           // fell into a void, which gets one atom bigger
                int i = q - 10; fate[0]++; vol[i] += site;
                double now = cbrt(vol[i] * shape);
                if (now > drawn[i] + 0.04) { drawn[i] = now; paint(g, M, c[i], now / h, q); }  // redraw it once it has grown a bit
                break;
            }
            if ((r & 0xFFFFFFFFFFULL) * 0x1.0p-40 < p_grain) { fate[2]++; break; }  // reached a far away grain boundary
        }
    }
    for (int i = 0; i < nv; i++) radius[i] = cbrt(vol[i] * shape);
    free(c); free(vol); free(drawn); return 0;
}
