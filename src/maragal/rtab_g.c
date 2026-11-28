// For every column-state vector v in {0,1,2}^14 (0: only on side 0, 1: only on side 1, 2: either side),
// compute r(v) = min number of cut rows of a 2-way split of Maragal_1 with side-0 load in [114,120].
// A row may stay whole on side 0 (needs no side-1-only column), whole on side 1 (needs no side-0-only
// column), or be cut (side-0 count anywhere in [#side0-only, #side0-only + #either]). Stored as uint8
// (LIM+1 means > LIM). Also reports, per shared mask M, Dmin(M) = |M| + min over orientations of r.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define W 4
#define LIM 30
typedef struct { uint64_t w[W]; } bs;
static int NR, NC, rowlen[64], rowmask[64];
static int HLO, HHI;
static inline void shl(bs *d, const bs *s, int k) {
    int q = k / 64, r = k % 64;
    for (int i = W - 1; i >= 0; i--) {
        uint64_t v = 0;
        if (i - q >= 0) { v = s->w[i - q] << r; if (r && i - q - 1 >= 0) v |= s->w[i - q - 1] >> (64 - r); }
        d->w[i] = v;
    }
}
static inline void orr(bs *d, const bs *s) { for (int i = 0; i < W; i++) d->w[i] |= s->w[i]; }
static inline void smear(bs *x, int s) { int done = 0; bs t; while (done < s) { int step = done + 1 <= s - done ? done + 1 : s - done; shl(&t, x, step); orr(x, &t); done += step; } }
static int mincut(int m0, int m1) {
    static bs reach[2][LIM + 1];
    memset(reach, 0, sizeof reach);
    reach[0][0].w[0] = 1;
    int cur = 0;
    for (int r = 0; r < NR; r++) {
        int a = __builtin_popcount(rowmask[r] & m0), b = __builtin_popcount(rowmask[r] & m1), s = rowlen[r] - a - b;
        int nx = cur ^ 1;
        for (int k = 0; k <= LIM; k++) {
            bs acc; memset(&acc, 0, sizeof acc); bs t;
            if (b == 0) { shl(&t, &reach[cur][k], rowlen[r]); orr(&acc, &t); }
            if (a == 0) orr(&acc, &reach[cur][k]);
            if (k > 0) { shl(&t, &reach[cur][k - 1], a); smear(&t, s); orr(&acc, &t); }
            reach[nx][k] = acc;
        }
        cur = nx;
    }
    for (int k = 0; k <= LIM; k++) for (int L = HLO; L <= HHI; L++) if (reach[cur][k].w[L / 64] >> (L % 64) & 1) return k;
    return LIM + 1;
}
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "r");
    if (fscanf(f, "%d %d", &NR, &NC) != 2) return 1;
    char buf[256]; fgets(buf, sizeof buf, f);
    for (int r = 0; r < NR; r++) { fgets(buf, sizeof buf, f); char *p = buf; int v, k; while (sscanf(p, "%d%n", &v, &k) == 1) { rowmask[r] |= 1 << v; rowlen[r]++; p += k; } }
    int NZ = 0; for (int i = 0; i < NR; i++) NZ += rowlen[i];
    int CAP = (103 * ((NZ + 3) / 4)) / 100, MINP = NZ - 3 * CAP; if (MINP < 0) MINP = 0;
    HLO = NZ - 2 * CAP; if (HLO < 2 * MINP) HLO = 2 * MINP; HHI = 2 * CAP; if (HHI > NZ - 2 * MINP) HHI = NZ - 2 * MINP;
    int N3 = 1; for (int i = 0; i < NC; i++) N3 *= 3;
    uint8_t *tab = malloc(N3);
    static int dmin[1 << 14];
    for (int M = 0; M < (1 << NC); M++) dmin[M] = 999;
    for (int idx = 0; idx < N3; idx++) {
        int x = idx, m0 = 0, m1 = 0;
        for (int c = 0; c < NC; c++) { int d = x % 3; x /= 3; if (d == 0) m0 |= 1 << c; else if (d == 1) m1 |= 1 << c; }
        int r = mincut(m0, m1);
        tab[idx] = (uint8_t)r;
        int M = ~(m0 | m1) & ((1 << NC) - 1);
        int D = __builtin_popcount(M) + r;
        if (D < dmin[M]) dmin[M] = D;
    }
    FILE *o = fopen(argv[2], "wb"); fwrite(tab, 1, N3, o); fclose(o);
    o = fopen(argv[3], "w"); for (int M = 0; M < (1 << NC); M++) fprintf(o, "%d %d\n", M, dmin[M]); fclose(o);
    return 0;
}
