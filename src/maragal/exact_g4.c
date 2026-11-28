// Decide whether Maragal_1 (k=4, parts <= 60) has a partition of volume <= T-1.
// Every 4-way partition (parts p in 0..3, bits x = p&1, y = p>>1) induces three 2-way splits x, y, z=x^y.
// Their cut-column masks A, B, C satisfy C = (A^B) | S with S within A&B. Column labels are then fixed by
// orientations, except columns in S (>= 3 parts). Pruning: colcost >= |A|B| + |S| (+1 per 4-part column),
// rowcost >= max(rx, ry, rz, ceil((rx+ry+rz)/2)) with r from the exact 2-way table rtab.bin.
// Leaves get an exact check: choose a part set P_r per row hitting every column label in the row, pay
// sum(|P_r|-1), and require Hall's condition: for every proper nonempty part set Q, the nonzeros whose
// allowed set P_r & S_c meets Q number at least 234 - 60*(4-|Q|).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
static int NR, NC, rowmask[64], rowlen[64], colw[14];
static int npat, patmask[64], patmult[64];
static uint8_t *tab; static int pow3[15], rmin[1 << 14];
static int T;
static long long ntriples, nlabel, nleaf, nfeas, nsearch;
static int need[16], NZ, CAP, MINP, FULL;
static int lab[14];
// ---------- exact leaf check ----------
static int nopt[64], optP[64][16], optcost[64][16], optcov[64][16][16];
static int sufmax[65][16], sufmin[65];
static int cov[16];
#define BMAX 40
static int rstart[65];
static short best[70][BMAX + 1][16];
static int found;
static int chosen[64][16];
static int rec(int t, int budget);
static inline int bound_ok(int rho, int budget);
static int recpat(int t, int i, int left, int budget) {
    if (found) return 1;
    if (left == 0) { for (int k = i; k < nopt[t]; k++) chosen[t][k] = 0; return rec(t + 1, budget); }
    if (i == nopt[t]) return 0;
    // option i taken j times, j from left down to 0
    int c = optcost[t][i];
    int maxj = c ? (budget / c < left ? budget / c : left) : left;
    for (int j = maxj; j >= 0; j--) {
        if (i == nopt[t] - 1 && j != left) break;  // last option must take the rest
        chosen[t][i] = j;
        for (int Q = 1; Q < 15; Q++) cov[Q] += j * optcov[t][i][Q];
        int ok = 1;
        if (bound_ok(rstart[t] + patmult[t] - (left - j), budget - j * c) && recpat(t, i + 1, left - j, budget - j * c)) ok = 2;
        for (int Q = 1; Q < 15; Q++) cov[Q] -= j * optcov[t][i][Q];
        if (ok == 2) return 1;
    }
    return 0;
}
static int curB;
static inline int bound_ok(int rho, int budget) {
    if (budget > curB) budget = curB;
    if (best[rho][budget][0] < 0) return 0;
    for (int Q = 1; Q < 15; Q++) if (cov[Q] + best[rho][budget][Q] < need[Q]) return 0;
    return 1;
}
static int rec(int t, int budget) {
    nsearch++;
    if (budget < sufmin[t]) return 0;
    for (int Q = 1; Q < 15; Q++) if (cov[Q] + sufmax[t][Q] < need[Q]) return 0;
    if (!bound_ok(rstart[t], budget)) return 0;
    if (t == npat) { found = 1; return 1; }
    return recpat(t, 0, patmult[t], budget);
}
static int leafcheck(int budget) {
    // cntR[t][R] = number of columns of pattern t whose label meets part set R
    static int cntR[64][16];
    for (int t = 0; t < npat; t++) {
        int len = __builtin_popcount(patmask[t]);
        for (int R = 0; R < 16; R++) cntR[t][R] = 0;
        for (int c = 0; c < NC; c++) if (patmask[t] >> c & 1) for (int R = 1; R < 16; R++) if (lab[c] & R) cntR[t][R]++;
        int U = 0; for (int c = 0; c < NC; c++) if (patmask[t] >> c & 1) U |= lab[c];
        nopt[t] = 0;
        for (int P = 1; P < 16; P++) {
            if ((P & ~U) || cntR[t][P] != len) continue;   // P within the row's parts and hitting every column
            int k = nopt[t]++; optP[t][k] = P; optcost[t][k] = __builtin_popcount(P) - 1;
            for (int Q = 1; Q < 15; Q++) optcov[t][k][Q] = cntR[t][P & Q];
        }
        if (nopt[t] == 0) return 0;
    }
    for (int Q = 0; Q < 16; Q++) sufmax[npat][Q] = 0; sufmin[npat] = 0;
    for (int t = npat - 1; t >= 0; t--) {
        int mc = 99; for (int k = 0; k < nopt[t]; k++) if (optcost[t][k] < mc) mc = optcost[t][k];
        sufmin[t] = sufmin[t + 1] + patmult[t] * mc;
        for (int Q = 1; Q < 15; Q++) { int mx = 0; for (int k = 0; k < nopt[t]; k++) if (optcov[t][k][Q] > mx) mx = optcov[t][k][Q]; sufmax[t][Q] = sufmax[t + 1][Q] + patmult[t] * mx; }
    }
    if (sufmin[0] > budget) return 0;
    for (int Q = 1; Q < 15; Q++) if (sufmax[0][Q] < need[Q]) return 0;
    int Bt = budget > BMAX ? BMAX : budget; curB = Bt;
    rstart[0] = 0; for (int t = 0; t < npat; t++) rstart[t + 1] = rstart[t] + patmult[t];
    int NRR = rstart[npat];
    for (int b = 0; b <= Bt; b++) for (int Q = 0; Q < 16; Q++) best[NRR][b][Q] = 0;
    for (int t = npat - 1; t >= 0; t--) for (int rr = rstart[t + 1] - 1; rr >= rstart[t]; rr--)
        for (int b = 0; b <= Bt; b++) for (int Q = 0; Q < 15; Q++) {
            int bestv = -1;
            for (int k = 0; k < nopt[t]; k++) { int cst = optcost[t][k]; if (cst > b || best[rr + 1][b - cst][0] < 0) continue; int v = (Q == 0 ? 0 : optcov[t][k][Q]) + best[rr + 1][b - cst][Q]; if (v > bestv) bestv = v; }
            best[rr][b][Q] = (short)bestv;
        }
    if (!bound_ok(0, Bt)) return 0;
    memset(cov, 0, sizeof cov); found = 0;
    rec(0, budget);
    return found;
}
// ---------- enumeration ----------
static FILE *feasout;
static void labels_and_check(int A, int B, int S, int ox, int oy, int oz, int lbrow) {
    int N = ~(A | B) & FULL, AmB = A & ~B, BmA = B & ~A, I = A & B & ~S;
    for (int c = 0; c < NC; c++) {
        int b = 1 << c, L = 0;
        for (int p = 0; p < 4; p++) {
            int x = p & 1, y = p >> 1, z = x ^ y;
            if ((N & b) && x == (ox >> c & 1) && y == (oy >> c & 1)) L |= 1 << p;
            if ((AmB & b) && y == (oy >> c & 1)) L |= 1 << p;
            if ((BmA & b) && x == (ox >> c & 1)) L |= 1 << p;
            if ((I & b) && z == (oz >> c & 1)) L |= 1 << p;
        }
        lab[c] = L;
    }
    // S columns: 3-part (cost 2) or 4-part (cost 3) labels
    int scols[14], ns = 0; for (int c = 0; c < NC; c++) if (S >> c & 1) scols[ns++] = c;
    int base = __builtin_popcount(A | B) + __builtin_popcount(S);
    long long combos = 1; for (int i = 0; i < ns; i++) combos *= 5;
    for (long long code = 0; code < combos; code++) {
        long long x = code; int extra = 0;
        for (int i = 0; i < ns; i++) { int d = x % 5; x /= 5; lab[scols[i]] = d < 4 ? (15 & ~(1 << d)) : 15; if (d == 4) extra++; }
        int budget = T - 1 - base - extra;
        if (budget < lbrow) continue;
        nlabel++;
        int Wp[4] = {0};
        for (int c = 0; c < NC; c++) for (int p = 0; p < 4; p++) if (lab[c] >> p & 1) Wp[p] += colw[c];
        if (Wp[0] < MINP || Wp[1] < MINP || Wp[2] < MINP || Wp[3] < MINP) continue;
        nleaf++;
        if (leafcheck(budget)) {
            nfeas++;
            fprintf(feasout, "%d %d %d |", A, B, S); for (int c = 0; c < NC; c++) fprintf(feasout, " %d", lab[c]); fprintf(feasout, " | budget %d |", budget);
            for (int t = 0; t < npat; t++) for (int k = 0; k < nopt[t]; k++) if (chosen[t][k]) fprintf(feasout, " %d:%d:%d", patmask[t], optP[t][k], chosen[t][k]);
            fprintf(feasout, "\n");
        }
    }
}
int main(int argc, char **argv) {
    T = atoi(argv[1]); feasout = fopen(argv[2], "w");
    FILE *f = fopen(argv[6], "r");
    if (fscanf(f, "%d %d", &NR, &NC) != 2) return 1;
    char buf[256]; fgets(buf, sizeof buf, f);
    for (int r = 0; r < NR; r++) { fgets(buf, sizeof buf, f); char *p = buf; int v, k; while (sscanf(p, "%d%n", &v, &k) == 1) { rowmask[r] |= 1 << v; rowlen[r]++; colw[v]++; p += k; } }
    for (int r = 0; r < NR; r++) { int t; for (t = 0; t < npat; t++) if (patmask[t] == rowmask[r]) break; if (t == npat) { patmask[npat] = rowmask[r]; patmult[npat++] = 0; } patmult[t]++; }
    NZ = 0; for (int r = 0; r < NR; r++) NZ += rowlen[r];
    CAP = (103 * ((NZ + 3) / 4)) / 100; MINP = NZ - 3 * CAP; if (MINP < 0) MINP = 0; FULL = (1 << NC) - 1;
    for (int Q = 1; Q < 15; Q++) need[Q] = NZ - CAP * (4 - __builtin_popcount(Q));
    pow3[0] = 1; for (int i = 1; i <= 14; i++) pow3[i] = pow3[i - 1] * 3;
    tab = malloc(pow3[NC]); FILE *tf = fopen(argv[7], "rb"); if (fread(tab, 1, pow3[NC], tf) != (size_t)pow3[NC]) return 1; fclose(tf);
    FILE *df = fopen(argv[8], "r"); int M, D; while (fscanf(df, "%d %d", &M, &D) == 2) rmin[M] = D - __builtin_popcount(M);
    int *xs = malloc(sizeof(int) * 16384), *xr = malloc(sizeof(int) * 16384), *ys = malloc(sizeof(int) * 16384), *yr = malloc(sizeof(int) * 16384);
    int *zs = malloc(sizeof(int) * 16384), *zr = malloc(sizeof(int) * 16384);
    int *head = malloc(sizeof(int) * 16384), *nxt = malloc(sizeof(int) * 16384);
    for (int k = 0; k < 16384; k++) head[k] = -1;
    // idx(shared M, orientation o) = sum over c in M of 2*3^c + sum over c not in M of o_c*3^c
    static int lo3[128], hi3[128];
    for (int m = 0; m < 128; m++) { int a = 0, b = 0; for (int c = 0; c < 7; c++) if (m >> c & 1) { a += pow3[c]; b += pow3[c + 7]; } lo3[m] = a; hi3[m] = b; }
    #define SUM3(m) (lo3[(m) & 127] + hi3[((m) >> 7) & 127])
    time_t t0 = time(NULL);
    for (int A = 0; A < (1 << NC); A++) {
        if (argc > 9 && (A & 255) == 0) { fprintf(stderr, "A %d triples %lld leaves %lld feas %lld search %lld t %ld\n", A, ntriples, nleaf, nfeas, nsearch, (long)(time(NULL) - t0)); fflush(stderr); }
        int rA = rmin[A]; if (__builtin_popcount(A) + rA > T - 1) continue;
        for (int B = A; B < (1 << NC); B++) {
            int rB = rmin[B], u = __builtin_popcount(A | B);
            if (u + (rA > rB ? rA : rB) > T - 1) continue;
            int Iall = A & B;
            for (int S = Iall;; S = (S - 1) & Iall) {
                int C = (A ^ B) | S;
                if (C >= B) {   // canonical order A <= B <= C under the S3 action on the three bisections
                    int rC = rmin[C], s = __builtin_popcount(S);
                    int lb = rA > rB ? rA : rB; if (rC > lb) lb = rC; int h = (rA + rB + rC + 1) / 2; if (h > lb) lb = h;
                    if (u + s + lb <= T - 1 && (atoi(argv[3]) < 0 || (A == atoi(argv[3]) && B == atoi(argv[4]) && S == atoi(argv[5])))) {
                        ntriples++;
                        if (argc > 9 && (ntriples & 16383) == 0) { fprintf(stderr, "tri %lld A %d leaves %lld feas %lld search %lld t %ld\n", ntriples, A, nleaf, nfeas, nsearch, (long)(time(NULL) - t0)); fflush(stderr); }
                        int br = T - 1 - u - s;
                        int notA = ~A & FULL, notB = ~B & FULL, N = notA & notB, I = A & B & ~S, notC = ~C & FULL;
                        int fixx = notA & -notA, fixy = notB & -notB;
                        int baseA = 2 * SUM3(A), baseB = 2 * SUM3(B), baseC = 2 * SUM3(C);
                        int nx = 0, ny = 0, nz = 0;
                        for (int o = notA;; o = (o - 1) & notA) { if (!(o & fixx)) { int r = tab[baseA + SUM3(o)]; if (r <= br) { xs[nx] = o; xr[nx++] = r; } } if (o == 0) break; }
                        for (int o = notB;; o = (o - 1) & notB) { if (!(o & fixy)) { int r = tab[baseB + SUM3(o)]; if (r <= br) { ys[ny] = o; yr[ny++] = r; } } if (o == 0) break; }
                        for (int o = notC;; o = (o - 1) & notC) { int r = tab[baseC + SUM3(o)]; if (r <= br) { zs[nz] = o; zr[nz++] = r; } if (o == 0) break; }
                        // bucket y orientations by their projection on N
                        for (int j = 0; j < ny; j++) { int k = ys[j] & N; nxt[j] = head[k]; head[k] = j; }
                        for (int i = 0; i < nx; i++) for (int q = 0; q < nz; q++) {
                            int lxz = xr[i] > zr[q] ? xr[i] : zr[q]; if (lxz > br) continue;
                            int key = (xs[i] ^ zs[q]) & N;   // on N the z orientation is x ^ y
                            for (int j = head[key]; j >= 0; j = nxt[j]) {
                                int l = lxz > yr[j] ? lxz : yr[j]; int hh = (xr[i] + yr[j] + zr[q] + 1) / 2; if (hh > l) l = hh;
                                if (l <= br) labels_and_check(A, B, S, xs[i], ys[j], zs[q] & I, l);
                            }
                        }
                        for (int j = 0; j < ny; j++) head[ys[j] & N] = -1;
                    }
                }
                if (S == 0) break;
            }
        }
    }
    fclose(feasout);
    printf("T %d triples %lld labelings %lld leaves %lld leafsearch %lld feasible %lld\n", T, ntriples, nlabel, nleaf, nsearch, nfeas);
    return 0;
}
