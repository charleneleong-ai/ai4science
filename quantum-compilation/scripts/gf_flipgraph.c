/* Flip-graph random walk for low-rank decompositions of a 3-tensor over GF(2) or GF(4).
 *
 * A flip rewrites two terms that share a factor up to a scalar, x⊗y⊗z + λx⊗y'⊗z', into
 * x⊗(y + μλy')⊗z + λx⊗y'⊗(z' + μz): the tensor is unchanged, and a factor that becomes zero, or
 * two terms that come to share two factors, lower the rank. Shared factors grow scarce as the rank
 * falls, so when no flip is available, or after `plateau` flips without a new best, the walk splits
 * a term (rank + 1) to make new pairs, up to `slack` above its best; past that it returns to its best.
 * Every scheme written is first checked against the tensor of the starting scheme.
 *
 *   cc -O3 -o gf_flipgraph scripts/gf_flipgraph.c
 *   gf_flipgraph <start.txt> <target> <report> <plateau> <seed> <out_dir> [slack]
 *
 * Schemes use the text format of src/quantum_compilation/gf_tensor.py. Vectors of up to 16
 * coordinates are packed as two bit planes, low 16 bits and high 16 bits, so that addition is XOR.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXR 512
#define MAXN 16 /* bit-plane width: low MAXN bits hold the low plane, the next MAXN the high */
#define STR(x) #x
#define XSTR(x) STR(x)
typedef uint32_t vec;

static const int MUL[4][4] = {{0, 0, 0, 0}, {0, 1, 2, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}};
static int M, N, R, NS, best_r, slack = 2;
static vec S[MAXR][3], BEST[MAXR][3];
static uint8_t T0[MAXN][MAXN][MAXN];
static uint64_t rng;

static uint64_t next(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static vec mulw(vec x) { vec lo = x & ((1u << MAXN) - 1), hi = x >> MAXN; return hi | ((lo ^ hi) << MAXN); }
static vec scale(vec x, int s) { return s == 1 ? x : s == 2 ? mulw(x) : mulw(mulw(x)); }
static int coord(vec x, int k) { return ((x >> k) & 1) | (((x >> (MAXN + k)) & 1) << 1); }
static int below(int n) { return (int)(((next() >> 32) * (uint64_t)n) >> 32); } /* no division */

typedef struct { vec x[4]; } multiples; /* x, ωx, ω²x at indices 1..3 */
static multiples multiples_of(vec x) { vec w = mulw(x); return (multiples){{0, x, w, mulw(w)}}; }
static int prop_of(const multiples *m, vec y) { /* s with y == s·x, else 0 */
    for (int s = 1; s <= NS; s++) if (m->x[s] == y) return s;
    return 0;
}
static int prop(vec x, vec y) { multiples m = multiples_of(x); return prop_of(&m, y); }

static void tensor(uint8_t t[MAXN][MAXN][MAXN]) {
    memset(t, 0, sizeof(uint8_t) * MAXN * MAXN * MAXN);
    for (int r = 0; r < R; r++)
        for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) for (int k = 0; k < N; k++)
            t[i][j][k] ^= MUL[MUL[coord(S[r][0], i)][coord(S[r][1], j)]][coord(S[r][2], k)];
}

static void drop(int t, int *a, int *b) { /* remove term t, keeping indices a and b pointing right */
    R--;
    memcpy(S[t], S[R], sizeof S[t]);
    if (*a == t) *a = -1; else if (*a == R) *a = t;
    if (*b == t) *b = -1; else if (*b == R) *b = t;
}

/* Fold into *t every term sharing two of its factors. Only position `changed` of *t moved, so a term
 * can newly share two factors only if it shares that one: test it first. */
static void merge(int *t, int *other, int changed) {
    for (int k = 0; *t >= 0 && k < R; k++) {
        if (k == *t || !prop(S[*t][changed], S[k][changed])) continue;
        int s[3], shared = 0, free_pos = 2;
        for (int p = 2; p >= 0; p--) {
            s[p] = prop(S[*t][p], S[k][p]);
            if (s[p]) shared++; else free_pos = p;
        }
        if (shared < 2) continue;
        int a = (free_pos + 1) % 3, b = (free_pos + 2) % 3;
        S[*t][free_pos] ^= scale(S[k][free_pos], MUL[s[a]][s[b]]);
        drop(k, t, other);
        if (!S[*t][free_pos]) drop(*t, t, other);
        k = -1; /* *t changed: rescan */
    }
}

static int flip(void) { /* whether a flip was available */
    int i = below(R), p = below(3), cand[MAXR], lam[MAXR], nc = 0;
    multiples x = multiples_of(S[i][p]);
    for (int j = 0; j < R; j++) {
        int s = j == i ? 0 : prop_of(&x, S[j][p]);
        if (s) { cand[nc] = j; lam[nc++] = s; }
    }
    if (!nc) return 0;
    int c = below(nc), j = cand[c], q = (p + 1 + below(2)) % 3, r = 3 - p - q, mu = 1 + below(NS);
    S[i][q] ^= scale(S[j][q], MUL[mu][lam[c]]);
    S[j][r] ^= scale(S[i][r], mu);
    if (!S[i][q]) drop(i, &i, &j);
    if (j >= 0 && !S[j][r]) drop(j, &j, &i);
    merge(&i, &j, q);
    merge(&j, &i, r);
    return 1;
}

static void split(void) {
    int i = below(R), j = below(R), p = below(3);
    if (i == j || prop(S[i][p], S[j][p])) return;
    S[R][p] = S[i][p] ^ S[j][p];
    S[R][(p + 1) % 3] = S[j][(p + 1) % 3];
    S[R][(p + 2) % 3] = S[j][(p + 2) % 3];
    S[j][p] = S[i][p];
    R++;
}

static int load(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f || fscanf(f, "%d %d %d", &M, &N, &R) != 3 || N > MAXN || R > MAXR) return 0;
    char word[MAXN + 1];
    for (int r = 0; r < R; r++)
        for (int p = 0; p < 3; p++) {
            if (fscanf(f, "%" XSTR(MAXN) "s", word) != 1) return 0;
            vec x = 0;
            for (int k = 0; k < N; k++) {
                int d = word[k] - '0';
                x |= (vec)(d & 1) << k | (vec)(d >> 1) << (MAXN + k);
            }
            S[r][p] = x;
        }
    fclose(f);
    return 1;
}

static void save(const char *dir, uint64_t seed) {
    uint8_t t[MAXN][MAXN][MAXN];
    tensor(t);
    if (memcmp(t, T0, sizeof t)) { fprintf(stderr, "BUG: scheme of rank %d lost the tensor\n", R); exit(2); }
    char path[1024];
    snprintf(path, sizeof path, "%s/rank%d_seed%llu.txt", dir, R, (unsigned long long)seed);
    FILE *f = fopen(path, "w");
    fprintf(f, "%d %d %d\n", M, N, R);
    for (int r = 0; r < R; r++) {
        for (int p = 0; p < 3; p++) {
            for (int k = 0; k < N; k++) fputc('0' + coord(S[r][p], k), f);
            fputc(p < 2 ? ' ' : '\n', f);
        }
    }
    fclose(f);
}

int main(int argc, char **argv) {
    if (argc < 7 || !load(argv[1])) {
        fprintf(stderr, "usage: gf_flipgraph start target report plateau seed out_dir [slack]\n");
        return 1;
    }
    int target = atoi(argv[2]), report = atoi(argv[3]);
    long plateau = atol(argv[4]);
    uint64_t seed = strtoull(argv[5], 0, 10);
    rng = seed * 0x9E3779B97F4A7C15ULL + 1;
    NS = M == 1 ? 1 : 3;
    if (argc > 7) slack = atoi(argv[7]);
    setvbuf(stdout, 0, _IOLBF, 0);
    tensor(T0);
    best_r = R;
    memcpy(BEST, S, sizeof S);
    long since = 0, fails = 0;
    unsigned long long steps = 0;
    time_t start = time(0), last = start;
    while (1) {
        if (flip()) { since++; fails = 0; }
        else if (++fails > 4 * R) { since = plateau + 1; fails = 0; } /* no pair to flip: split now */
        steps++;
        if (R < best_r) {
            best_r = R; memcpy(BEST, S, sizeof S); since = 0;
            printf("[%lds] rank %d after %llu flips\n", (long)(time(0) - start), R, steps);
            if (R <= report) save(argv[6], seed);
            if (R <= target) return 0;
        }
        if (since > plateau) {
            since = 0;
            if (R < best_r + slack) split();
            else { R = best_r; memcpy(S, BEST, sizeof S); }
        }
        if (!(steps & 0xFFFFF) && time(0) - last >= 600) {
            last = time(0);
            printf("[%lds] alive: rank %d, best %d, %.1fM flips (%.2fM/s)\n", (long)(last - start), R,
                   best_r, steps / 1e6, steps / 1e6 / (double)(last - start));
        }
    }
}
