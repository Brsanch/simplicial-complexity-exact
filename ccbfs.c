/* ccbfs: exact contiguity-class decider for a subcomplex D of K x K.
 *
 * Input (stdin, whitespace separated):
 *   n            number of vertices of K (<= 8)
 *   nfacemask    then 2^n bytes: isface[mask] (mask of vertex set; empty=1)
 *   np           number of grid points of D (<= 42)
 *   np pairs     pr1 pr2 values of each point
 *   nf           number of facets of D
 *   nf lines:    k p_1..p_k  (point indices, local 0..np-1)
 *   limit        max states per side
 *
 * Contiguity classes of simplicial maps D->K are the connected components of the
 * graph whose edges change one vertex value x: a->b such that phi(sigma)|{b} is a
 * face for every facet sigma of D containing x (any contiguous pair refines to such
 * single-vertex steps, since every intermediate map takes values in
 * phi(sigma) u phi'(sigma)).  Two-sided BFS from pr1 and pr2: meeting => DOMAIN,
 * one side exhausted without meeting => RIGID (exact, for chains of every length),
 * limit hit => UNKNOWN.
 * Output: one line "DOMAIN d1 d2" / "RIGID side size" / "UNKNOWN s1 s2".
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef unsigned __int128 u128;
static int n, np_, nf;
static unsigned char isface[256];
static int fac[4000][8], fk[4000];
static int inc[64][1000], ninc[64];

typedef struct { u128 *keys; u128 *par; unsigned char *side; uint64_t cap, cnt; } HS;
static int want_path = 0;

static uint64_t hsh(u128 k) {
    uint64_t a = (uint64_t)k, b = (uint64_t)(k >> 64);
    uint64_t h = a * 0x9E3779B97F4A7C15ULL ^ (b + 0x632BE59BD9B4E019ULL) * 0xC2B2AE3D27D4EB4FULL;
    h ^= h >> 31; h *= 0xBF58476D1CE4E5B9ULL; h ^= h >> 29;
    return h;
}
/* returns 0 inserted, 1 present same side, 2 present other side */
static int hs_put(HS *s, u128 k, unsigned char side, u128 parent) {
    uint64_t m = s->cap - 1, i = hsh(k) & m;
    while (s->side[i]) {
        if (s->keys[i] == k) return s->side[i] == side ? 1 : 2;
        i = (i + 1) & m;
    }
    s->keys[i] = k; s->side[i] = side; s->cnt++;
    if (s->par) s->par[i] = parent;
    return 0;
}
static uint64_t hs_slot(HS *s, u128 k) {
    uint64_t m = s->cap - 1, i = hsh(k) & m;
    while (s->side[i]) { if (s->keys[i] == k) return i; i = (i + 1) & m; }
    return (uint64_t)-1;
}
static void print_state(u128 st) {
    for (int x = 0; x < np_; x++) printf("%d", (int)((st >> (3 * x)) & 7));
    printf("\n");
}
/* path: trace from k back to root of its side */
static int trace(HS *s, u128 k, u128 *buf, int max) {
    int L = 0;
    for (;;) {
        buf[L++] = k;
        uint64_t i = hs_slot(s, k);
        if (s->par[i] == k || L >= max) break;
        k = s->par[i];
    }
    return L;
}
static inline int getv(u128 st, int x) { return (int)((st >> (3 * x)) & 7); }
static inline u128 setv(u128 st, int x, int v) {
    u128 m = ((u128)7) << (3 * x);
    return (st & ~m) | (((u128)v) << (3 * x));
}

int main(void) {
    if (scanf("%d", &n) != 1) return 1;
    int nm; scanf("%d", &nm);
    for (int i = 0; i < nm; i++) { int b; scanf("%d", &b); isface[i] = (unsigned char)b; }
    scanf("%d", &np_);
    u128 s1 = 0, s2 = 0;
    for (int i = 0; i < np_; i++) { int a, b; scanf("%d %d", &a, &b); s1 = setv(s1, i, a); s2 = setv(s2, i, b); }
    scanf("%d", &nf);
    for (int f = 0; f < nf; f++) {
        scanf("%d", &fk[f]);
        for (int j = 0; j < fk[f]; j++) { scanf("%d", &fac[f][j]); int x = fac[f][j]; inc[x][ninc[x]++] = f; }
    }
    long long limit; scanf("%lld", &limit);
    if (scanf("%d", &want_path) != 1) want_path = 0;
    if (s1 == s2) { printf("DOMAIN 0 0\n"); return 0; }
    HS H; H.cap = 1; while (H.cap < (uint64_t)(2.5 * 2 * limit) + 16) H.cap <<= 1;
    H.keys = malloc(H.cap * sizeof(u128)); H.side = calloc(H.cap, 1); H.cnt = 0;
    H.par = want_path ? malloc(H.cap * sizeof(u128)) : NULL;
    if (!H.keys || !H.side) { printf("ERROR alloc\n"); return 2; }
    /* frontier queues */
    u128 *q[3]; uint64_t qh[3] = {0}, qt[3] = {0}, qcap = (uint64_t)limit + 16;
    q[1] = malloc(qcap * sizeof(u128)); q[2] = malloc(qcap * sizeof(u128));
    hs_put(&H, s1, 1, s1); q[1][qt[1]++] = s1;
    hs_put(&H, s2, 2, s2); q[2][qt[2]++] = s2;
    uint64_t cnt[3] = {0, 1, 1};
    for (;;) {
        int side;
        int e1 = qh[1] == qt[1], e2 = qh[2] == qt[2];
        if (e1) { printf("RIGID 1 %llu\n", (unsigned long long)cnt[1]); return 0; }
        if (e2) { printf("RIGID 2 %llu\n", (unsigned long long)cnt[2]); return 0; }
        side = cnt[1] <= cnt[2] ? 1 : 2;
        if (cnt[side] >= (uint64_t)limit) side = 3 - side;
        if (cnt[1] >= (uint64_t)limit && cnt[2] >= (uint64_t)limit) {
            printf("UNKNOWN %llu %llu\n", (unsigned long long)cnt[1], (unsigned long long)cnt[2]); return 0;
        }
        u128 st = q[side][qh[side]++];
        for (int x = 0; x < np_; x++) {
            int cur = getv(st, x);
            /* allowed new values: b with mask(phi(sigma)) | bit b face for all sigma ∋ x */
            int allow = (1 << n) - 1;
            for (int t = 0; t < ninc[x] && allow; t++) {
                int f = inc[x][t], msk = 0;
                for (int j = 0; j < fk[f]; j++) msk |= 1 << getv(st, fac[f][j]);
                int a2 = 0;
                for (int b = 0; b < n; b++) if ((allow >> b & 1) && isface[msk | (1 << b)]) a2 |= 1 << b;
                allow = a2;
            }
            allow &= ~(1 << cur);
            for (int b = 0; b < n; b++) if (allow >> b & 1) {
                u128 ns = setv(st, x, b);
                int r = hs_put(&H, ns, (unsigned char)side, st);
                if (r == 2) {
                    printf("DOMAIN %llu %llu\n", (unsigned long long)cnt[1], (unsigned long long)cnt[2]);
                    if (want_path) {
                        static u128 A[1 << 20], B[1 << 20];
                        int la = trace(&H, st, A, 1 << 20), lb = trace(&H, ns, B, 1 << 20);
                        /* A: st..root(side); B: ns..root(other) */
                        printf("PATH %d\n", la + lb);
                        if (side == 1) { for (int i = la - 1; i >= 0; i--) print_state(A[i]); for (int i = 0; i < lb; i++) print_state(B[i]); }
                        else { for (int i = lb - 1; i >= 0; i--) print_state(B[i]); for (int i = 0; i < la; i++) print_state(A[i]); }
                    }
                    return 0;
                }
                if (r == 0) {
                    if (qt[side] >= qcap) { printf("UNKNOWN %llu %llu\n", (unsigned long long)cnt[1], (unsigned long long)cnt[2]); return 0; }
                    q[side][qt[side]++] = ns; cnt[side]++;
                }
            }
        }
    }
}
