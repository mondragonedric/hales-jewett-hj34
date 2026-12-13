/*
 * hj34.c - Busqueda tabu ponderada de r-coloreos del simplex T_n^(3)
 *          sin "tripletas de esquina" monocromaticas.
 *
 * Un coloreo simetrico de [3]^n (depende solo del conteo de letras (a,b,c),
 * a+b+c=n) no tiene lineas combinatorias monocromaticas  <=>  ninguna tripleta
 *   { u+k*e1, u+k*e2, u+k*e3 },  1<=k<=n,  u en T_{n-k}
 * es monocromatica.  Un coloreo asi de T_n prueba HJ(3,r) >= n+1.
 *
 * Compilar:   gcc -O2 -o hj34 hj34.c
 * Ejemplos:   ./hj34 -c 3 -s 10 -t 21            (reproduce HJ(3,3)>=22)
 *             ./hj34 -c 4 -s 10 -t 60 -m 3600    (sube n con arranque en caliente)
 *             ./hj34 -c 4 -i HJ34_T50.json -t 60 -m 7200 -r 7
 * Cada n resuelto se guarda en  <prefijo>_c<r>_n<n>.txt
 *
 * Formato del archivo: filas de digitos; la fila a (a=0..n) tiene n-a+1
 * caracteres; la posicion b de la fila a es el color de (a, b, n-a-b).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 120

static int R = 4;
static unsigned long long rng_s = 88172645463325252ULL;
static inline unsigned long long rnd(void) {
    rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17; return rng_s;
}
static inline int rndint(int m) { return (int)(rnd() % (unsigned long long)m); }
static double now(void) { return (double)clock() / CLOCKS_PER_SEC; }

/* ---------- estructura para un n dado ---------- */
static int n, ncell, ntri;
static int idx[MAXN + 1][MAXN + 1];       /* (a,b) -> celda, -1 si invalida */
static int *ca, *cb;                       /* celda -> (a,b) */
static int *tri;                           /* ntri*3 celdas */
static int *adj_start, *adj_t, *adj_o1, *adj_o2;
static int *col, *w, *isbad, *badpos, *bad, nbad;
static long long *tabu;

static void build(int nn) {
    n = nn;
    int a, b;
    ncell = 0;
    for (a = 0; a <= n; a++) for (b = 0; b <= n; b++) idx[a][b] = -1;
    for (a = 0; a <= n; a++) for (b = 0; a + b <= n; b++) idx[a][b] = ncell++;
    ca = realloc(ca, ncell * sizeof(int)); cb = realloc(cb, ncell * sizeof(int));
    for (a = 0; a <= n; a++) for (b = 0; a + b <= n; b++) { ca[idx[a][b]] = a; cb[idx[a][b]] = b; }
    ntri = (n + 2) * (n + 1) * n / 6;      /* C(n+2,3) */
    tri = realloc(tri, (size_t)ntri * 3 * sizeof(int));
    int t = 0, k, x, y;
    for (k = 1; k <= n; k++)
        for (x = 0; x <= n - k; x++)
            for (y = 0; x + y <= n - k; y++) {
                /* u=(x,y,z) en T_{n-k}, z implicito */
                tri[3*t+0] = idx[x + k][y];
                tri[3*t+1] = idx[x][y + k];
                tri[3*t+2] = idx[x][y];     /* (x,y,z+k): a=x,b=y */
                t++;
            }
    if (t != ntri) { fprintf(stderr, "error interno: ntri\n"); exit(1); }
    int *deg = calloc(ncell + 1, sizeof(int));
    for (t = 0; t < ntri * 3; t++) deg[tri[t] + 1]++;
    adj_start = realloc(adj_start, (ncell + 1) * sizeof(int));
    adj_start[0] = 0;
    for (a = 0; a < ncell; a++) adj_start[a + 1] = adj_start[a] + deg[a + 1];
    adj_t = realloc(adj_t, (size_t)ntri * 3 * sizeof(int));
    adj_o1 = realloc(adj_o1, (size_t)ntri * 3 * sizeof(int));
    adj_o2 = realloc(adj_o2, (size_t)ntri * 3 * sizeof(int));
    int *fill = calloc(ncell, sizeof(int));
    for (t = 0; t < ntri; t++)
        for (a = 0; a < 3; a++) {
            int c = tri[3*t + a], p = adj_start[c] + fill[c]++;
            adj_t[p] = t; adj_o1[p] = tri[3*t + (a + 1) % 3]; adj_o2[p] = tri[3*t + (a + 2) % 3];
        }
    free(deg); free(fill);
    col = realloc(col, ncell * sizeof(int));
    w = realloc(w, ntri * sizeof(int));
    isbad = realloc(isbad, ntri * sizeof(int));
    badpos = realloc(badpos, ntri * sizeof(int));
    bad = realloc(bad, ntri * sizeof(int));
    tabu = realloc(tabu, (size_t)ncell * R * sizeof(long long));
}

static inline void bad_add(int t) { isbad[t] = 1; badpos[t] = nbad; bad[nbad++] = t; }
static inline void bad_del(int t) {
    int p = badpos[t], last = bad[--nbad];
    bad[p] = last; badpos[last] = p; isbad[t] = 0;
}
static void recompute_bad(void) {
    int t; nbad = 0;
    for (t = 0; t < ntri; t++) {
        isbad[t] = 0;
        if (col[tri[3*t]] == col[tri[3*t+1]] && col[tri[3*t]] == col[tri[3*t+2]]) bad_add(t);
    }
}
static void recolor(int x, int c1) {
    int c0 = col[x], p;
    for (p = adj_start[x]; p < adj_start[x + 1]; p++) {
        int o1 = col[adj_o1[p]], o2 = col[adj_o2[p]], t = adj_t[p];
        if (o1 != o2) continue;
        if (o1 == c0 && isbad[t]) bad_del(t);
        else if (o1 == c1 && !isbad[t]) bad_add(t);
    }
    col[x] = c1;
}

/* Busca hasta bad==0 o agotar maxsec. Devuelve 1 si encontro. */
static int search(double maxsec, int verbose) {
    int t, i;
    for (t = 0; t < ntri; t++) w[t] = 1;
    memset(tabu, 0, (size_t)ncell * R * sizeof(long long));
    recompute_bad();
    long long step = 0, last_improve = 0;
    int best_bad = nbad;
    double t0 = now(), tlast = t0;
    const long long STAG = 3000000;
    while (nbad > 0) {
        step++;
        if ((step & 4095) == 0) {
            double tt = now();
            if (tt - t0 > maxsec) return 0;
            if (verbose && tt - tlast > 15) {
                fprintf(stderr, "  n=%d  malos=%d  mejor=%d  pasos=%lld  (%.0fs)\n", n, nbad, best_bad, step, tt - t0);
                tlast = tt;
            }
        }
        if (step - last_improve > STAG) {         /* perturbacion */
            int m = 10 + ncell / 100;
            for (i = 0; i < m; i++) recolor(rndint(ncell), rndint(R));
            for (t = 0; t < ntri; t++) w[t] = 1;
            last_improve = step; best_bad = nbad;
            continue;
        }
        int tr = bad[rndint(nbad)];
        int bx = -1, bc = -1, bties = 0;
        long long bd = 1LL << 60;
        int ug[16], uloses;
        if (rndint(100) == 0) {                   /* paso aleatorio */
            bx = tri[3*tr + rndint(3)];
            do bc = rndint(R); while (bc == col[bx]);
        } else {
            int s;
            for (s = 0; s < 3; s++) {
                int x = tri[3*tr + s], c0 = col[x], c, p;
                long long g[16]; long long lose = 0;
                for (c = 0; c < R; c++) { g[c] = 0; ug[c] = 0; }
                uloses = 0;
                for (p = adj_start[x]; p < adj_start[x + 1]; p++) {
                    int o1 = col[adj_o1[p]];
                    if (o1 != col[adj_o2[p]]) continue;
                    if (o1 == c0) { lose += w[adj_t[p]]; uloses++; }
                    else { g[o1] += w[adj_t[p]]; ug[o1]++; }
                }
                for (c = 0; c < R; c++) {
                    if (c == c0) continue;
                    long long d = g[c] - lose;
                    int newbad = nbad + ug[c] - uloses;
                    if (tabu[(size_t)x * R + c] > step && newbad >= best_bad) continue;
                    if (d < bd) { bd = d; bx = x; bc = c; bties = 1; }
                    else if (d == bd && rndint(++bties) == 0) { bx = x; bc = c; }
                }
            }
            if (bx < 0) { bx = tri[3*tr + rndint(3)]; do bc = rndint(R); while (bc == col[bx]); }
            else if (bd >= 0 && rndint(4) == 0) for (i = 0; i < nbad; i++) w[bad[i]]++;
        }
        tabu[(size_t)bx * R + col[bx]] = step + 12 + rndint(29);
        recolor(bx, bc);
        if (nbad < best_bad) { best_bad = nbad; last_improve = step; }
    }
    return 1;
}

/* ---------- E/S ---------- */
static void save(const char *prefix) {
    char fn[512]; int a, b;
    snprintf(fn, sizeof fn, "%s_c%d_n%d.txt", prefix, R, n);
    FILE *f = fopen(fn, "w");
    if (!f) { perror(fn); return; }
    fprintf(f, "# HJ(3,%d) >= %d : coloreo de T_%d con %d colores (fila a, posicion b = color de (a,b,n-a-b))\n", R, n + 1, n, R);
    for (a = 0; a <= n; a++) {
        for (b = 0; a + b <= n; b++) fputc('0' + col[idx[a][b]], f);
        fputc('\n', f);
    }
    fclose(f);
    fprintf(stderr, "  guardado %s\n", fn);
}

/* Lee un archivo (texto o JSON): busca la cadena de tokens de digitos de
 * longitudes L, L-1, ..., 1 mas larga. Devuelve n=L-1 y llena pc[a][b]. */
static int prev_col[MAXN + 1][MAXN + 1];
static int load(const char *fn) {
    FILE *f = fopen(fn, "rb");
    if (!f) { perror(fn); exit(1); }
    fseek(f, 0, SEEK_END); long sz = ftell(f); fseek(f, 0, SEEK_SET);
    char *buf = malloc(sz + 1); if (fread(buf, 1, sz, f) != (size_t)sz) { fprintf(stderr, "lectura\n"); exit(1); }
    buf[sz] = 0; fclose(f);
    int cap = 1 << 16, nt = 0; int *ts = malloc(cap * sizeof(int)), *tl = malloc(cap * sizeof(int));
    long i = 0;
    while (i < sz) {
        if (buf[i] >= '0' && buf[i] <= '9') {
            long j = i; while (j < sz && buf[j] >= '0' && buf[j] <= '9') j++;
            if (nt == cap) { cap *= 2; ts = realloc(ts, cap * sizeof(int)); tl = realloc(tl, cap * sizeof(int)); }
            ts[nt] = (int)i; tl[nt] = (int)(j - i); nt++; i = j;
        } else i++;
    }
    int bestL = 0, besti = -1, s;
    for (s = 0; s < nt; s++) {
        int L = tl[s], j = 0;
        if (L < 2 || L > MAXN + 1 || s + L > nt) continue;
        while (j < L && tl[s + j] == L - j) j++;
        if (j == L && L > bestL) { bestL = L; besti = s; }
    }
    if (besti < 0) { fprintf(stderr, "no encontre filas de digitos en %s\n", fn); exit(1); }
    int nn = bestL - 1, a, b;
    for (a = 0; a <= nn; a++)
        for (b = 0; a + b <= nn; b++) {
            int d = buf[ts[besti + a] + b] - '0';
            if (d >= R) { fprintf(stderr, "color %d >= -c %d en el archivo; usa -c mayor\n", d, R); exit(1); }
            prev_col[a][b] = d;
        }
    free(buf); free(ts); free(tl);
    return nn;
}

int main(int argc, char **argv) {
    int start = 10, target = 60, have_init = 0, i;
    double maxsec = 1800;
    const char *initf = NULL, *prefix = "hj";
    unsigned long long seed = (unsigned long long)time(NULL);
    for (i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-c") && i + 1 < argc) R = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-s") && i + 1 < argc) start = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-t") && i + 1 < argc) target = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-m") && i + 1 < argc) maxsec = atof(argv[++i]);
        else if (!strcmp(argv[i], "-r") && i + 1 < argc) seed = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "-i") && i + 1 < argc) { initf = argv[++i]; have_init = 1; }
        else if (!strcmp(argv[i], "-o") && i + 1 < argc) prefix = argv[++i];
        else { fprintf(stderr, "uso: %s [-c colores] [-s n_inicial] [-t n_objetivo] [-m seg_por_n] [-r semilla] [-i archivo_inicial] [-o prefijo]\n", argv[0]); return 1; }
    }
    if (R < 2 || R > 15) { fprintf(stderr, "-c debe estar entre 2 y 15\n"); return 1; }
    rng_s ^= seed * 0x9E3779B97F4A7C15ULL; for (i = 0; i < 20; i++) rnd();
    int n0 = -1, a, b, dir = 0;
    if (have_init) { n0 = load(initf); fprintf(stderr, "cargado coloreo de T_%d desde %s\n", n0, initf); start = n0 + 1; }
    /* sol[a][b] = ultimo coloreo valido (de T_{n0}) */
    static int sol[MAXN + 1][MAXN + 1];
    if (have_init) memcpy(sol, prev_col, sizeof sol);
    int nn;
    for (nn = start; nn <= target; nn++) {
        double t0 = now(); int attempts = 0, ok = 0;
        build(nn);
        while (!ok && now() - t0 < maxsec) {
            /* arranque: en caliente desde sol (T_{nn-1}) corriendo en direccion dir, o aleatorio */
            for (a = 0; a <= nn; a++) for (b = 0; a + b <= nn; b++) col[idx[a][b]] = rndint(R);
            if (n0 == nn - 1) {
                int d = dir % 3;
                for (a = 0; a <= nn - 1; a++) for (b = 0; a + b <= nn - 1; b++) {
                    int na = a + (d == 0), nb = b + (d == 1);
                    col[idx[na][nb]] = sol[a][b];
                }
            }
            dir++; attempts++;
            double left = maxsec - (now() - t0);
            double chunk = left < 600 ? left : 600;   /* reinicia cada 10 min con otra direccion */
            ok = search(chunk, 1);
        }
        if (!ok) { fprintf(stderr, "n=%d: sin solucion en %.0fs (%d intentos). Ultimo exito: n=%d\n", nn, now() - t0, attempts, n0); return 2; }
        for (a = 0; a <= nn; a++) for (b = 0; a + b <= nn; b++) sol[a][b] = col[idx[a][b]];
        n0 = nn;
        fprintf(stderr, "n=%d RESUELTO en %.1fs  =>  HJ(3,%d) >= %d\n", nn, now() - t0, R, nn + 1);
        save(prefix);
    }
    return 0;
}
