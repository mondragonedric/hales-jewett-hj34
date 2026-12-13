/*
 * hj35.c - version mejorada de hj34.c
 *   1) Tablas de ganancia incrementales (cada paso cuesta O(R) en evaluar, no O(grado)).
 *   2) Prueba EXACTA de extension: al pasar de T_{n-1} a T_n copiando el coloreo,
 *      solo quedan libres las celdas de una cara; se resuelve exacto (backtracking).
 *   3) Modo pool (-p K): genera K soluciones distintas del penultimo nivel y
 *      prueba extenderlas todas al nivel objetivo (prueba exacta + busqueda por turnos).
 *
 * Compilar:  gcc -O3 -march=native -o hj35 hj35.c
 * Ejemplo:   ./hj35 -c 4 -i semilla_c4_n48.txt -t 51 -m 7200 -r 1 -o A
 *            ./hj35 -c 4 -i semilla_c4_n48.txt -t 51 -p 8 -m 20000 -r 1 -o P
 * Opciones:  -c colores  -s n_inicial  -t n_objetivo  -m seg_por_nivel  -r semilla
 *            -i archivo_inicial  -o prefijo  -p tamano_pool  -w seg_por_turno(def 240)
 * Formato de archivo igual que hj34 (compatible con verify.py).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXN 120
#define MAXR 16

static int R = 4;
static unsigned long long rng_s = 88172645463325252ULL;
static inline unsigned long long rnd(void) {
    rng_s ^= rng_s << 13; rng_s ^= rng_s >> 7; rng_s ^= rng_s << 17; return rng_s;
}
static inline int rndint(int m) { return (int)(rnd() % (unsigned long long)m); }
static double now(void) { return (double)clock() / CLOCKS_PER_SEC; }

static int n, ncell, ntri;
static int idx[MAXN + 1][MAXN + 1];
static int *ca, *cb, *tri;
static int *adj_start, *adj_t, *adj_o1, *adj_o2;
static int *col, *w, *isbad, *badpos, *bad, nbad;
static int *gw, *gu;                 /* gw[x*R+c]: peso de tripletas con x donde las otras 2 celdas son c */
static long long *tabu;

typedef int Sol[MAXN + 1][MAXN + 1];

static void build(int nn) {
    n = nn;
    int a, b, t, k, x, y;
    ncell = 0;
    for (a = 0; a <= n; a++) for (b = 0; b <= n; b++) idx[a][b] = -1;
    for (a = 0; a <= n; a++) for (b = 0; a + b <= n; b++) idx[a][b] = ncell++;
    ca = realloc(ca, ncell * sizeof(int)); cb = realloc(cb, ncell * sizeof(int));
    for (a = 0; a <= n; a++) for (b = 0; a + b <= n; b++) { ca[idx[a][b]] = a; cb[idx[a][b]] = b; }
    ntri = (n + 2) * (n + 1) * n / 6;
    tri = realloc(tri, (size_t)ntri * 3 * sizeof(int));
    t = 0;
    for (k = 1; k <= n; k++)
        for (x = 0; x <= n - k; x++)
            for (y = 0; x + y <= n - k; y++) {
                tri[3*t+0] = idx[x + k][y];
                tri[3*t+1] = idx[x][y + k];
                tri[3*t+2] = idx[x][y];
                t++;
            }
    if (t != ntri) { fprintf(stderr, "error interno\n"); exit(1); }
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
    gw = realloc(gw, (size_t)ncell * R * sizeof(int));
    gu = realloc(gu, (size_t)ncell * R * sizeof(int));
    tabu = realloc(tabu, (size_t)ncell * R * sizeof(long long));
}

static inline void bad_add(int t) { isbad[t] = 1; badpos[t] = nbad; bad[nbad++] = t; }
static inline void bad_del(int t) {
    int p = badpos[t], last = bad[--nbad];
    bad[p] = last; badpos[last] = p; isbad[t] = 0;
}
/* recalcula lista de malos y tablas de ganancia desde col[] y w[] */
static void init_state(void) {
    int t, s;
    nbad = 0;
    memset(gw, 0, (size_t)ncell * R * sizeof(int));
    memset(gu, 0, (size_t)ncell * R * sizeof(int));
    for (t = 0; t < ntri; t++) {
        int c0 = col[tri[3*t]], c1 = col[tri[3*t+1]], c2 = col[tri[3*t+2]];
        isbad[t] = 0;
        if (c0 == c1 && c0 == c2) bad_add(t);
        for (s = 0; s < 3; s++) {
            int o1 = col[tri[3*t + (s + 1) % 3]], o2 = col[tri[3*t + (s + 2) % 3]];
            if (o1 == o2) { gw[(size_t)tri[3*t + s] * R + o1] += w[t]; gu[(size_t)tri[3*t + s] * R + o1]++; }
        }
    }
}
static inline void recolor(int x, int c1) {
    int c0 = col[x], p;
    for (p = adj_start[x]; p < adj_start[x + 1]; p++) {
        int t = adj_t[p], o1 = adj_o1[p], o2 = adj_o2[p];
        int k1 = col[o1], k2 = col[o2], wt = w[t];
        if (k2 == c0) { gw[(size_t)o1 * R + c0] -= wt; gu[(size_t)o1 * R + c0]--; }
        if (k2 == c1) { gw[(size_t)o1 * R + c1] += wt; gu[(size_t)o1 * R + c1]++; }
        if (k1 == c0) { gw[(size_t)o2 * R + c0] -= wt; gu[(size_t)o2 * R + c0]--; }
        if (k1 == c1) { gw[(size_t)o2 * R + c1] += wt; gu[(size_t)o2 * R + c1]++; }
        if (k1 == k2) {
            if (k1 == c0 && isbad[t]) bad_del(t);
            else if (k1 == c1 && !isbad[t]) bad_add(t);
        }
    }
    col[x] = c1;
}

static int search(double maxsec, int verbose) {
    int t, i;
    for (t = 0; t < ntri; t++) w[t] = 1;
    memset(tabu, 0, (size_t)ncell * R * sizeof(long long));
    init_state();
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
        if (step - last_improve > STAG) {
            int m = 10 + ncell / 100;
            for (i = 0; i < m; i++) recolor(rndint(ncell), rndint(R));
            for (t = 0; t < ntri; t++) w[t] = 1;
            init_state();
            last_improve = step; best_bad = nbad;
            continue;
        }
        int tr = bad[rndint(nbad)];
        int bx = -1, bc = -1, bties = 0;
        long long bd = 1LL << 60;
        if (rndint(100) == 0) {
            bx = tri[3*tr + rndint(3)];
            do bc = rndint(R); while (bc == col[bx]);
        } else {
            int s;
            for (s = 0; s < 3; s++) {
                int x = tri[3*tr + s], c0 = col[x], c;
                int lose = gw[(size_t)x * R + c0], ulose = gu[(size_t)x * R + c0];
                for (c = 0; c < R; c++) {
                    if (c == c0) continue;
                    long long d = (long long)gw[(size_t)x * R + c] - lose;
                    int newbad = nbad + gu[(size_t)x * R + c] - ulose;
                    if (tabu[(size_t)x * R + c] > step && newbad >= best_bad) continue;
                    if (d < bd) { bd = d; bx = x; bc = c; bties = 1; }
                    else if (d == bd && rndint(++bties) == 0) { bx = x; bc = c; }
                }
            }
            if (bx < 0) { bx = tri[3*tr + rndint(3)]; do bc = rndint(R); while (bc == col[bx]); }
            else if (bd >= 0 && rndint(4) == 0) {
                for (i = 0; i < nbad; i++) {
                    int tb = bad[i], cc = col[tri[3*tb]];
                    w[tb]++;
                    gw[(size_t)tri[3*tb] * R + cc]++; gw[(size_t)tri[3*tb+1] * R + cc]++; gw[(size_t)tri[3*tb+2] * R + cc]++;
                }
            }
        }
        tabu[(size_t)bx * R + col[bx]] = step + 12 + rndint(29);
        recolor(bx, bc);
        if (nbad < best_bad) { best_bad = nbad; last_improve = step; }
    }
    return 1;
}

/* ---------- prueba exacta de extension por una cara ---------- */
static int fv, fcell[MAXN + 2], fid[1 << 14];
static int ne, *ep, *eq, *ec;
static int fdom[MAXN + 2];
static long long fnodes;
static int fassign[MAXN + 2];

static int dfs(int *dom, int nassigned) {
    if (++fnodes > 20000000LL) return -1;
    if (nassigned == fv) return 1;
    int v = -1, bestc = 99, i, c;
    for (i = 0; i < fv; i++) if (fassign[i] < 0) {
        int cnt = __builtin_popcount(dom[i]);
        if (cnt < bestc) { bestc = cnt; v = i; if (cnt <= 1) break; }
    }
    if (bestc == 0) return 0;
    for (c = 0; c < R; c++) {
        if (!(dom[v] >> c & 1)) continue;
        int nd[MAXN + 2], e, ok = 1;
        memcpy(nd, dom, fv * sizeof(int));
        nd[v] = 1 << c;
        fassign[v] = c;
        for (e = 0; e < ne && ok; e++) {
            if (ec[e] != c) continue;
            int o = -1;
            if (ep[e] == v) o = eq[e]; else if (eq[e] == v) o = ep[e];
            if (o < 0) continue;
            if (fassign[o] == c) { ok = 0; break; }
            nd[o] &= ~(1 << c);
            if (nd[o] == 0) ok = 0;
        }
        if (ok) {
            int r = dfs(nd, nassigned + 1);
            if (r != 0) { if (r == 1) return 1; fassign[v] = -1; return r; }
        }
        fassign[v] = -1;
    }
    return 0;
}

/* src: coloreo valido de T_{n-1}; d: direccion de la copia. Requiere build(n). Devuelve 1 y deja col[] completo si extiende. */
static int face_extend(Sol src, int d) {
    int a, b, t, s, i;
    int n0 = n - 1;
    for (a = 0; a < ncell; a++) col[a] = -1;
    for (a = 0; a <= n0; a++) for (b = 0; a + b <= n0; b++)
        col[idx[a + (d == 0)][b + (d == 1)]] = src[a][b];
    fv = 0;
    for (i = 0; i < ncell; i++) { fid[i] = -1; }
    for (i = 0; i < ncell; i++) if (col[i] < 0) { fid[i] = fv; fcell[fv++] = i; }
    ne = 0;
    ep = realloc(ep, (size_t)ntri * sizeof(int)); eq = realloc(eq, (size_t)ntri * sizeof(int)); ec = realloc(ec, (size_t)ntri * sizeof(int));
    for (t = 0; t < ntri; t++) {
        int nf = 0, fc[3], ic = -1;
        for (s = 0; s < 3; s++) { int c = tri[3*t + s]; if (col[c] < 0) fc[nf++] = c; else ic = col[c]; }
        if (nf == 2) { ep[ne] = fid[fc[0]]; eq[ne] = fid[fc[1]]; ec[ne] = ic; ne++; }
        else if (nf != 0) { fprintf(stderr, "estructura inesperada de cara (%d)\n", nf); exit(1); }
    }
    int dom[MAXN + 2];
    for (i = 0; i < fv; i++) { dom[i] = (1 << R) - 1; fassign[i] = -1; }
    fnodes = 0;
    int r = dfs(dom, 0);
    if (r == 1) {
        for (i = 0; i < fv; i++) col[fcell[i]] = fassign[i];
        return 1;
    }
    return 0;
}

/* ---------- E/S ---------- */
static void save_named(const char *fn) {
    int a, b;
    FILE *f = fopen(fn, "w");
    if (!f) { perror(fn); return; }
    fprintf(f, "# HJ(3,%d) >= %d : coloreo de T_%d con %d colores\n", R, n + 1, n, R);
    for (a = 0; a <= n; a++) {
        for (b = 0; a + b <= n; b++) fputc('0' + col[idx[a][b]], f);
        fputc('\n', f);
    }
    fclose(f);
    fprintf(stderr, "  guardado %s\n", fn);
}
static void save(const char *prefix) {
    char fn[512]; snprintf(fn, sizeof fn, "%s_c%d_n%d.txt", prefix, R, n); save_named(fn);
}
static void grab(Sol dst) {
    int a, b;
    memset(dst, 0, sizeof(Sol));
    for (a = 0; a <= n; a++) for (b = 0; a + b <= n; b++) dst[a][b] = col[idx[a][b]];
}
static int load(const char *fn, Sol out) {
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
    memset(out, 0, sizeof(Sol));
    for (a = 0; a <= nn; a++)
        for (b = 0; a + b <= nn; b++) {
            int dgt = buf[ts[besti + a] + b] - '0';
            if (dgt >= R) { fprintf(stderr, "color %d >= -c %d; usa -c mayor\n", dgt, R); exit(1); }
            out[a][b] = dgt;
        }
    free(buf); free(ts); free(tl);
    return nn;
}

/* arranque en caliente desde src (nivel n-1) en direccion d y busqueda */
static void warm(Sol src, int d) {
    int a, b;
    for (a = 0; a <= n; a++) for (b = 0; a + b <= n; b++) col[idx[a][b]] = rndint(R);
    for (a = 0; a <= n - 1; a++) for (b = 0; a + b <= n - 1; b++)
        col[idx[a + (d == 0)][b + (d == 1)]] = src[a][b];
}
static int try_level(Sol src, double maxsec, int *dirctr, int verbose) {
    double t0 = now(); int d;
    for (d = 0; d < 3; d++) if (face_extend(src, d)) {
        for (int t = 0; t < ntri; t++) w[t] = 1;
        init_state();
        if (nbad == 0) { fprintf(stderr, "  extension EXACTA por cara (dir %d)\n", d); return 1; }
    }
    while (now() - t0 < maxsec) {
        warm(src, (*dirctr)++ % 3);
        double left = maxsec - (now() - t0);
        if (search(left < 600 ? left : 600, verbose)) return 1;
    }
    return 0;
}

int main(int argc, char **argv) {
    int start = 10, target = 60, have_init = 0, pool = 0, i;
    double maxsec = 1800, slice = 240;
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
        else if (!strcmp(argv[i], "-p") && i + 1 < argc) pool = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-w") && i + 1 < argc) slice = atof(argv[++i]);
        else { fprintf(stderr, "uso: %s [-c colores] [-s n_ini] [-t n_obj] [-m seg_por_nivel] [-r semilla] [-i archivo] [-o prefijo] [-p pool] [-w seg_turno]\n", argv[0]); return 1; }
    }
    if (R < 2 || R > MAXR - 1) { fprintf(stderr, "-c entre 2 y 15\n"); return 1; }
    rng_s ^= seed * 0x9E3779B97F4A7C15ULL; for (i = 0; i < 20; i++) rnd();
    static Sol prev, sol;
    int n0 = -1, nn, a, b, dir = 0, have_prev = 0;
    if (have_init) { n0 = load(initf, sol); fprintf(stderr, "cargado coloreo de T_%d desde %s\n", n0, initf); start = n0 + 1; }
    int poolsz = (pool > 1 && target - 1 >= start) ? pool : 0;
    static Sol *P = NULL; int pn = 0;
    if (poolsz) P = malloc((size_t)poolsz * sizeof(Sol));
    for (nn = start; nn <= target; nn++) {
        double t0 = now(); int ok = 0;
        build(nn);
        if (poolsz && nn == target && pn > 0) {
            /* nivel objetivo con pool: turnos entre miembros */
            int m, turn = 0;
            fprintf(stderr, "nivel objetivo n=%d con pool de %d soluciones de n=%d\n", nn, pn, nn - 1);
            for (m = 0; m < pn && !ok; m++) {
                int d;
                for (d = 0; d < 3 && !ok; d++) if (face_extend(P[m], d)) {
                    for (int t = 0; t < ntri; t++) w[t] = 1;
                    init_state();
                    if (nbad == 0) { ok = 1; fprintf(stderr, "  extension EXACTA por cara: miembro %d dir %d\n", m, d); }
                }
            }
            if (!ok) fprintf(stderr, "  ninguna extension exacta directa; busqueda por turnos de %.0fs\n", slice);
            while (!ok && now() - t0 < maxsec) {
                for (m = 0; m < pn && !ok && now() - t0 < maxsec; m++) {
                    warm(P[m], dir++ % 3);
                    fprintf(stderr, "  turno %d: miembro %d\n", turn++, m);
                    if (search(slice, 1)) ok = 1;
                }
            }
        } else {
            if (n0 == nn - 1) {
                memcpy(prev, sol, sizeof(Sol)); have_prev = 1;
                ok = try_level(prev, maxsec, &dir, 1);
            } else {
                while (!ok && now() - t0 < maxsec) {
                    for (a = 0; a <= nn; a++) for (b = 0; a + b <= nn; b++) col[idx[a][b]] = rndint(R);
                    double left = maxsec - (now() - t0);
                    ok = search(left < 600 ? left : 600, 1);
                }
            }
        }
        if (!ok) { fprintf(stderr, "n=%d: sin solucion en %.0fs. Ultimo exito: n=%d\n", nn, now() - t0, n0); return 2; }
        grab(sol);
        n0 = nn;
        fprintf(stderr, "n=%d RESUELTO en %.1fs  =>  HJ(3,%d) >= %d\n", nn, now() - t0, R, nn + 1);
        save(prefix);
        /* pool: al resolver el nivel target-1, generar pool-1 soluciones mas del mismo nivel */
        if (poolsz && nn == target - 1) {
            memcpy(P[0], sol, sizeof(Sol)); pn = 1;
            int tries = 0;
            while (pn < poolsz && tries < poolsz * 6) {
                tries++;
                /* distintas a partir del nivel nn-1 (prev) con otras semillas/direcciones */
                for (a = 0; a <= nn; a++) for (b = 0; a + b <= nn; b++) col[idx[a][b]] = rndint(R);
                if (have_prev) warm(prev, dir++ % 3);
                double t1 = now();
                if (search(maxsec, 1)) {
                    grab(P[pn]);
                    char fn[512]; snprintf(fn, sizeof fn, "%s_c%d_n%d_v%d.txt", prefix, R, nn, pn);
                    save_named(fn);
                    fprintf(stderr, "  pool %d/%d (%.0fs)\n", pn + 1, poolsz, now() - t1);
                    pn++;
                }
            }
            memcpy(sol, P[0], sizeof(Sol));
        }
    }
    return 0;
}
