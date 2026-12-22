/* mna.c - moteur MNA en float 32 bits
 *
 * Choix pour l'eZ80 (pas d'unité flottante, 48 MHz) :
 *  - matrices denses statiques : à 28 inconnues, une matrice réelle fait 3 Ko ;
 *  - en transitoire le circuit est linéaire et le pas fixe : la matrice est
 *    factorisée une seule fois, chaque pas ne coûte qu'une descente/remontée ;
 *  - pivot partiel systématique : indispensable en float 32 bits quand un AOP
 *    (gain 1e5) côtoie des résistances de 1 ohm et de 1 Mohm.
 */
#include <string.h>
#include <math.h>
#include "mna.h"

#define GMIN    1e-12f   /* conductance de fuite vers la masse (nœuds flottants) */
#define AOP_GAIN 1e5f
#define PI_F    3.14159265f

static real    A[MNA_MAXN][MNA_MAXN];
static real    Ai[MNA_MAXN][MNA_MAXN];   /* partie imaginaire (AC)      */
static real    B[MNA_MAXN], Bi[MNA_MAXN];
static uint8_t piv[MNA_MAXN];

/* ------------------------------------------------------------------ */
/* Algèbre linéaire                                                    */
/* ------------------------------------------------------------------ */

static int lu_factor(uint8_t n)
{
    uint8_t i, j, k, p;
    for (k = 0; k < n; k++) {
        real best = fabsf(A[k][k]);
        p = k;
        for (i = k + 1; i < n; i++) {
            real a = fabsf(A[i][k]);
            if (a > best) { best = a; p = i; }
        }
        piv[k] = p;
        if (best == 0.0f) return MNA_ERR_SINGULAR;
        if (p != k) {
            for (j = 0; j < n; j++) { real t = A[k][j]; A[k][j] = A[p][j]; A[p][j] = t; }
        }
        {
            real inv = 1.0f / A[k][k];
            for (i = k + 1; i < n; i++) {
                real f = A[i][k];
                if (f == 0.0f) continue;          /* matrices MNA très creuses */
                f *= inv;
                A[i][k] = f;
                for (j = k + 1; j < n; j++) A[i][j] -= f * A[k][j];
            }
        }
    }
    return MNA_OK;
}

/* Résout A x = b avec la factorisation courante ; b est modifié. */
static void lu_solve(uint8_t n, real *b, real *x)
{
    int i, j;
    for (i = 0; i < n; i++) {
        uint8_t p = piv[i];
        if (p != i) { real t = b[i]; b[i] = b[p]; b[p] = t; }
        for (j = 0; j < i; j++) b[i] -= A[i][j] * b[j];
    }
    for (i = n - 1; i >= 0; i--) {
        real s = b[i];
        for (j = i + 1; j < n; j++) s -= A[i][j] * x[j];
        x[i] = s / A[i][i];
    }
}

/* Élimination de Gauss complexe avec pivot partiel (une seule résolution). */
static int csolve(uint8_t n, real *xr, real *xi)
{
    uint8_t i, j, k, p;
    for (k = 0; k < n; k++) {
        real best = A[k][k] * A[k][k] + Ai[k][k] * Ai[k][k];
        p = k;
        for (i = k + 1; i < n; i++) {
            real a = A[i][k] * A[i][k] + Ai[i][k] * Ai[i][k];
            if (a > best) { best = a; p = i; }
        }
        if (best == 0.0f) return MNA_ERR_SINGULAR;
        if (p != k) {
            for (j = 0; j < n; j++) {
                real t = A[k][j]; A[k][j] = A[p][j]; A[p][j] = t;
                t = Ai[k][j]; Ai[k][j] = Ai[p][j]; Ai[p][j] = t;
            }
            { real t = B[k]; B[k] = B[p]; B[p] = t; t = Bi[k]; Bi[k] = Bi[p]; Bi[p] = t; }
        }
        {
            /* inv = 1 / pivot */
            real pr = A[k][k], pi = Ai[k][k];
            real ir = pr / best, ii = -pi / best;
            for (i = k + 1; i < n; i++) {
                real ar = A[i][k], ai = Ai[i][k], fr, fi;
                if (ar == 0.0f && ai == 0.0f) continue;
                fr = ar * ir - ai * ii;
                fi = ar * ii + ai * ir;
                for (j = k + 1; j < n; j++) {
                    real br = A[k][j], bi = Ai[k][j];
                    A[i][j]  -= fr * br - fi * bi;
                    Ai[i][j] -= fr * bi + fi * br;
                }
                B[i]  -= fr * B[k] - fi * Bi[k];
                Bi[i] -= fr * Bi[k] + fi * B[k];
            }
        }
    }
    for (i = n; i-- > 0;) {
        real sr = B[i], si = Bi[i], pr, pi, d;
        for (j = i + 1; j < n; j++) {
            sr -= A[i][j] * xr[j] - Ai[i][j] * xi[j];
            si -= A[i][j] * xi[j] + Ai[i][j] * xr[j];
        }
        pr = A[i][i]; pi = Ai[i][i];
        d = pr * pr + pi * pi;
        xr[i] = (sr * pr + si * pi) / d;
        xi[i] = (si * pr - sr * pi) / d;
    }
    return MNA_OK;
}

/* ------------------------------------------------------------------ */
/* Tampons ("stamps")                                                  */
/* ------------------------------------------------------------------ */

/* Les nœuds sont numérotés 1..nn, la masse vaut 0 et n'a pas de ligne. */
#define ROW(nd) ((nd) - 1)

static void stamp_g(uint8_t a, uint8_t b, real g)
{
    if (a) A[ROW(a)][ROW(a)] += g;
    if (b) A[ROW(b)][ROW(b)] += g;
    if (a && b) { A[ROW(a)][ROW(b)] -= g; A[ROW(b)][ROW(a)] -= g; }
}

static void stamp_gi(uint8_t a, uint8_t b, real g)   /* partie imaginaire */
{
    if (a) Ai[ROW(a)][ROW(a)] += g;
    if (b) Ai[ROW(b)][ROW(b)] += g;
    if (a && b) { Ai[ROW(a)][ROW(b)] -= g; Ai[ROW(b)][ROW(a)] -= g; }
}

/* Branche à courant inconnu x entre a (+) et b (-) : x entre par a */
static void stamp_branch(uint8_t a, uint8_t b, uint8_t x)
{
    if (a) { A[ROW(a)][x] += 1.0f; A[x][ROW(a)] += 1.0f; }
    if (b) { A[ROW(b)][x] -= 1.0f; A[x][ROW(b)] -= 1.0f; }
}

static void rhs_current(uint8_t a, uint8_t b, real i)   /* i injecté dans b, extrait de a */
{
    if (a) B[ROW(a)] -= i;
    if (b) B[ROW(b)] += i;
}

static void stamp_aop(const elem_t *e, uint8_t x)
{
    /* Vs - G (V+ - V-) = 0 ; le courant x sort de l'AOP vers le nœud de sortie */
    if (e->c) { A[ROW(e->c)][x] += 1.0f; A[x][ROW(e->c)] += 1.0f; }
    if (e->a) A[x][ROW(e->a)] -= AOP_GAIN;
    if (e->b) A[x][ROW(e->b)] += AOP_GAIN;
}

static void clear_system(uint8_t n)
{
    memset(A, 0, sizeof A);
    memset(B, 0, sizeof B);
    (void)n;
}

static void stamp_gmin(const net_t *net)
{
    uint8_t i;
    for (i = 0; i < net->nn; i++) A[i][i] += GMIN;
}

/* ------------------------------------------------------------------ */

int mna_prepare(net_t *net)
{
    uint8_t k, nx = 0;
    for (k = 0; k < net->ne; k++) {
        uint8_t t = net->e[k].type;
        if (t == EL_L || t == EL_V || t == EL_GBF || t == EL_AOP)
            net->x[k] = net->nn + nx++;
        else
            net->x[k] = 0xFF;
    }
    if ((unsigned)net->nn + nx > MNA_MAXN || net->nn + nx == 0) return MNA_ERR_SIZE;
    net->n = net->nn + nx;
    return MNA_OK;
}

real mna_v(const real *x, uint8_t node)
{
    return node ? x[node - 1] : 0.0f;
}

real mna_source(const elem_t *e, real t)
{
    real ph, amp, s;
    if (e->type == EL_V || e->type == EL_I) return e->v[0];
    if (e->type != EL_GBF) return 0.0f;
    amp = e->v[0];
    ph = e->v[1] * t;                 /* nombre de périodes */
    ph -= floorf(ph);                 /* phase dans [0, 1[ */
    switch ((uint8_t)e->v[3]) {
    case WAVE_SQR: s = ph < 0.5f ? 1.0f : -1.0f; break;
    case WAVE_TRI: s = ph < 0.25f ? 4.0f * ph : (ph < 0.75f ? 2.0f - 4.0f * ph : 4.0f * ph - 4.0f); break;
    default:       s = sinf(2.0f * PI_F * ph); break;
    }
    return e->v[2] + amp * s;
}

/* Système continu à l'instant t (C ouverts, L courts-circuits) */
static void build_dc(const net_t *net, real t)
{
    uint8_t k;
    clear_system(net->n);
    stamp_gmin(net);
    for (k = 0; k < net->ne; k++) {
        const elem_t *e = &net->e[k];
        uint8_t x = net->x[k];
        switch (e->type) {
        case EL_R:   stamp_g(e->a, e->b, 1.0f / e->v[0]); break;
        case EL_C:   break;
        case EL_L:   stamp_branch(e->a, e->b, x); break;              /* V = 0 */
        case EL_V:
        case EL_GBF: stamp_branch(e->a, e->b, x); B[x] = mna_source(e, t); break;
        case EL_I:   rhs_current(e->a, e->b, e->v[0]); break;
        case EL_AOP: stamp_aop(e, x); break;
        }
    }
}

int mna_dc(const net_t *net, real *x)
{
    int err;
    build_dc(net, 0.0f);
    if ((err = lu_factor(net->n)) != MNA_OK) return err;
    lu_solve(net->n, B, x);
    return MNA_OK;
}

void mna_elem_vi_dc(const net_t *net, const real *x, uint8_t k, real *v, real *i)
{
    const elem_t *e = &net->e[k];
    real va = mna_v(x, e->a), vb = mna_v(x, e->b);
    *v = va - vb;
    switch (e->type) {
    case EL_R:   *i = *v / e->v[0]; break;
    case EL_C:   *i = 0.0f; break;
    case EL_I:   *i = -e->v[0]; break;   /* convention récepteur : de a vers b dans l'élément */
    case EL_AOP: *v = mna_v(x, e->c); *i = -x[net->x[k]]; break; /* tension et courant de sortie */
    default:     *i = x[net->x[k]]; break;
    }
}

/* ------------------------------------------------------------------ */
/* Transitoire : méthode des trapèzes, pas fixe, une factorisation      */
/* ------------------------------------------------------------------ */

/* Historique par élément : tension et courant au pas précédent */
static real hv[MNA_MAXE], hi[MNA_MAXE];

int mna_tran(const net_t *net, tran_t *tr)
{
    static real x[MNA_MAXN];
    uint8_t n = net->n, k, p;
    uint16_t s, total = tr->npts;
    real h = tr->tstop / ((real)(tr->npts - 1) * tr->sub);
    real t = 0.0f;
    int err;

    /* 1. Conditions initiales */
    if (tr->zero_ic) {
        memset(x, 0, sizeof x);
        memset(hv, 0, sizeof hv);
        memset(hi, 0, sizeof hi);
        /* Les sources sont actives dès t = 0 : on résout le pas t = 0 avec
         * C au potentiel nul (court-circuit) et L à courant nul (ouvert). */
        build_dc(net, 0.0f);
        for (k = 0; k < net->ne; k++) {
            const elem_t *e = &net->e[k];
            if (e->type == EL_C) {
                /* C déchargé = source de tension nulle : conductance énorme */
                stamp_g(e->a, e->b, 1e6f);
            } else if (e->type == EL_L) {
                /* remplace "V = 0" par "i = 0" */
                uint8_t xi = net->x[k];
                memset(A[xi], 0, sizeof A[xi]);
                A[xi][xi] = 1.0f;
            }
        }
        if ((err = lu_factor(n)) != MNA_OK) return err;
        lu_solve(n, B, x);
    } else {
        if ((err = mna_dc(net, x)) != MNA_OK) return err;
    }
    for (k = 0; k < net->ne; k++) {
        const elem_t *e = &net->e[k];
        real v = mna_v(x, e->a) - mna_v(x, e->b);
        hv[k] = v;
        if (e->type == EL_C) {
            if (tr->zero_ic) { hi[k] = v * 1e6f; hv[k] = 0.0f; } /* courant dans le court-circuit */
            else hi[k] = 0.0f;
        } else if (e->type == EL_L) hi[k] = x[net->x[k]];
    }
    for (p = 0; p < tr->nprobe; p++) tr->out[p] = mna_v(x, tr->probe[p]);

    /* 2. Matrice du schéma des trapèzes (constante) */
    clear_system(n);
    stamp_gmin(net);
    for (k = 0; k < net->ne; k++) {
        const elem_t *e = &net->e[k];
        uint8_t xi = net->x[k];
        switch (e->type) {
        case EL_R:   stamp_g(e->a, e->b, 1.0f / e->v[0]); break;
        case EL_C:   stamp_g(e->a, e->b, 2.0f * e->v[0] / h); break;
        case EL_L:   stamp_branch(e->a, e->b, xi); A[xi][xi] -= 2.0f * e->v[0] / h; break;
        case EL_V:
        case EL_GBF: stamp_branch(e->a, e->b, xi); break;
        case EL_AOP: stamp_aop(e, xi); break;
        }
    }
    if ((err = lu_factor(n)) != MNA_OK) return err;

    /* 3. Pas de temps */
    for (s = 1; s < total; s++) {
        uint8_t j;
        for (j = 0; j < tr->sub; j++) {
            t += h;
            memset(B, 0, sizeof B);
            for (k = 0; k < net->ne; k++) {
                const elem_t *e = &net->e[k];
                uint8_t xi = net->x[k];
                switch (e->type) {
                case EL_C: {
                    real geq = 2.0f * e->v[0] / h;
                    /* i_n = geq v_n - (geq v_{n-1} + i_{n-1}) */
                    rhs_current(e->b, e->a, geq * hv[k] + hi[k]);
                    break;
                }
                case EL_L:
                    B[xi] = -(2.0f * e->v[0] / h) * hi[k] - hv[k];
                    break;
                case EL_V:
                case EL_GBF: B[xi] = mna_source(e, t); break;
                case EL_I:   rhs_current(e->a, e->b, e->v[0]); break;
                }
            }
            lu_solve(n, B, x);
            for (k = 0; k < net->ne; k++) {
                const elem_t *e = &net->e[k];
                real v;
                if (e->type == EL_C) {
                    real geq = 2.0f * e->v[0] / h;
                    v = mna_v(x, e->a) - mna_v(x, e->b);
                    hi[k] = geq * (v - hv[k]) - hi[k];
                    hv[k] = v;
                } else if (e->type == EL_L) {
                    hv[k] = mna_v(x, e->a) - mna_v(x, e->b);
                    hi[k] = x[net->x[k]];
                }
            }
        }
        for (p = 0; p < tr->nprobe; p++)
            tr->out[(unsigned)s * tr->nprobe + p] = mna_v(x, tr->probe[p]);
        if (tr->progress && !tr->progress(s, total)) return MNA_ERR_ABORT;
    }
    return MNA_OK;
}

/* ------------------------------------------------------------------ */
/* Analyse fréquentielle                                               */
/* ------------------------------------------------------------------ */

int mna_ac(const net_t *net, ac_t *ac)
{
    static real xr[MNA_MAXN], xi[MNA_MAXN];
    uint8_t k, n = net->n, in = 0xFF;
    uint16_t s;
    real lf = log10f(ac->fmin), step = (log10f(ac->fmax) - lf) / (real)(ac->npts - 1);
    real prev_ph = 0.0f;

    for (k = 0; k < net->ne; k++) if (net->e[k].type == EL_GBF) { in = k; break; }
    if (in == 0xFF)
        for (k = 0; k < net->ne; k++) if (net->e[k].type == EL_V) { in = k; break; }
    if (in == 0xFF) return MNA_ERR_SIZE;

    for (s = 0; s < ac->npts; s++) {
        real f = powf(10.0f, lf + step * (real)s);
        real w = 2.0f * PI_F * f;
        int err;
        memset(A, 0, sizeof A); memset(Ai, 0, sizeof Ai);
        memset(B, 0, sizeof B); memset(Bi, 0, sizeof Bi);
        stamp_gmin(net);
        for (k = 0; k < net->ne; k++) {
            const elem_t *e = &net->e[k];
            uint8_t x = net->x[k];
            switch (e->type) {
            case EL_R:   stamp_g(e->a, e->b, 1.0f / e->v[0]); break;
            case EL_C:   stamp_gi(e->a, e->b, w * e->v[0]); break;
            case EL_L:   stamp_branch(e->a, e->b, x); Ai[x][x] -= w * e->v[0]; break;
            case EL_V:
            case EL_GBF: stamp_branch(e->a, e->b, x); if (k == in) B[x] = 1.0f; break;
            case EL_AOP: stamp_aop(e, x); break;
            }
        }
        if ((err = csolve(n, xr, xi)) != MNA_OK) return err;
        {
            real vr = mna_v(xr, ac->probe), vi = mna_v(xi, ac->probe);
            real m2 = vr * vr + vi * vi;
            real ph = atan2f(vi, vr) * (180.0f / PI_F);
            /* déroulement de phase pour une courbe continue */
            if (s) { while (ph - prev_ph > 180.0f) ph -= 360.0f; while (ph - prev_ph < -180.0f) ph += 360.0f; }
            prev_ph = ph;
            ac->mag_db[s] = m2 > 1e-30f ? 10.0f * log10f(m2) : -300.0f;
            ac->phase_deg[s] = ph;
        }
        if (ac->progress && !ac->progress(s + 1, ac->npts)) return MNA_ERR_ABORT;
    }
    return MNA_OK;
}
