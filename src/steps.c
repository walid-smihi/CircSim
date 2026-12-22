/* steps.c - calcul rédigé "comme à la main" en régime continu
 *
 * Les faits sont les potentiels des nœuds V(n), les courants des éléments I(e),
 * les résistances équivalentes Z(c) et les courants I(c) des associations,
 * plus la valeur inconnue X. Chaque règle (méthode humaine) produit un fait à
 * partir d'autres faits, avec un coût. On applique toujours la dérivation de
 * coût total minimal (Dijkstra), puis on ne garde que ce qui mène au but.
 * Coûts (en demi-points) : Ohm, mailles, nœuds = 2 ; diviseurs = 4 ;
 * Millman = 6 ; système des lois des nœuds = 40.
 */
#include <string.h>
#include <math.h>
#include "steps.h"

stext_t st;
real steps_found;
bool steps_th_valid;
uint8_t steps_th_port;
real steps_th_eth, steps_th_rth;

#define NE   MNA_MAXE
#define NN   (MNA_MAXN + 1)
#define NC   24
#define CHM  8
#define CBASE 64                      /* identifiant de branche composite */

typedef struct {
    uint8_t ser, x, y, n;
    uint8_t ch[CHM];
    int8_t  sg[CHM];                   /* sens de l'enfant par rapport à x->y */
    uint8_t mid[CHM];                  /* série : nœud après l'enfant k */
    uint8_t num;                       /* numéro affiché (Req1...) */
} comp_t;

/* --- circuit ---------------------------------------------------------- */
static const net_t *net;
static uint8_t nn, ne, ncomp;
static comp_t comp[NC];
static char ename[NE][6], eun[NE][6], ein[NE][6];
static char nnm[NN][6];
static int8_t X = -1;                 /* élément inconnu */
static sgoal_t G;

/* --- faits ------------------------------------------------------------ */
#define FV(n)  ((uint8_t)(n))
#define FI(e)  ((uint8_t)(NN + (e)))
#define FZ(c)  ((uint8_t)(NN + NE + (c)))
#define FIC(c) ((uint8_t)(NN + NE + NC + (c)))
#define FX     ((uint8_t)(NN + NE + 2 * NC))
#define FUT    ((uint8_t)(FX + 1))
#define FPT    ((uint8_t)(FX + 2))
#define NF     (FX + 3)

enum { R_GIVEN = 0, R_POTE, R_OHM, R_KCL, R_ICS, R_ICP, R_TGT, R_ZC, R_ZCINV,
       R_OHMC, R_DIVU, R_DIVI, R_MILL, R_NODAL };

static uint8_t  known[NF], frule[NF], fa[NF], fb[NF], used[NF];
static real     val[NF];
static uint16_t cost[NF], order[NF];
static uint16_t nder;

static uint8_t  b_rule, b_a, b_b, b_out;
static char     nodtxt[1200];           /* rédaction du système, insérée à sa place */
static bool     nod_said;
static bool     ac_mode;               /* associations d'impédances R, L, C */
static bool     keep_st;               /* sous-calcul : on ajoute au texte existant */
static int8_t   gna = -1, gnb = -1;    /* but : potentiels de deux nœuds */
static uint16_t b_cost;

/* --- texte ------------------------------------------------------------ */
static char L[128];

static void Lc(void) { L[0] = 0; }
static void Ls(const char *s) { strncat(L, s, sizeof L - strlen(L) - 1); }
static void Lch(char c) { size_t l = strlen(L); if (l + 1 < sizeof L) { L[l] = c; L[l + 1] = 0; } }
static void Ln(real v)                 /* nombre sans unité, parenthèses si négatif */
{
    char b[16];
    fmt_eng(v, b, NULL);
    if (v < 0) { Lch('('); Ls(b); Lch(')'); } else Ls(b);
}
static void Lu(real v, const char *u) { char b[20]; fmt_eng(v, b, u); Ls(b); }
static void Lv(real v) { Lu(v, NULL); }   /* nombre isolé, sans parenthèses */
static void out(uint8_t kind)
{
    size_t l = strlen(L) + 1;
    if (st.n >= ST_MAXLINES || st.used + l > sizeof st.pool) return;
    st.off[st.n] = st.used;
    st.kind[st.n++] = kind;
    memcpy(st.pool + st.used, L, l);
    st.used += (uint16_t)l;
    Lc();
}
static void line(uint8_t kind, const char *s) { Lc(); Ls(s); out(kind); }

/* --- noms --------------------------------------------------------------- */
void steps_names(const netmap_t *m, const circuit_t *c)
{
    uint8_t k, cnt[16];
    static const char pre[] = { '?', 'R', 'C', 'L', 'E', 'G', 'J', 'A' };
    memset(cnt, 0, sizeof cnt);
    for (k = 0; k < m->net.ne && k < NE; k++) {
        uint8_t t = m->net.e[k].type, i = ++cnt[t];
        ename[k][0] = pre[t < 8 ? t : 0];
        if (i >= 10) { ename[k][1] = (char)('0' + i / 10); ename[k][2] = (char)('0' + i % 10); ename[k][3] = 0; }
        else { ename[k][1] = (char)('0' + i); ename[k][2] = 0; }
    }
    nnm[0][0] = '0'; nnm[0][1] = 0;
    for (k = 1; k < NN; k++) { nnm[k][0] = (char)(k <= 26 ? 'A' + k - 1 : '?'); nnm[k][1] = 0; }
    if (c) for (k = 0; k < c->nlab && k < MAX_NLAB; k++) {
        uint8_t nd = m->node_of[c->ly[k]][c->lx[k]];
        if (nd != 0xFF && nd != 0 && nd < NN && c->lname[k][0]) { memcpy(nnm[nd], c->lname[k], 5); nnm[nd][5] = 0; }
    }
    memset(eun, 0, sizeof eun); memset(ein, 0, sizeof ein);
    if (c) for (k = 0; k < c->nparts && k < MAX_PARTS; k++) {
        int8_t e = m->elem_of[k];
        const part_t *p = &c->part[k];
        if (e < 0 || e >= NE) continue;
        if (p->name[0])  { memcpy(ename[e], p->name, 5); ename[e][5] = 0; }
        if (p->uname[0]) { memcpy(eun[e], p->uname, 5); eun[e][5] = 0; }
        if (p->iname[0]) { memcpy(ein[e], p->iname, 5); ein[e][5] = 0; }
    }
}
const char *steps_elem_name(uint8_t e) { return ename[e]; }
const char *steps_node_name(uint8_t n) { return nnm[n]; }

static void Lname(uint8_t br)          /* nom d'une branche (élément ou Req) */
{
    if (br < CBASE) {
        if (ac_mode && (net->e[br].type == EL_C || net->e[br].type == EL_L)) { Ls("Z("); Ls(ename[br]); Lch(')'); }
        else Ls(ename[br]);
    }
    else { char b[6] = "Req"; comp_t *c = &comp[br - CBASE];
        if (ac_mode) b[0] = 'Z';
        if (c->num >= 10) { b[3] = (char)('0' + c->num / 10); b[4] = (char)('0' + c->num % 10); b[5] = 0; }
        else { b[3] = (char)('0' + c->num); b[4] = 0; }
        Ls(b); }
}
static void LV(uint8_t n) { Ls("V("); Ls(nnm[n]); Lch(')'); }
static void LI(uint8_t br)
{
    if (br < CBASE && ein[br][0]) { Ls(ein[br]); return; }
    Ls("I("); Lname(br); Lch(')');
}
static void LU(uint8_t e)
{
    if (eun[e][0]) { Ls(eun[e]); return; }
    Ls("U("); Ls(ename[e]); Lch(')');
}

/* --- éléments ------------------------------------------------------------ */
static uint8_t etype(uint8_t e) { return net->e[e].type; }
static uint8_t ea(uint8_t e) { return net->e[e].a; }
static uint8_t eb(uint8_t e) { return net->e[e].b; }
static bool is_vsrc(uint8_t e) { return etype(e) == EL_V || etype(e) == EL_L; }
static real evalue(uint8_t e) { return etype(e) == EL_L ? 0.0f : net->e[e].v[0]; }

/* Z d'une branche : connue ? coût ? valeur ? */
static bool zk(uint8_t br)
{
    if (br >= CBASE) return known[FZ(br - CBASE)];
    return br != X || known[FX];
}
static uint16_t zc(uint8_t br)
{
    if (br >= CBASE) return cost[FZ(br - CBASE)];
    return br == X ? cost[FX] : 0;
}
static real zv(uint8_t br)
{
    if (br >= CBASE) return val[FZ(br - CBASE)];
    return br == X ? val[FX] : net->e[br].v[0];
}
static uint8_t bI(uint8_t br) { return br >= CBASE ? FIC(br - CBASE) : FI(br); }
static uint8_t bZf(uint8_t br) { return br >= CBASE ? FZ(br - CBASE) : FX; }

/* --- associations série / parallèle de résistances ---------------------- */
static void build_comps(void)
{
    static uint8_t bx[NE + NC], by[NE + NC], alive[NE + NC], ids[NE + NC];
    uint8_t nb = 0, i, j, k, changed;
    bool barrier[NN];

    ncomp = 0;
    memset(barrier, 0, sizeof barrier);
    for (i = 0; i < ne; i++) {
        uint8_t t = etype(i);
        if (t == EL_R || (ac_mode && (t == EL_C || t == EL_L))) { ids[nb] = i; bx[nb] = ea(i); by[nb] = eb(i); alive[nb] = 1; nb++; }
        else if (t != EL_C && t != 0) { barrier[ea(i)] = barrier[eb(i)] = true; }
    }
    do {
        changed = 0;
        /* parallèle : deux branches entre les mêmes nœuds */
        for (i = 0; i < nb && !changed; i++) for (j = i + 1; j < nb && !changed; j++) {
            if (!alive[i] || !alive[j] || bx[i] == by[i]) continue;
            if ((bx[i] == bx[j] && by[i] == by[j]) || (bx[i] == by[j] && by[i] == bx[j])) {
                comp_t *c;
                if (ncomp >= NC) return;
                c = &comp[ncomp];
                memset(c, 0, sizeof *c);
                c->ser = 0; c->x = bx[i]; c->y = by[i];
                for (k = 0; k < 2; k++) {
                    uint8_t b = k ? j : i;
                    int8_t s = bx[b] == c->x ? 1 : -1;
                    /* aplatit un parallèle dans un parallèle */
                    if (ids[b] >= CBASE && !comp[ids[b] - CBASE].ser) {
                        comp_t *d = &comp[ids[b] - CBASE];
                        uint8_t q;
                        for (q = 0; q < d->n && c->n < CHM; q++) { c->ch[c->n] = d->ch[q]; c->sg[c->n++] = (int8_t)(d->sg[q] * s); }
                        d->n = 0;   /* vidée : n'existe plus */
                    } else { c->ch[c->n] = ids[b]; c->sg[c->n++] = s; }
                }
                alive[j] = 0;
                ids[i] = (uint8_t)(CBASE + ncomp++);
                changed = 1;
            }
        }
        /* série : nœud non frontière relié à exactement deux branches */
        for (k = 1; k < NN && !changed; k++) {
            uint8_t deg = 0, b1 = 0, b2 = 0;
            if (barrier[k]) continue;
            for (i = 0; i < nb; i++) if (alive[i] && (bx[i] == k || by[i] == k)) { if (!deg) b1 = i; else b2 = i; deg++; }
            if (deg == 2 && k != 0) {
                comp_t *c;
                uint8_t x = bx[b1] == k ? by[b1] : bx[b1];
                uint8_t y = bx[b2] == k ? by[b2] : bx[b2];
                uint8_t parts[2], q;
                if (ncomp >= NC) return;
                c = &comp[ncomp];
                memset(c, 0, sizeof *c);
                c->ser = 1; c->x = x; c->y = y;
                parts[0] = b1; parts[1] = b2;
                for (q = 0; q < 2; q++) {
                    uint8_t b = parts[q];
                    uint8_t from = q == 0 ? x : k;           /* sens de parcours */
                    int8_t s = bx[b] == from ? 1 : -1;
                    if (ids[b] >= CBASE && comp[ids[b] - CBASE].ser) {
                        comp_t *d = &comp[ids[b] - CBASE];
                        uint8_t r;
                        if (s > 0) for (r = 0; r < d->n && c->n < CHM; r++) {
                            c->ch[c->n] = d->ch[r]; c->sg[c->n] = d->sg[r]; c->mid[c->n++] = d->mid[r];
                        } else for (r = d->n; r-- > 0 && c->n < CHM;) {
                            c->ch[c->n] = d->ch[r]; c->sg[c->n] = (int8_t)-d->sg[r];
                            c->mid[c->n++] = r ? d->mid[r - 1] : d->x;
                        }
                        d->n = 0;
                    } else {
                        c->ch[c->n] = ids[b]; c->sg[c->n] = s; c->mid[c->n++] = q == 0 ? k : y;
                    }
                }
                c->mid[c->n - 1] = y;
                alive[b2] = 0;
                ids[b1] = (uint8_t)(CBASE + ncomp++);
                bx[b1] = x; by[b1] = y;
                changed = 1;
            }
        }
        /* met à jour les extrémités des parallèles créés */
        for (i = 0; i < nb; i++) if (alive[i] && ids[i] >= CBASE) { bx[i] = comp[ids[i] - CBASE].x; by[i] = comp[ids[i] - CBASE].y; }
    } while (changed);
}

/* --- candidats ---------------------------------------------------------- */
static void cand(uint8_t rule, uint8_t a, uint8_t b, uint8_t outf, uint16_t c)
{
    if (known[outf]) return;
    if (c < b_cost) { b_cost = c; b_rule = rule; b_a = a; b_b = b; b_out = outf; }
}

#define K(f) known[f]
#define C(f) cost[f]

static void enumerate(void)
{
    uint8_t e, n, c, k;
    b_cost = 0xFFFF;

    /* Ohm sur les résistances */
    for (e = 0; e < ne; e++) {
        uint8_t a = ea(e), b = eb(e);
        if (etype(e) != EL_R) continue;
        if (zk(e)) {
            uint16_t z = zc(e);
            if (K(FV(a)) && K(FV(b))) cand(R_OHM, e, 0, FI(e), 2 + z + C(FV(a)) + C(FV(b)));
            if (K(FV(b)) && K(FI(e))) cand(R_OHM, e, 1, FV(a), 2 + z + C(FV(b)) + C(FI(e)));
            if (K(FV(a)) && K(FI(e))) cand(R_OHM, e, 2, FV(b), 2 + z + C(FV(a)) + C(FI(e)));
        } else if (K(FV(a)) && K(FV(b)) && K(FI(e)) && val[FI(e)] != 0.0f)
            cand(R_OHM, e, 3, FX, 2 + C(FV(a)) + C(FV(b)) + C(FI(e)));
    }
    /* Sources de tension (et bobines = fils en continu) */
    for (e = 0; e < ne; e++) {
        uint8_t a = ea(e), b = eb(e);
        if (!is_vsrc(e)) continue;
        if (e != X || K(FX)) {
            uint16_t x = e == X ? C(FX) : 0;
            if (K(FV(b))) cand(R_POTE, e, 0, FV(a), 2 + x + C(FV(b)));
            if (K(FV(a))) cand(R_POTE, e, 1, FV(b), 2 + x + C(FV(a)));
        } else if (K(FV(a)) && K(FV(b))) cand(R_POTE, e, 2, FX, 2 + C(FV(a)) + C(FV(b)));
    }
    /* Condition imposée */
    if (G.cond_type == COND_U || G.cond_type == COND_P) {
        uint8_t t = (uint8_t)G.cond_elem, a = ea(t), b = eb(t);
        uint16_t u = G.cond_type == COND_U ? C(FUT) : C(FPT);
        bool rk = etype(t) == EL_R && zk(t);
        if (G.cond_type == COND_U || rk) {
            if (K(FV(b))) cand(R_TGT, t, 1, FV(a), 2 + u + (rk ? zc(t) : 0) + C(FV(b)));
            if (K(FV(a))) cand(R_TGT, t, 2, FV(b), 2 + u + (rk ? zc(t) : 0) + C(FV(a)));
        }
        if (rk) cand(R_TGT, t, 0, FI(t), 2 + u + zc(t));
    }
    /* Loi des nœuds : un seul courant inconnu */
    for (n = 0; n <= nn; n++) {
        uint8_t unk = 0xFF, cntu = 0;
        uint16_t s = 2;
        for (e = 0; e < ne; e++) {
            if (ea(e) != n && eb(e) != n) continue;
            if (ea(e) == eb(e)) continue;
            if (K(FI(e))) s += C(FI(e)); else { unk = e; cntu++; }
        }
        if (cntu == 1) cand(R_KCL, n, unk, FI(unk), s);
    }
    /* Associations */
    for (c = 0; c < ncomp; c++) {
        comp_t *p = &comp[c];
        uint8_t nz = 0, uz = 0, ni = 0, ui = 0;
        uint16_t sz = 2, si = 2;
        if (!p->n) continue;
        for (k = 0; k < p->n; k++) {
            if (zk(p->ch[k])) sz += zc(p->ch[k]); else { nz++; uz = k; }
            if (K(bI(p->ch[k]))) si += C(bI(p->ch[k])); else { ni++; ui = k; }
        }
        if (!nz) cand(R_ZC, c, 0, FZ(c), sz);
        if (nz == 1 && K(FZ(c))) cand(R_ZCINV, c, uz, bZf(p->ch[uz]), 1 + sz + C(FZ(c)));
        if (p->ser) {
            for (k = 0; k < p->n; k++) {
                if (K(bI(p->ch[k]))) cand(R_ICS, c, k, FIC(c), 2 + C(bI(p->ch[k])));
                if (K(FIC(c))) cand(R_ICS, c, (uint8_t)(0x40 | k), bI(p->ch[k]), 2 + C(FIC(c)));
            }
            /* diviseur de tension : potentiel d'un nœud intermédiaire */
            if (!nz && K(FV(p->x)) && K(FV(p->y)))
                for (k = 0; k + 1 < p->n; k++)
                    cand(R_DIVU, c, k, FV(p->mid[k]), 2 + sz + C(FV(p->x)) + C(FV(p->y)));
        } else {
            if (!ni) cand(R_ICP, c, 0, FIC(c), si);
            if (ni == 1 && K(FIC(c))) cand(R_ICP, c, (uint8_t)(0x40 | ui), bI(p->ch[ui]), si + C(FIC(c)));
            if (!nz && K(FIC(c)))
                for (k = 0; k < p->n; k++)
                    cand(R_DIVI, c, k, bI(p->ch[k]), 2 + sz + C(FIC(c)));
        }
        /* Ohm sur l'association */
        if (K(FZ(c))) {
            if (K(FV(p->x)) && K(FV(p->y))) cand(R_OHMC, c, 0, FIC(c), 2 + C(FZ(c)) + C(FV(p->x)) + C(FV(p->y)));
            if (K(FV(p->y)) && K(FIC(c))) cand(R_OHMC, c, 1, FV(p->x), 2 + C(FZ(c)) + C(FV(p->y)) + C(FIC(c)));
            if (K(FV(p->x)) && K(FIC(c))) cand(R_OHMC, c, 2, FV(p->y), 2 + C(FZ(c)) + C(FV(p->x)) + C(FIC(c)));
        } else if (K(FV(p->x)) && K(FV(p->y)) && K(FIC(c)) && val[FIC(c)] != 0.0f)
            cand(R_OHMC, c, 3, FZ(c), 3 + C(FV(p->x)) + C(FV(p->y)) + C(FIC(c)));
    }
    /* Millman : nœud relié uniquement à des résistances vers des potentiels connus */
    for (n = 1; n <= nn; n++) {
        uint8_t nr = 0;
        bool ok = !K(FV(n));
        uint16_t s = 6;
        for (e = 0; e < ne && ok; e++) {
            uint8_t o;
            if (ea(e) != n && eb(e) != n) continue;
            o = ea(e) == n ? eb(e) : ea(e);
            switch (etype(e)) {
            case EL_R: if (!zk(e) || !K(FV(o)) || o == n) ok = false; else { s += zc(e) + C(FV(o)); nr++; } break;
            case EL_I: if (e == X && !K(FX)) ok = false; break;
            case EL_C: break;
            default: ok = false;
            }
        }
        if (ok && nr >= 2) cand(R_MILL, n, 0, FV(n), s);
    }
}

/* --- application d'une règle --------------------------------------------- */
static real zsum(const comp_t *p, uint8_t from, uint8_t to)
{
    real s = 0.0f;
    uint8_t k;
    for (k = from; k < to; k++) s += zv(p->ch[k]);
    return s;
}
static real ysum(const comp_t *p)
{
    real s = 0.0f;
    uint8_t k;
    for (k = 0; k < p->n; k++) s += 1.0f / zv(p->ch[k]);
    return s;
}
static real jval(uint8_t e) { return e == X ? val[FX] : net->e[e].v[0]; }

static real compute(uint8_t r, uint8_t a, uint8_t b)
{
    switch (r) {
    case R_OHM: {
        uint8_t va = FV(ea(a)), vb = FV(eb(a));
        if (b == 0) return (val[va] - val[vb]) / zv(a);
        if (b == 1) return val[vb] + zv(a) * val[FI(a)];
        if (b == 2) return val[va] - zv(a) * val[FI(a)];
        return (val[va] - val[vb]) / val[FI(a)];
    }
    case R_POTE: {
        real E = a == X ? val[FX] : evalue(a);
        if (b == 0) return val[FV(eb(a))] + E;
        if (b == 1) return val[FV(ea(a))] - E;
        return val[FV(ea(a))] - val[FV(eb(a))];
    }
    case R_TGT: {
        real u = G.cond_type == COND_U ? val[FUT] : sqrtf(val[FPT] * zv(a));
        if (b == 0) return G.cond_type == COND_U ? u / zv(a) : sqrtf(val[FPT] / zv(a));
        if (b == 1) return val[FV(eb(a))] + u;
        return val[FV(ea(a))] - u;
    }
    case R_KCL: {   /* somme des courants sortant du nœud a = 0 */
        uint8_t e;
        real s = 0.0f;
        for (e = 0; e < ne; e++) {
            if (e == b || ea(e) == eb(e)) continue;
            if (ea(e) == a) s += val[FI(e)];
            else if (eb(e) == a) s -= val[FI(e)];
        }
        return ea(b) == a ? -s : s;
    }
    case R_ZC: {
        const comp_t *p = &comp[a];
        return p->ser ? zsum(p, 0, p->n) : 1.0f / ysum(p);
    }
    case R_ZCINV: {
        const comp_t *p = &comp[a];
        real s = 0.0f;
        uint8_t k;
        if (p->ser) { for (k = 0; k < p->n; k++) if (k != b) s += zv(p->ch[k]); return val[FZ(a)] - s; }
        for (k = 0; k < p->n; k++) if (k != b) s += 1.0f / zv(p->ch[k]);
        return 1.0f / (1.0f / val[FZ(a)] - s);
    }
    case R_ICS: {
        const comp_t *p = &comp[a];
        if (b & 0x40) return p->sg[b & 0x3F] * val[FIC(a)];
        return p->sg[b] * val[bI(p->ch[b])];
    }
    case R_ICP: {
        const comp_t *p = &comp[a];
        real s = 0.0f;
        uint8_t k;
        if (!(b & 0x40)) { for (k = 0; k < p->n; k++) s += p->sg[k] * val[bI(p->ch[k])]; return s; }
        for (k = 0; k < p->n; k++) if (k != (b & 0x3F)) s += p->sg[k] * val[bI(p->ch[k])];
        return p->sg[b & 0x3F] * (val[FIC(a)] - s);
    }
    case R_DIVU: {
        const comp_t *p = &comp[a];
        return val[FV(p->y)] + zsum(p, (uint8_t)(b + 1), p->n) / zsum(p, 0, p->n) * (val[FV(p->x)] - val[FV(p->y)]);
    }
    case R_DIVI: {
        const comp_t *p = &comp[a];
        return p->sg[b] * (1.0f / zv(p->ch[b])) / ysum(p) * val[FIC(a)];
    }
    case R_OHMC: {
        const comp_t *p = &comp[a];
        if (b == 0) return (val[FV(p->x)] - val[FV(p->y)]) / val[FZ(a)];
        if (b == 1) return val[FV(p->y)] + val[FZ(a)] * val[FIC(a)];
        if (b == 2) return val[FV(p->x)] - val[FZ(a)] * val[FIC(a)];
        return (val[FV(p->x)] - val[FV(p->y)]) / val[FIC(a)];
    }
    case R_MILL: {
        uint8_t e;
        real num = 0.0f, den = 0.0f;
        for (e = 0; e < ne; e++) {
            uint8_t o;
            if (ea(e) != a && eb(e) != a) continue;
            o = ea(e) == a ? eb(e) : ea(e);
            if (etype(e) == EL_R) { num += val[FV(o)] / zv(e); den += 1.0f / zv(e); }
            else if (etype(e) == EL_I) num += eb(e) == a ? jval(e) : -jval(e);
        }
        return num / den;
    }
    }
    return 0.0f;
}

static void set_fact(uint8_t f, real v, uint8_t r, uint8_t a, uint8_t b, uint16_t c)
{
    known[f] = 1; val[f] = v; frule[f] = r; fa[f] = a; fb[f] = b; cost[f] = c;
    order[f] = nder++;
}

/* --- dépendances (pour ne garder que les étapes utiles) ------------------ */
static void mark(uint8_t f);
static void markbr_z(uint8_t br) { if (br >= CBASE) mark(FZ(br - CBASE)); else if (br == X) mark(FX); }

static void mark(uint8_t f)
{
    uint8_t r, a, b, k, e;
    if (used[f] || !known[f]) return;
    used[f] = 1;
    r = frule[f]; a = fa[f]; b = fb[f];
    switch (r) {
    case R_OHM:
        markbr_z(a);
        if (b != 1) mark(FV(ea(a)));
        if (b != 2) mark(FV(eb(a)));
        if (b != 0) mark(FI(a));
        break;
    case R_POTE:
        if (a == X && b != 2) mark(FX);
        if (b != 0) mark(FV(ea(a)));
        if (b != 1) mark(FV(eb(a)));
        break;
    case R_TGT:
        mark(G.cond_type == COND_U ? FUT : FPT);
        markbr_z(a);
        if (b == 1) mark(FV(eb(a)));
        if (b == 2) mark(FV(ea(a)));
        break;
    case R_KCL:
        for (e = 0; e < ne; e++) if (e != b && ea(e) != eb(e) && (ea(e) == a || eb(e) == a)) mark(FI(e));
        break;
    case R_ZC: case R_ZCINV:
        for (k = 0; k < comp[a].n; k++) if (r == R_ZC || k != b) markbr_z(comp[a].ch[k]);
        if (r == R_ZCINV) mark(FZ(a));
        break;
    case R_ICS:
        if (b & 0x40) mark(FIC(a)); else mark(bI(comp[a].ch[b]));
        break;
    case R_ICP:
        for (k = 0; k < comp[a].n; k++) if (!(b & 0x40) || k != (b & 0x3F)) mark(bI(comp[a].ch[k]));
        if (b & 0x40) mark(FIC(a));
        break;
    case R_DIVU:
        for (k = 0; k < comp[a].n; k++) markbr_z(comp[a].ch[k]);
        mark(FV(comp[a].x)); mark(FV(comp[a].y));
        break;
    case R_DIVI:
        for (k = 0; k < comp[a].n; k++) markbr_z(comp[a].ch[k]);
        mark(FIC(a));
        break;
    case R_OHMC:
        if (b != 3) mark(FZ(a));
        if (b != 1) mark(FV(comp[a].x));
        if (b != 2) mark(FV(comp[a].y));
        if (b != 0) mark(FIC(a));
        break;
    case R_MILL:
        for (e = 0; e < ne; e++) {
            if (ea(e) != a && eb(e) != a) continue;
            if (etype(e) == EL_R) { markbr_z(e); mark(FV(ea(e) == a ? eb(e) : ea(e))); }
            if (etype(e) == EL_I && e == X) mark(FX);
        }
        break;
    case R_NODAL:
        for (k = 0; k <= nn; k++) if (known[FV(k)] && frule[FV(k)] != R_NODAL) mark(FV(k));
        for (e = 0; e < ne; e++) if (e == X) mark(FX);
        break;
    }
}

/* --- rédaction d'une étape ---------------------------------------------- */
static uint8_t ncnum;
static void name_comp(uint8_t c) { if (!comp[c].num) comp[c].num = ++ncnum; }
static void name_br(uint8_t br) { if (br >= CBASE) name_comp((uint8_t)(br - CBASE)); }

/* Écrit "V(a) - V(b)" en simplifiant la masse ; la valeur aussi */
static void Ldiff_sym(uint8_t a, uint8_t b)
{
    if (b == 0) LV(a);
    else if (a == 0) { Ls("-"); LV(b); }
    else { LV(a); Ls(" - "); LV(b); }
}
static void Ldiff_num(uint8_t a, uint8_t b)
{
    if (b == 0) Ln(val[FV(a)]);
    else if (a == 0) { Ls("-"); Ln(val[FV(b)]); }
    else { Ln(val[FV(a)]); Ls(" - "); Ln(val[FV(b)]); }
}

/* Même chose avec parenthèses seulement s'il y a une soustraction */
static void Ldiffp_sym(uint8_t a, uint8_t b)
{
    if (a && b) { Lch('('); Ldiff_sym(a, b); Lch(')'); } else Ldiff_sym(a, b);
}
static void Ldiffp_num(uint8_t a, uint8_t b)
{
    if (a && b) { Lch('('); Ldiff_num(a, b); Lch(')'); } else Ldiff_num(a, b);
}

static void say(uint8_t f)
{
    uint8_t r = frule[f], a = fa[f], b = fb[f], k, e;
    switch (r) {
    case R_OHM:
        if (b == 0) {
            Ls("Ohm : "); LI(a); Ls(" = "); Ldiffp_sym(ea(a), eb(a)); Ls("/"); Lname(a); out(LK_TEXT);
            Ls("  = "); Ldiffp_num(ea(a), eb(a)); Ls("/"); Ln(zv(a)); Ls(" = "); Lu(val[f], "A"); out(LK_RESULT);
        } else if (b < 3) {
            uint8_t n = b == 1 ? ea(a) : eb(a), o = b == 1 ? eb(a) : ea(a);
            Ls("Ohm : "); LV(n); Ls(" = ");
            if (o) { LV(o); Ls(b == 1 ? " + " : " - "); } else if (b == 2) Ls("-");
            Lname(a); Ls(" x "); LI(a); out(LK_TEXT);
            Ls("  = ");
            if (o) { Ln(val[FV(o)]); Ls(b == 1 ? " + " : " - "); } else if (b == 2) Ls("-");
            Ln(zv(a)); Ls(" x "); Ln(val[FI(a)]); Ls(" = "); Lu(val[f], "V"); out(LK_RESULT);
        } else {
            Ls("Ohm : "); Lname(a); Ls(" = "); Ldiffp_sym(ea(a), eb(a)); Ls("/"); LI(a); out(LK_TEXT);
            Ls("  = "); Ldiffp_num(ea(a), eb(a)); Ls("/"); Ln(val[FI(a)]); Ls(" = "); Lu(val[f], "Ohm"); out(LK_RESULT);
        }
        break;
    case R_POTE:
        if (etype(a) == EL_L) {
            Lname(a); Ls(" = fil en continu : "); LV(b == 0 ? ea(a) : eb(a)); Ls(" = "); Lu(val[f], "V"); out(LK_RESULT);
        } else if (b == 2) {
            Ls("Maille : "); Lname(a); Ls(" = "); Ldiff_sym(ea(a), eb(a)); out(LK_TEXT);
            Ls("  = "); Ldiff_num(ea(a), eb(a)); Ls(" = "); Lu(val[f], "V"); out(LK_RESULT);
        } else {
            uint8_t n = b == 0 ? ea(a) : eb(a), o = b == 0 ? eb(a) : ea(a);
            real E = a == X ? val[FX] : evalue(a);
            Ls("Source : "); LV(n); Ls(" = ");
            if (o) { LV(o); Ls(b == 0 ? " + " : " - "); } else if (b == 1) Ls("-");
            Lname(a);
            if (o) { Ls(" = "); Ln(val[FV(o)]); Ls(b == 0 ? " + " : " - "); Ln(E); }
            Ls(" = "); Lu(val[f], "V"); out(LK_RESULT);
        }
        break;
    case R_TGT: {
        const char *u = G.cond_type == COND_U ? "U" : "P";
        if (b == 0) {
            if (G.cond_type == COND_U) { LI(a); Ls(" = "); LU(a); Ls("/"); Lname(a); Ls(" = "); Ln(val[FUT]); Ls("/"); Ln(zv(a)); }
            else { LI(a); Ls(" = rac(P/"); Lname(a); Ls(") = rac("); Ln(val[FPT]); Ls("/"); Ln(zv(a)); Lch(')'); }
            Ls(" = "); Lu(val[f], "A"); out(LK_RESULT);
        } else {
            uint8_t n = b == 1 ? ea(a) : eb(a), o = b == 1 ? eb(a) : ea(a);
            LV(n); Ls(" = ");
            if (o) { LV(o); Ls(b == 1 ? " + " : " - "); } else if (b == 2) Ls("-");
            if (G.cond_type == COND_U) LU(a);
            else { Ls("rac(P x "); Lname(a); Lch(')'); }
            Ls(" = "); Lu(val[f], "V"); out(LK_RESULT);
            (void)u;
        }
        break;
    }
    case R_KCL: {
        bool first = true;
        bool gen = etype(b) == EL_V || etype(b) == EL_I;   /* source : courant débité */
        if (gen) {
            Ls("Noeuds en "); Ls(nnm[a]); Ls(" : "); Lname(b); Ls(" debite ");
            for (e = 0; e < ne; e++) {
                bool in;
                if (e == b || ea(e) == eb(e) || (ea(e) != a && eb(e) != a) || etype(e) == EL_C) continue;
                in = (eb(e) == a) == (ea(b) == a);
                if (!first || in) Ls(in ? (first ? "-" : " - ") : " + ");
                LI(e); first = false;
            }
            out(LK_TEXT);
            Ls("  = "); Lu(-val[f], "A"); out(LK_RESULT);
            break;
        }
        Ls("Noeuds en "); Ls(nnm[a]); Ls(" : "); LI(b); Ls(" = ");
        for (e = 0; e < ne; e++) {
            bool in;
            if (e == b || ea(e) == eb(e) || (ea(e) != a && eb(e) != a)) continue;
            if (etype(e) == EL_C) continue;
            /* I(b) sortant si b part de a ; on exprime avec les autres */
            in = (eb(e) == a) == (ea(b) == a);
            if (!first || !in) Ls(in ? " + " : " - ");
            LI(e); first = false;
        }
        if (first) Ls("0");
        out(LK_TEXT);
        Ls("  = "); Lu(val[f], "A"); out(LK_RESULT);
        break;
    }
    case R_ZC: {
        const comp_t *p = &comp[a];
        name_comp(a);
        for (k = 0; k < p->n; k++) name_br(p->ch[k]);
        Lname((uint8_t)(CBASE + a)); Ls(" = ");
        if (p->ser) {
            for (k = 0; k < p->n; k++) { if (k) Ls(" + "); Lname(p->ch[k]); }
            Ls(" (serie)"); out(LK_TEXT); Ls("  = ");
            for (k = 0; k < p->n; k++) { if (k) Ls(" + "); Ln(zv(p->ch[k])); }
        } else if (p->n == 2) {
            Lname(p->ch[0]); Ls(" // "); Lname(p->ch[1]); Ls(" = "); Lname(p->ch[0]); Ls("."); Lname(p->ch[1]);
            Ls("/("); Lname(p->ch[0]); Ls("+"); Lname(p->ch[1]); Lch(')'); out(LK_TEXT);
            Ls("  = "); Ln(zv(p->ch[0])); Ls(" x "); Ln(zv(p->ch[1])); Ls("/("); Ln(zv(p->ch[0])); Ls(" + "); Ln(zv(p->ch[1])); Lch(')');
        } else {
            Ls("1/(");
            for (k = 0; k < p->n; k++) { if (k) Ls(" + "); Ls("1/"); Lname(p->ch[k]); }
            Ls(") (parallele)"); out(LK_TEXT); Ls("  = 1/(");
            for (k = 0; k < p->n; k++) { if (k) Ls(" + "); Ls("1/"); Ln(zv(p->ch[k])); }
            Lch(')');
        }
        Ls(" = "); Lu(val[f], "Ohm"); out(LK_RESULT);
        break;
    }
    case R_ZCINV: {
        const comp_t *p = &comp[a];
        uint8_t u = p->ch[b];
        name_comp(a); name_br(u);
        Lname(u); Ls(" = ");
        if (p->ser) {
            Lname((uint8_t)(CBASE + a));
            for (k = 0; k < p->n; k++) if (k != b) { Ls(" - "); Lname(p->ch[k]); }
            out(LK_TEXT); Ls("  = "); Ln(val[FZ(a)]);
            for (k = 0; k < p->n; k++) if (k != b) { Ls(" - "); Ln(zv(p->ch[k])); }
        } else {
            Ls("1/(1/"); Lname((uint8_t)(CBASE + a));
            for (k = 0; k < p->n; k++) if (k != b) { Ls(" - 1/"); Lname(p->ch[k]); }
            Lch(')'); out(LK_TEXT);
            Ls("  = 1/(1/"); Ln(val[FZ(a)]);
            for (k = 0; k < p->n; k++) if (k != b) { Ls(" - 1/"); Ln(zv(p->ch[k])); }
            Lch(')');
        }
        Ls(" = "); Lu(val[f], "Ohm"); out(LK_RESULT);
        break;
    }
    case R_ICS: {
        const comp_t *p = &comp[a];
        name_comp(a);
        for (k = 0; k < p->n; k++) name_br(p->ch[k]);
        Ls("Serie (meme courant) : ");
        if (b & 0x40) { LI(p->ch[b & 0x3F]); Ls(" = "); LI((uint8_t)(CBASE + a)); }
        else { LI((uint8_t)(CBASE + a)); Ls(" = "); LI(p->ch[b]); }
        out(LK_TEXT); Ls("  = "); Lu(val[f], "A"); out(LK_RESULT);
        break;
    }
    case R_ICP: {
        const comp_t *p = &comp[a];
        name_comp(a);
        for (k = 0; k < p->n; k++) name_br(p->ch[k]);
        Ls("Noeuds : ");
        if (!(b & 0x40)) {
            LI((uint8_t)(CBASE + a)); Ls(" = ");
            for (k = 0; k < p->n; k++) { if (k) Ls(" + "); LI(p->ch[k]); }
        } else {
            LI(p->ch[b & 0x3F]); Ls(" = "); LI((uint8_t)(CBASE + a));
            for (k = 0; k < p->n; k++) if (k != (b & 0x3F)) { Ls(" - "); LI(p->ch[k]); }
        }
        out(LK_TEXT); Ls("  = "); Lu(val[f], "A"); out(LK_RESULT);
        break;
    }
    case R_DIVU: {
        const comp_t *p = &comp[a];
        uint8_t m = p->mid[b];
        for (k = 0; k < p->n; k++) name_br(p->ch[k]);
        Ls("Diviseur de tension :"); out(LK_TEXT);
        Ls(" "); LV(m); Ls(" = ");
        if (p->y) { LV(p->y); Ls(" + "); }
        Ldiffp_sym(p->x, p->y); Ls(" x ");
        if (p->n - b - 1 > 1) Lch('(');
        for (k = (uint8_t)(b + 1); k < p->n; k++) { if (k > b + 1) Lch('+'); Lname(p->ch[k]); }
        if (p->n - b - 1 > 1) Lch(')');
        Ls("/(");
        for (k = 0; k < p->n; k++) { if (k) Lch('+'); Lname(p->ch[k]); }
        Lch(')'); out(LK_TEXT);
        Ls("  = ");
        if (p->y) { Ln(val[FV(p->y)]); Ls(" + "); }
        Ln(val[FV(p->x)] - val[FV(p->y)]); Ls(" x "); Ln(zsum(p, (uint8_t)(b + 1), p->n));
        Ls("/"); Ln(zsum(p, 0, p->n)); Ls(" = "); Lu(val[f], "V"); out(LK_RESULT);
        break;
    }
    case R_DIVI: {
        const comp_t *p = &comp[a];
        uint8_t ch = p->ch[b];
        name_comp(a);
        for (k = 0; k < p->n; k++) name_br(p->ch[k]);
        Ls("Diviseur de courant :"); out(LK_TEXT);
        Ls(" "); LI(ch); Ls(" = ");
        if (p->n == 2) {
            Lname(p->ch[1 - b]); Ls("/("); Lname(p->ch[0]); Ls("+"); Lname(p->ch[1]); Ls(") x "); LI((uint8_t)(CBASE + a));
            out(LK_TEXT); Ls("  = "); Ln(zv(p->ch[1 - b])); Ls("/"); Ln(zv(p->ch[0]) + zv(p->ch[1]));
        } else {
            Ls("(1/"); Lname(ch); Ls(")/(1/"); Lname((uint8_t)(CBASE + a)); Ls(") x "); LI((uint8_t)(CBASE + a));
            out(LK_TEXT); Ls("  = ("); Ln(1.0f / zv(ch)); Ls(")/("); Ln(ysum(p)); Lch(')');
        }
        Ls(" x "); Ln(val[FIC(a)]); Ls(" = "); Lu(val[f], "A"); out(LK_RESULT);
        break;
    }
    case R_OHMC: {
        const comp_t *p = &comp[a];
        uint8_t me = (uint8_t)(CBASE + a);
        name_comp(a);
        if (b == 0) {
            Ls("Ohm : "); LI(me); Ls(" = "); Ldiffp_sym(p->x, p->y); Ls("/"); Lname(me); out(LK_TEXT);
            Ls("  = "); Ldiffp_num(p->x, p->y); Ls("/"); Ln(val[FZ(a)]); Ls(" = "); Lu(val[f], "A");
        } else if (b < 3) {
            uint8_t n = b == 1 ? p->x : p->y, o = b == 1 ? p->y : p->x;
            Ls("Ohm : "); LV(n); Ls(" = ");
            if (o) { LV(o); Ls(b == 1 ? " + " : " - "); }
            Lname(me); Ls(" x "); LI(me); out(LK_TEXT);
            Ls("  = ");
            if (o) { Ln(val[FV(o)]); Ls(b == 1 ? " + " : " - "); }
            Ln(val[FZ(a)]); Ls(" x "); Ln(val[FIC(a)]); Ls(" = "); Lu(val[f], "V");
        } else {
            Ls("Ohm : "); Lname(me); Ls(" = "); Ldiffp_sym(p->x, p->y); Ls("/"); LI(me); out(LK_TEXT);
            Ls("  = "); Ldiffp_num(p->x, p->y); Ls("/"); Ln(val[FIC(a)]); Ls(" = "); Lu(val[f], "Ohm");
        }
        out(LK_RESULT);
        break;
    }
    case R_MILL: {
        bool first = true;
        Ls("Millman en "); Ls(nnm[a]); Ls(" :"); out(LK_TEXT);
        Ls(" "); LV(a); Ls(" = (");
        for (e = 0; e < ne; e++) {
            uint8_t o;
            if (ea(e) != a && eb(e) != a) continue;
            o = ea(e) == a ? eb(e) : ea(e);
            if (etype(e) == EL_R && o) { if (!first) Ls(" + "); LV(o); Lch('/'); Lname(e); first = false; }
            if (etype(e) == EL_I) { Ls(eb(e) == a ? (first ? "" : " + ") : " - "); Lname(e); first = false; }
        }
        if (first) Lch('0');
        Ls(")/(");
        first = true;
        for (e = 0; e < ne; e++) if (etype(e) == EL_R && (ea(e) == a || eb(e) == a)) { if (!first) Ls(" + "); Ls("1/"); Lname(e); first = false; }
        Lch(')'); out(LK_TEXT);
        {
            real num = 0.0f, den = 0.0f;
            for (e = 0; e < ne; e++) {
                uint8_t o;
                if (ea(e) != a && eb(e) != a) continue;
                o = ea(e) == a ? eb(e) : ea(e);
                if (etype(e) == EL_R) { num += val[FV(o)] / zv(e); den += 1.0f / zv(e); }
                else if (etype(e) == EL_I) num += eb(e) == a ? jval(e) : -jval(e);
            }
            Ls("  = "); Ln(num); Ls("/"); Ln(den); Ls(" = "); Lu(val[f], "V"); out(LK_RESULT);
        }
        break;
    }
    case R_NODAL:
        if (!nod_said) {
            char *p = nodtxt, *q;
            nod_said = true;
            line(LK_TITLE, "Lois des noeuds (systeme) :");
            while ((q = strchr(p, '\n')) != NULL) { *q = 0; line(LK_TEXT, p); p = q + 1; }
            line(LK_TEXT, " On resout le systeme :");
        }
        Ls("  "); LV((uint8_t)f); Ls(" = "); Lu(val[f], "V"); out(LK_RESULT);
        break;
    }
}

/* --- lois des nœuds en système (dernier recours) ------------------------ */
static int nodal(uint16_t *c_out)
{
    static real M[MNA_MAXN][MNA_MAXN + 1];
    uint8_t idx[NN], list[MNA_MAXN], m = 0, i, j, k, e;
    uint16_t s = 40;
    memset(idx, 0xFF, sizeof idx);
    for (i = 1; i <= nn; i++) if (!known[FV(i)]) { idx[i] = m; list[m++] = i; }
    if (!m || m > 6) return -1;            /* au-delà, ce n'est plus "à la main" */
    for (e = 0; e < ne; e++) {
        uint8_t t = etype(e);
        bool touch = idx[ea(e)] != 0xFF || idx[eb(e)] != 0xFF;
        if (!touch) continue;
        if (t == EL_R && e == X && !known[FX]) return -1;
        if (t != EL_R && t != EL_I && t != EL_C) return -1;   /* source de tension entre nœuds inconnus */
        if (t == EL_I && e == X && !known[FX]) return -1;
    }
    memset(M, 0, sizeof M);
    for (e = 0; e < ne; e++) {
        uint8_t a = ea(e), b = eb(e);
        if (etype(e) == EL_R) {
            real g = 1.0f / zv(e);
            if (idx[a] != 0xFF) { M[idx[a]][idx[a]] += g; if (idx[b] != 0xFF) M[idx[a]][idx[b]] -= g; else M[idx[a]][m] += g * val[FV(b)]; }
            if (idx[b] != 0xFF) { M[idx[b]][idx[b]] += g; if (idx[a] != 0xFF) M[idx[b]][idx[a]] -= g; else M[idx[b]][m] += g * val[FV(a)]; }
            if (idx[a] != 0xFF || idx[b] != 0xFF) s += zc(e) + (idx[a] == 0xFF ? cost[FV(a)] : 0) + (idx[b] == 0xFF ? cost[FV(b)] : 0);
        } else if (etype(e) == EL_I) {
            real J = jval(e);
            if (idx[b] != 0xFF) M[idx[b]][m] += J;
            if (idx[a] != 0xFF) M[idx[a]][m] -= J;
        }
    }
    /* Rédaction du système (stockée, insérée à sa place dans la rédaction) */
    nodtxt[0] = 0;
    for (i = 0; i < m; i++) {      /* forme littérale : somme des courants sortants = 0 */
        uint8_t n = list[i];
        bool first = true;
        Lc(); Ls(" "); Ls(nnm[n]); Ls(" : ");
        for (e = 0; e < ne; e++) {
            uint8_t o;
            if ((ea(e) != n && eb(e) != n) || etype(e) == EL_C) continue;
            o = ea(e) == n ? eb(e) : ea(e);
            if (etype(e) == EL_R) {
                if (!first) Ls(" + ");
                if (o) { Lch('('); LV(n); Ls("-"); LV(o); Lch(')'); } else LV(n);
                Lch('/'); Lname(e);
            } else { Ls(eb(e) == n ? " - " : " + "); Lname(e); }
            first = false;
        }
        Ls(" = 0\n");
        if (strlen(nodtxt) + strlen(L) < sizeof nodtxt) strcat(nodtxt, L);
    }
    for (i = 0; i < m; i++) {
        bool first = true;
        Lc(); Ls(" soit "); Ls(nnm[list[i]]); Ls(" : ");
        for (j = 0; j < m; j++) if (M[i][j] != 0.0f) {
            if (!first || M[i][j] < 0) Ls(M[i][j] < 0 ? " - " : " + ");
            Ln(fabsf(M[i][j])); Ls("."); LV(list[j]); first = false;
        }
        Ls(" = "); Ln(M[i][m]); Lch('\n');
        if (strlen(nodtxt) + strlen(L) < sizeof nodtxt) strcat(nodtxt, L);
    }
    Lc();
    /* Gauss avec pivot */
    for (k = 0; k < m; k++) {
        uint8_t p = k;
        for (i = (uint8_t)(k + 1); i < m; i++) if (fabsf(M[i][k]) > fabsf(M[p][k])) p = i;
        if (M[p][k] == 0.0f) return -1;
        if (p != k) for (j = 0; j <= m; j++) { real t = M[k][j]; M[k][j] = M[p][j]; M[p][j] = t; }
        for (i = 0; i < m; i++) if (i != k) {
            real fct = M[i][k] / M[k][k];
            for (j = k; j <= m; j++) M[i][j] -= fct * M[k][j];
        }
    }
    for (i = 0; i < m; i++) set_fact(FV(list[i]), M[i][m] / M[i][i], R_NODAL, list[i], 0, s);
    *c_out = s;
    return 0;
}

/* --- vérification par simulation MNA ------------------------------------ */
static real mna_quantity(net_t *w, uint8_t e, uint8_t type)
{
    static real x[MNA_MAXN];
    real v, i;
    if (mna_dc(w, x) != MNA_OK) return NAN;
    mna_elem_vi_dc(w, x, e, &v, &i);
    if (type == COND_U) return fabsf(v);
    if (type == COND_I) return fabsf(i);
    return fabsf(v * i);
}

/* Résolution numérique de l'inconnue quand aucune méthode directe n'aboutit */
static int numeric_inverse(void)
{
    static net_t w;
    real sols[4];
    uint8_t ns = 0, k;
    bool pos = etype((uint8_t)X) == EL_R || etype((uint8_t)X) == EL_C || etype((uint8_t)X) == EL_L;
    memcpy(&w, net, sizeof w);
    line(LK_TITLE, "Pas de methode simple qui isole l'inconnue :");
    Lc(); Ls(" on resout f("); Ls(ename[X]); Ls(") = cible numeriquement"); out(LK_NOTE);
    if (pos) {
        /* balayage logarithmique de 1 mOhm à 1 GOhm puis dichotomie */
        real prev = 0.0f, lp = -3.0f;
        int i;
        for (i = 0; i <= 48 && ns < 4; i++) {
            real l = -3.0f + 0.25f * (real)i, f;
            w.e[X].v[0] = powf(10.0f, l);
            f = mna_quantity(&w, (uint8_t)G.cond_elem, G.cond_type) - fabsf(G.cond_val);
            if (i && (f == 0.0f || (f > 0) != (prev > 0))) {
                real lo = lp, hi = l, flo = prev;
                for (k = 0; k < 30; k++) {
                    real mid = 0.5f * (lo + hi), fm;
                    w.e[X].v[0] = powf(10.0f, mid);
                    fm = mna_quantity(&w, (uint8_t)G.cond_elem, G.cond_type) - fabsf(G.cond_val);
                    if ((fm > 0) == (flo > 0)) { lo = mid; flo = fm; } else hi = mid;
                }
                sols[ns++] = powf(10.0f, 0.5f * (lo + hi));
            }
            prev = f; lp = l;
        }
    } else {
        /* source : grandeur affine en sa valeur (au signe près) */
        real f0, f1;
        w.e[X].v[0] = 0.0f; f0 = mna_quantity(&w, (uint8_t)G.cond_elem, G.cond_type);
        w.e[X].v[0] = 1.0f; f1 = mna_quantity(&w, (uint8_t)G.cond_elem, G.cond_type);
        if (G.cond_type != COND_P && f1 != f0) sols[ns++] = (fabsf(G.cond_val) - f0) / (f1 - f0);
    }
    if (!ns) { line(LK_RESULT, "Aucune valeur ne satisfait la condition"); return ST_NOSOL; }
    for (k = 0; k < ns; k++) {
        Lc(); Ls("=> "); Ls(ename[X]); Ls(" = ");
        Lu(sols[k], etype((uint8_t)X) == EL_R ? "Ohm" : (etype((uint8_t)X) == EL_V ? "V" : "A"));
        out(LK_RESULT);
    }
    steps_found = sols[0];
    return ST_OK;
}

/* --- point d'entrée ------------------------------------------------------ */
static int solve1(const netmap_t *m, const sgoal_t *g)
{
    uint8_t e, k;
    int res = ST_OK;

    net = &m->net; nn = net->nn; ne = net->ne; G = *g; X = g->unknown;
    if (!keep_st) { memset(&st, 0, sizeof st); ncnum = 0; steps_found = NAN; }
    memset(known, 0, sizeof known); memset(used, 0, sizeof used);
    memset(cost, 0, sizeof cost); nder = 0; nod_said = false;

    for (e = 0; e < ne; e++) {
        uint8_t t = etype(e);
        if (t == EL_GBF || t == EL_AOP) {
            line(LK_NOTE, t == EL_GBF ? "Le GBF n'est pas encore gere par le" : "L'AOP n'est pas encore gere par le");
            line(LK_NOTE, "calcul detaille (utilise la simulation).");
            return ST_UNSUPPORTED;
        }
    }
    build_comps();

    /* faits de départ */
    set_fact(FV(0), 0.0f, R_GIVEN, 0, 0, 0);
    for (e = 0; e < ne; e++) {
        if (etype(e) == EL_C) set_fact(FI(e), 0.0f, R_GIVEN, e, 0, 0);
        if (etype(e) == EL_I && e != X) set_fact(FI(e), net->e[e].v[0], R_GIVEN, e, 0, 0);
    }
    if (g->cond_type == COND_U) set_fact(FUT, g->cond_val, R_GIVEN, 0, 0, 0);
    if (g->cond_type == COND_P) set_fact(FPT, g->cond_val, R_GIVEN, 0, 0, 0);
    if (g->cond_type == COND_I) set_fact(FI(g->cond_elem), g->cond_val, R_GIVEN, 0, 0, 0);

    /* Dijkstra sur les méthodes */
    for (;;) {
        bool done;
        if (gna >= 0) done = known[FV(gna)] && known[FV(gnb)];
        else if (X >= 0) done = known[FX];
        else if (g->target >= 0) done = known[FV(ea(g->target))] && known[FV(eb(g->target))] && known[FI(g->target)];
        else done = false;
        if (done) break;
        enumerate();
        if (b_cost == 0xFFFF) {
            uint16_t c;
            if (nodal(&c) == 0) continue;
            break;
        }
        set_fact(b_out, compute(b_rule, b_a, b_b), b_rule, b_a, b_b, b_cost);
        /* source de courant inconnue : son courant EST l'inconnue */
        if (X >= 0 && etype((uint8_t)X) == EL_I && b_out == FI(X)) set_fact(FX, val[FI(X)], R_KCL, b_a, b_b, b_cost);
    }

    /* Sélection des étapes utiles */
    if (gna >= 0) {
        if (!known[FV(gna)] || !known[FV(gnb)]) return ST_STUCK;
        mark(FV(gna)); mark(FV(gnb));
    } else if (X >= 0) {
        if (!known[FX]) { st.n = 0; st.used = 0; return ST_STUCK; }
        mark(FX);
    } else if (g->target >= 0) {
        mark(FV(ea(g->target))); mark(FV(eb(g->target))); mark(FI(g->target));
    } else {
        for (e = 0; e < ne; e++) if (known[FI(e)]) mark(FI(e));
        for (k = 0; k <= nn; k++) if (known[FV(k)]) mark(FV(k));
    }

    if (X < 0 || known[FX]) {
        uint16_t i;
        if (!keep_st) line(LK_TITLE, X >= 0 ? "Detail des etapes :" : "Calcul :");
        /* rédige dans l'ordre où les faits ont été trouvés */
        for (i = 0; i < nder; i++)
            for (k = 0; k < NF; k++)
                if (used[k] && order[k] == i && frule[k] != R_GIVEN) say(k);
        if (X >= 0 && !keep_st) {
            steps_found = val[FX];
            Lc(); Ls("=> "); Ls(ename[X]); Ls(" = ");
            Lu(val[FX], etype((uint8_t)X) == EL_R ? "Ohm" : (etype((uint8_t)X) == EL_V ? "V" : "A"));
            out(LK_RESULT);
        }
    }

    if (keep_st) return res;

    /* Bilan pour l'élément visé */
    if (g->target >= 0 && known[FI(g->target)]) {
        uint8_t t = (uint8_t)g->target;
        real u = val[FV(ea(t))] - val[FV(eb(t))], i = val[FI(t)];
        line(LK_TITLE, "Bilan :");
        Lc(); LU(t); Ls(" = "); Ldiff_sym(ea(t), eb(t)); Ls(" = "); Lu(u, "V"); out(LK_RESULT);
        Lc(); LI(t); Ls(" = "); Lu(i, "A"); out(LK_RESULT);
        Lc(); Ls("P("); Ls(ename[t]); Ls(") = U x I = "); Lu(u * i, "W");
        if (etype(t) != EL_R) Ls(u * i < 0 ? " (fournie)" : " (recue)");
        out(LK_RESULT);
    }

    /* Bilan complet quand on a tout calculé */
    if (X < 0 && g->target < 0) {
        line(LK_TITLE, "Bilan :");
        for (e = 0; e < ne; e++) {
            real u, i;
            bool src = etype(e) == EL_V || etype(e) == EL_I;
            if (!known[FI(e)] || !known[FV(ea(e))] || !known[FV(eb(e))]) continue;
            u = val[FV(ea(e))] - val[FV(eb(e))];
            i = val[FI(e)];
            if (src) i = -i;                        /* convention générateur */
            Lc(); Ls(ename[e]); Ls(" : U="); Lu(u, "V"); Ls(" I="); Lu(i, "A");
            Ls(src ? " fournit " : " P="); Lu(u * i, "W");
            out(LK_RESULT);
        }
    }

    /* Vérification indépendante par la simulation */
    if (X >= 0 && res == ST_OK && steps_found == steps_found) {
        static net_t w;
        real q;
        memcpy(&w, net, sizeof w);
        w.e[X].v[0] = steps_found;
        q = mna_quantity(&w, (uint8_t)g->cond_elem, g->cond_type);
        Lc(); Ls("Verification (simulation) : ");
        Ls(g->cond_type == COND_U ? "U = " : g->cond_type == COND_I ? "I = " : "P = ");
        Lu(q, g->cond_type == COND_U ? "V" : g->cond_type == COND_I ? "A" : "W");
        out(LK_NOTE);
    }
    if (X < 0 && g->target >= 0 && !known[FI(g->target)]) {
        line(LK_NOTE, "Methodes a la main epuisees :");
        line(LK_NOTE, "ce circuit demande la simulation.");
        return ST_STUCK;
    }
    return res;
}

/* La condition est donnée en valeur positive ; le sens réel (a->b ou b->a)
 * n'est pas connu d'avance : on essaie les deux et on garde celui que la
 * simulation confirme. */
static int solve_signed(const netmap_t *m, const sgoal_t *g)
{
    int r;
    sgoal_t g2;
    r = solve1(m, g);
    if (g->unknown < 0 || g->cond_type == COND_NONE) return r;
    {
        static net_t w;
        real q = NAN;
        bool bad = !(steps_found == steps_found);
        if (!bad) {
            uint8_t t = m->net.e[g->unknown].type;
            memcpy(&w, &m->net, sizeof w);
            w.e[g->unknown].v[0] = steps_found;
            q = mna_quantity(&w, (uint8_t)g->cond_elem, g->cond_type);
            bad = ((t == EL_R || t == EL_C || t == EL_L) && steps_found <= 0.0f)
                  || !(fabsf(q - g->cond_val) <= 1e-3f * fabsf(g->cond_val) + 1e-9f);
        }
        if (!bad) return r;
    }
    if (g->cond_type == COND_P) return r;
    g2 = *g;
    g2.cond_val = -g->cond_val;
    return solve1(m, &g2);
}

/* ------------------------------------------------------------------ */
/* Thévenin                                                             */
/* ------------------------------------------------------------------ */
static uint8_t uf2[NN];
static uint8_t f2(uint8_t a) { while (uf2[a] != a) a = uf2[a] = uf2[uf2[a]]; return a; }

/* Rédige Eth et Rth vus par l'élément port ; false si impossible */
static bool thevenin(const netmap_t *m, uint8_t port, real *eth, real *rth)
{
    static netmap_t w;
    sgoal_t g0;
    uint8_t pa = m->net.e[port].a, pb = m->net.e[port].b, e, c, ra, rb;
    int r;
    int8_t top = -1;

    /* 1. Eth : on retire le composant, tension à vide */
    memcpy(&w, m, sizeof w);
    w.net.e[port].type = EL_C;              /* un C en continu = circuit ouvert */
    steps_th_valid = false;
    Lc(); Ls("1) Eth : on retire "); Ls(ename[port]); Ls(", U a vide"); out(LK_TITLE);
    line(LK_NOTE, " (figure 1 : touche fenetre)");
    memset(&g0, 0, sizeof g0);
    g0.unknown = -1; g0.target = -1; g0.cond_elem = -1;
    keep_st = true; gna = (int8_t)pa; gnb = (int8_t)pb;
    r = solve1(&w, &g0);
    keep_st = false; gna = gnb = -1;
    if (r != ST_OK) return false;
    *eth = val[FV(pa)] - val[FV(pb)];
    Lc(); Ls("Eth = "); Ldiff_sym(pa, pb); Ls(" = "); Lu(*eth, "V"); out(LK_RESULT);

    /* 2. Rth : sources éteintes, associations vues entre les bornes */
    memcpy(&w, m, sizeof w);
    for (e = 0; e < NN; e++) uf2[e] = e;
    for (e = 0; e < w.net.ne; e++) {
        uint8_t t = w.net.e[e].type;
        if (e != port && (t == EL_V || t == EL_L)) { uint8_t x = f2(w.net.e[e].a), y = f2(w.net.e[e].b); if (x != y) uf2[x] = y; }
    }
    ra = f2(pa); rb = f2(pb);
    for (e = 0; e < w.net.ne; e++) {
        elem_t *x = &w.net.e[e];
        if (e == port) { x->type = EL_I; x->a = ra; x->b = rb; continue; }   /* frontière */
        if (x->type == EL_R) { x->a = f2(x->a); x->b = f2(x->b); }
        else x->type = EL_C;               /* sources éteintes, condensateurs ouverts */
    }
    line(LK_TITLE, "2) Rth : sources eteintes");
    line(LK_NOTE, " (E -> fil, J -> coupe), vu des bornes");
    line(LK_NOTE, " (figure 2 : touche fenetre)");
    steps_th_valid = true; steps_th_port = port; steps_th_eth = *eth; steps_th_rth = 0.0f;
    if (ra == rb) { *rth = 0.0f; line(LK_RESULT, "Bornes reliees par un fil : Rth = 0"); return true; }
    net = &w.net; nn = net->nn; ne = net->ne; X = -1;
    memset(known, 0, sizeof known);
    build_comps();
    for (c = 0; c < ncomp; c++)
        if (comp[c].n && ((comp[c].x == ra && comp[c].y == rb) || (comp[c].x == rb && comp[c].y == ra))) top = (int8_t)c;
    if (top >= 0) {
        /* les associations sont créées dans l'ordre : les enfants avant les parents */
        for (c = 0; c <= (uint8_t)top; c++) {
            if (!comp[c].n) continue;
            set_fact(FZ(c), compute(R_ZC, c, 0), R_ZC, c, 0, 0);
        }
        /* rédige seulement les associations utiles à "top" */
        memset(used, 0, sizeof used);
        mark(FZ(top));
        for (c = 0; c <= (uint8_t)top; c++) if (used[FZ(c)]) say(FZ(c));
        *rth = val[FZ(top)];
        Lc(); Ls("Rth = "); Lname((uint8_t)(CBASE + top)); Ls(" = "); Lu(*rth, "Ohm"); out(LK_RESULT);
        return true;
    }
    for (e = 0; e < ne; e++)
        if (net->e[e].type == EL_R && ((net->e[e].a == ra && net->e[e].b == rb) || (net->e[e].a == rb && net->e[e].b == ra))) {
            *rth = net->e[e].v[0];
            Lc(); Ls("Rth = "); Ls(ename[e]); Ls(" = "); Lu(*rth, "Ohm"); out(LK_RESULT);
            return true;
        }
    /* pas réductible (pont) : source d'essai 1 A, calcul par simulation */
    {
        static real xx[MNA_MAXN];
        w.net.e[port].v[0] = 1.0f;
        if (mna_prepare(&w.net) != MNA_OK || mna_dc(&w.net, xx) != MNA_OK) return false;
        *rth = fabsf(mna_v(xx, rb) - mna_v(xx, ra));
        line(LK_NOTE, " Pas d'association simple (pont) :");
        Lc(); Ls(" source d'essai 1 A => Rth = "); Lu(*rth, "Ohm"); out(LK_RESULT);
    }
    return true;
}

/* Inconnue = charge, condition sur elle-même : méthode de Thévenin */
static int thevenin_inverse(const netmap_t *m, const sgoal_t *g)
{
    real eth, rth, c = fabsf(g->cond_val), sols[2];
    uint8_t ns = 0, x = (uint8_t)g->unknown, k;
    const char *xn;
    memset(&st, 0, sizeof st); ncnum = 0; steps_found = NAN;
    xn = ename[x];
    Lc(); Ls("Methode de Thevenin vue par "); Ls(xn); out(LK_TITLE);
    if (!thevenin(m, x, &eth, &rth)) return ST_STUCK;
    steps_th_rth = rth;
    line(LK_NOTE, " (figure 3 : generateur equivalent)");
    eth = fabsf(eth);
    Lc(); Ls("3) Generateur (Eth, Rth) + "); Ls(xn); out(LK_TITLE);
    if (g->cond_type == COND_U) {
        Lc(); Ls(" U = Eth x "); Ls(xn); Ls("/(Rth + "); Ls(xn); Lch(')'); out(LK_TEXT);
        Lc(); Ls(" => "); Ls(xn); Ls(" = U x Rth/(Eth - U)"); out(LK_TEXT);
        if (c < eth) {
            sols[ns++] = c * rth / (eth - c);
            Lc(); Ls("  = "); Ln(c); Ls(" x "); Ln(rth); Ls("/("); Ln(eth); Ls(" - "); Ln(c); Ls(") = "); Lu(sols[0], "Ohm"); out(LK_RESULT);
        } else { line(LK_RESULT, " Impossible : U doit rester < Eth"); return ST_NOSOL; }
    } else if (g->cond_type == COND_I) {
        Lc(); Ls(" I = Eth/(Rth + "); Ls(xn); Ls(") => "); Ls(xn); Ls(" = Eth/I - Rth"); out(LK_TEXT);
        if (c > 0 && eth / c > rth) {
            sols[ns++] = eth / c - rth;
            Lc(); Ls("  = "); Ln(eth); Ls("/"); Ln(c); Ls(" - "); Ln(rth); Ls(" = "); Lu(sols[0], "Ohm"); out(LK_RESULT);
        } else { Lc(); Ls(" Impossible : I max = Eth/Rth = "); Lu(rth > 0 ? eth / rth : 0, "A"); out(LK_RESULT); return ST_NOSOL; }
    } else {
        real pmax = rth > 0 ? eth * eth / (4.0f * rth) : 1e30f, d;
        Lc(); Ls(" P = "); Ls(xn); Ls(" x I^2 = "); Ls(xn); Ls(" x Eth^2/(Rth + "); Ls(xn); Ls(")^2"); out(LK_TEXT);
        Lc(); Ls(" soit P."); Ls(xn); Ls("^2 + (2P.Rth - Eth^2)."); Ls(xn); Ls(" + P.Rth^2 = 0"); out(LK_TEXT);
        {
            real bq = 2 * c * rth - eth * eth;
            Lc(); Ls("  "); Ln(c); Ls("."); Ls(xn); Ls("^2 "); Ls(bq < 0 ? "- " : "+ "); Ln(fabsf(bq)); Ls("."); Ls(xn);
            Ls(" + "); Ln(c * rth * rth); Ls(" = 0"); out(LK_TEXT);
        }
        d = eth * eth * (eth * eth - 4.0f * c * rth);
        Lc(); Ls(" Delta = Eth^2.(Eth^2 - 4P.Rth) = "); Ln(d); out(LK_TEXT);
        Lc(); Ls(" Pmax = Eth^2/(4.Rth) = "); Lu(pmax, "W"); Ls(" (pour "); Ls(xn); Ls(" = Rth)"); out(LK_NOTE);
        if (d < 0) { line(LK_RESULT, " Delta < 0 : P demandee > Pmax, impossible"); return ST_NOSOL; }
        sols[ns++] = (eth * eth - 2 * c * rth + sqrtf(d)) / (2 * c);
        if (d > 0) sols[ns++] = (eth * eth - 2 * c * rth - sqrtf(d)) / (2 * c);
        Lc(); Ls(" "); Ls(xn); Ls(" = (Eth^2 - 2P.Rth +/- rac(Delta))/(2P)"); out(LK_TEXT);
    }
    for (k = 0; k < ns; k++) { Lc(); Ls("=> "); Ls(xn); Ls(" = "); Lu(sols[k], "Ohm"); out(LK_RESULT); }
    steps_found = sols[0];
    {
        static net_t w;
        memcpy(&w, &m->net, sizeof w);
        w.e[x].v[0] = steps_found;
        Lc(); Ls("Verification (simulation) : ");
        Ls(g->cond_type == COND_U ? "U = " : g->cond_type == COND_I ? "I = " : "P = ");
        Lu(mna_quantity(&w, (uint8_t)g->cond_elem, g->cond_type), g->cond_type == COND_U ? "V" : g->cond_type == COND_I ? "A" : "W");
        out(LK_NOTE);
    }
    return ST_OK;
}

/* Méthode rapide : l'inconnue est dans une branche série entre deux
 * potentiels connus (diviseur de tension ou loi d'Ohm sur la maille). */
static void quick_method(const sgoal_t *g)
{
    uint8_t c, k, xi = 0xFF, ti = 0xFF, x = (uint8_t)g->unknown, n0 = (uint8_t)st.n;
    const comp_t *p = NULL;
    real dv, S = 0.0f, v = NAN, cv = fabsf(g->cond_val);
    if (etype(x) != EL_R || g->cond_type == COND_P) return;
    for (c = 0; c < ncomp && !p; c++) {
        if (!comp[c].ser || !comp[c].n) continue;
        for (k = 0; k < comp[c].n; k++) if (comp[c].ch[k] == x) { p = &comp[c]; xi = k; }
    }
    if (!p || !known[FV(p->x)] || !known[FV(p->y)]) return;
    for (k = 0; k < p->n; k++) {
        if (p->ch[k] == (uint8_t)g->cond_elem) ti = k;
        if (k != xi) { if (!zk(p->ch[k])) return; S += zv(p->ch[k]); }
    }
    if (ti == 0xFF) return;
    for (k = 0; k < p->n; k++) name_br(p->ch[k]);
    dv = fabsf(val[FV(p->x)] - val[FV(p->y)]);
    if (g->cond_type == COND_I) {
        line(LK_TITLE, "Methode rapide (Ohm sur la branche) :");
        Lc(); Ls(" I = "); Ldiffp_sym(p->x, p->y); Ls("/(");
        for (k = 0; k < p->n; k++) { if (k) Lch('+'); Lname(p->ch[k]); }
        Lch(')'); out(LK_TEXT);
        v = dv / cv - S;
        Lc(); Ls(" => "); Ls(ename[x]); Ls(" = "); Ldiffp_sym(p->x, p->y); Ls("/I - "); Ln(S); out(LK_TEXT);
        Lc(); Ls("  = "); Ln(dv); Ls("/"); Ln(cv); Ls(" - "); Ln(S); Ls(" = "); Lu(v, "Ohm"); out(LK_RESULT);
    } else {
        line(LK_TITLE, "Methode rapide (diviseur de tension) :");
        Lc(); Ls(" "); LU(p->ch[ti]); Ls(" = "); Ldiffp_sym(p->x, p->y); Ls(" x "); Lname(p->ch[ti]); Ls("/(");
        for (k = 0; k < p->n; k++) { if (k) Lch('+'); Lname(p->ch[k]); }
        Lch(')'); out(LK_TEXT);
        if (ti == xi) {
            v = cv * S / (dv - cv);
            Lc(); Ls(" => "); Ls(ename[x]); Ls(" = U x (somme des autres)/("); Ldiff_sym(p->x, p->y); Ls(" - U)"); out(LK_TEXT);
            Lc(); Ls("  = "); Ln(cv); Ls(" x "); Ln(S); Ls("/("); Ln(dv); Ls(" - "); Ln(cv); Ls(") = "); Lu(v, "Ohm"); out(LK_RESULT);
        } else {
            real rt = zv(p->ch[ti]);
            v = dv * rt / cv - S;
            Lc(); Ls(" => "); Ls(ename[x]); Ls(" = "); Ldiffp_sym(p->x, p->y); Ls(" x "); Lname(p->ch[ti]); Ls("/U - (autres)"); out(LK_TEXT);
            Lc(); Ls("  = "); Ln(dv); Ls(" x "); Ln(rt); Ls("/"); Ln(cv); Ls(" - "); Ln(S); Ls(" = "); Lu(v, "Ohm"); out(LK_RESULT);
        }
    }
    /* incohérent avec le détail : on retire */
    if (!(fabsf(v - steps_found) <= 1e-3f * fabsf(steps_found) + 1e-6f)) { st.n = n0; return; }
    /* place ces lignes en tête */
    {
        uint16_t off[16]; uint8_t kd[16], nq = (uint8_t)(st.n - n0), i;
        if (nq > 16) return;
        for (i = 0; i < nq; i++) { off[i] = st.off[n0 + i]; kd[i] = st.kind[n0 + i]; }
        memmove(st.off + nq, st.off, n0 * sizeof st.off[0]);
        memmove(st.kind + nq, st.kind, n0);
        for (i = 0; i < nq; i++) { st.off[i] = off[i]; st.kind[i] = kd[i]; }
    }
}

/* Réoriente les dipôles passifs dans le sens réel du courant (valeurs
 * positives, comme sur une copie), puis refait la rédaction. */
int steps_solve(const netmap_t *m, const sgoal_t *g)
{
    static netmap_t w;
    uint8_t e, flips = 0;
    int r;
    steps_th_valid = false;
    r = solve_signed(m, g);
    if (r == ST_STUCK && g->unknown >= 0) {
        if (g->cond_elem == g->unknown && m->net.e[g->unknown].type == EL_R) return thevenin_inverse(m, g);
        solve1(m, g);   /* rétablit l'état pour la résolution numérique */
        memset(&st, 0, sizeof st);
        return numeric_inverse();
    }
    if (r != ST_OK) return r;
    memcpy(&w, m, sizeof w);
    for (e = 0; e < w.net.ne; e++) {
        uint8_t t = w.net.e[e].type;
        bool neg = false;
        if (t != EL_R && t != EL_C && t != EL_L) continue;
        if (known[FI(e)] && val[FI(e)] < -1e-12f) neg = true;
        if (t == EL_C && known[FV(ea(e))] && known[FV(eb(e))] && val[FV(ea(e))] < val[FV(eb(e))]) neg = true;
        if (neg) { uint8_t tmp = w.net.e[e].a; w.net.e[e].a = w.net.e[e].b; w.net.e[e].b = tmp; flips++; }
    }
    if (flips) r = solve_signed(&w, g);
    if (r == ST_OK && g->unknown >= 0) quick_method(g);
    return r;
}

/* ------------------------------------------------------------------ */
/* Transitoire du premier ordre (RC ou RL), conditions initiales nulles  */
/* ------------------------------------------------------------------ */
int steps_transient(const netmap_t *m, uint8_t el)
{
    real eth, rth, tau;
    uint8_t e, t = m->net.e[el].type;
    const char *n;
    real v = m->net.e[el].v[0];
    net = &m->net; nn = net->nn; ne = net->ne;
    memset(&st, 0, sizeof st); ncnum = 0; steps_found = NAN; steps_th_valid = false;
    for (e = 0; e < ne; e++) {
        uint8_t te = etype(e);
        if (te == EL_GBF || te == EL_AOP) { line(LK_NOTE, "GBF / AOP : utilise la simulation"); return ST_UNSUPPORTED; }
        if ((te == EL_C || te == EL_L) && e != el) { line(LK_NOTE, "Un seul C ou L pour le calcul a la main"); line(LK_NOTE, "(2e ordre : utilise la simulation)"); return ST_UNSUPPORTED; }
    }
    n = ename[el];
    Lc(); Ls("Circuit "); Ls(t == EL_C ? "RC" : "RL"); Ls(" du 1er ordre, CI nulle"); out(LK_TITLE);
    Lc(); Ls("Thevenin vu par "); Ls(n); Ls(" :"); out(LK_NOTE);
    if (!thevenin(m, el, &eth, &rth)) return ST_STUCK;
    steps_th_rth = rth;
    line(LK_NOTE, " (figure 3 : generateur equivalent)");
    if (rth <= 0.0f) { line(LK_RESULT, "Rth = 0 : pas de regime transitoire"); return ST_OK; }
    line(LK_TITLE, "3) Constante de temps");
    if (t == EL_C) {
        tau = rth * v;
        Lc(); Ls(" tau = Rth x "); Ls(n); Ls(" = "); Ln(rth); Ls(" x "); Ln(v); Ls(" = "); Lu(tau, "s"); out(LK_RESULT);
        line(LK_TITLE, "4) Evolution (charge de 0 a Eth)");
        Lc(); Ls(" u(t) = Eth.(1 - e^(-t/tau))"); out(LK_TEXT);
        Lc(); Ls("  = "); Ln(eth); Ls(".(1 - e^(-t/"); Ln(tau); Ls("))"); out(LK_RESULT);
        Lc(); Ls(" i(t) = (Eth/Rth).e^(-t/tau), i(0+) = "); Lu(eth / rth, "A"); out(LK_TEXT);
        Lc(); Ls(" u(tau) = 63% Eth = "); Lu(0.632f * eth, "V"); out(LK_RESULT);
        Lc(); Ls(" 5 tau = "); Lu(5 * tau, "s"); Ls(" : u = 99% Eth = "); Lu(0.993f * eth, "V"); out(LK_RESULT);
        Lc(); Ls(" Regime etabli : u = "); Lu(eth, "V"); Ls(", i = 0"); out(LK_RESULT);
        line(LK_NOTE, "Si C part de U0 : u = Eth + (U0-Eth)e^(-t/tau)");
    } else {
        real in = eth / rth;
        tau = v / rth;
        Lc(); Ls(" tau = "); Ls(n); Ls("/Rth = "); Ln(v); Ls("/"); Ln(rth); Ls(" = "); Lu(tau, "s"); out(LK_RESULT);
        Lc(); Ls(" Norton : IN = Eth/Rth = "); Ln(eth); Ls("/"); Ln(rth); Ls(" = "); Lu(in, "A"); out(LK_RESULT);
        line(LK_TITLE, "4) Evolution (courant de 0 a IN)");
        Lc(); Ls(" i(t) = IN.(1 - e^(-t/tau))"); out(LK_TEXT);
        Lc(); Ls("  = "); Ln(in); Ls(".(1 - e^(-t/"); Ln(tau); Ls("))"); out(LK_RESULT);
        Lc(); Ls(" u(t) = Eth.e^(-t/tau), u(0+) = "); Lu(eth, "V"); out(LK_TEXT);
        Lc(); Ls(" i(tau) = 63% IN = "); Lu(0.632f * in, "A"); out(LK_RESULT);
        Lc(); Ls(" 5 tau = "); Lu(5 * tau, "s"); Ls(" : i = 99% IN"); out(LK_RESULT);
        Lc(); Ls(" Regime etabli : i = "); Lu(in, "A"); Ls(", u = 0"); out(LK_RESULT);
    }
    steps_found = tau;
    return ST_OK;
}

/* ------------------------------------------------------------------ */
/* Régime sinusoïdal : impédances complexes                             */
/* ------------------------------------------------------------------ */
typedef struct { real re, im; } cx;
static cx C2(real r, real i) { cx z; z.re = r; z.im = i; return z; }
static cx cadd(cx a, cx b) { return C2(a.re + b.re, a.im + b.im); }
static cx cdiv(cx a, cx b)
{
    real d = b.re * b.re + b.im * b.im;
    return C2((a.re * b.re + a.im * b.im) / d, (a.im * b.re - a.re * b.im) / d);
}
static real cmod(cx a) { return sqrtf(a.re * a.re + a.im * a.im); }
static real cargd(cx a) { return atan2f(a.im, a.re) * 57.2957795f; }

/* a + jb, en simplifiant les parties nulles */
static void Lz(cx z, const char *u)
{
    real ar = fabsf(z.re), ai = fabsf(z.im), big = ar > ai ? ar : ai;
    if (ai <= 1e-4f * big) { Lv(z.re); }
    else if (ar <= 1e-4f * big) { Ls(z.im < 0 ? "-j" : "j"); Lv(ai); }
    else { Lv(z.re); Ls(z.im < 0 ? " - j" : " + j"); Lv(ai); }
    if (u) Ls(u);
}
static void Lpol(const char *name, cx z, const char *u)
{
    char b[16];
    real a = cargd(z);
    if (fabsf(a) < 0.05f) a = 0.0f;
    Lc(); Ls("  |"); Ls(name); Ls("| = "); Lu(cmod(z), u);
    Ls(", arg = "); fmt_eng(a, b, NULL); Ls(b); Ls(" deg"); out(LK_RESULT);
}

static cx czv[NC];
static real acw;
static cx zleaf(uint8_t e)
{
    const elem_t *x = &net->e[e];
    if (x->type == EL_L) return C2(0.0f, acw * x->v[0]);
    if (x->type == EL_C) return C2(0.0f, -1.0f / (acw * x->v[0]));
    return C2(x->v[0], 0.0f);
}
static cx zbr(uint8_t br) { return br >= CBASE ? czv[br - CBASE] : zleaf(br); }

static void ac_mark(uint8_t c)
{
    uint8_t k;
    used[c] = 1;
    for (k = 0; k < comp[c].n; k++) if (comp[c].ch[k] >= CBASE) ac_mark((uint8_t)(comp[c].ch[k] - CBASE));
}

/* Gain (dB) et phase de la sonde à une seule fréquence, par la simulation */
static int ac_point(net_t *w, real f, uint8_t node, real *g, real *ph)
{
    static real mg[2], pp[2];
    ac_t a;
    memset(&a, 0, sizeof a);
    a.fmin = f; a.fmax = f * 1.0001f; a.npts = 2; a.probe = node; a.mag_db = mg; a.phase_deg = pp;
    if (mna_prepare(w) != MNA_OK || mna_ac(w, &a) != MNA_OK) return -1;
    *g = mg[0]; *ph = pp[0];
    return 0;
}

/* Recherche de la (des) fréquence(s) de coupure à -3 dB par balayage */
static uint8_t find_fc(net_t *w, real f0, uint8_t node, real *fc, real *gmax, uint8_t *kind)
{
    static real mg[121], pp[121];
    ac_t a;
    uint8_t i, n = 0;
    real gm = -1e30f, lo, hi;
    memset(&a, 0, sizeof a);
    a.fmin = f0 * 1e-3f; a.fmax = f0 * 1e3f; a.npts = 121; a.probe = node; a.mag_db = mg; a.phase_deg = pp;
    if (mna_prepare(w) != MNA_OK || mna_ac(w, &a) != MNA_OK) return 0;
    for (i = 0; i < 121; i++) if (mg[i] > gm) gm = mg[i];
    for (i = 1; i < 121 && n < 2; i++) {
        real t = gm - 3.0103f;
        if ((mg[i - 1] - t) * (mg[i] - t) < 0) {
            real fr = (t - mg[i - 1]) / (mg[i] - mg[i - 1]);
            fc[n++] = powf(10.0f, log10f(a.fmin) + 6.0f * ((real)(i - 1) + fr) / 120.0f);
        }
    }
    lo = mg[0]; hi = mg[120];
    *kind = n == 0 ? 0 : (n == 2 ? 3 : (lo > hi ? 1 : 2));   /* 1 bas, 2 haut, 3 bande */
    *gmax = gm;
    return n;
}

static int8_t ac_unknown = -1;

int steps_ac(const netmap_t *m, real f, uint8_t out_node, int8_t unknown, uint8_t ctype, real cval)
{
    static netmap_t w;
    uint8_t e, c, src = 0xFF, pa, pb, k, mid = 0xFF;
    int8_t top = -1;
    real amp;
    cx E, Zeq, I, H = C2(0, 0);
    bool have_h = false, canon = false;
    uint8_t r_el = 0xFF, x_el = 0xFF, out_el = 0xFF;

    net = &m->net; nn = net->nn; ne = net->ne;
    memset(&st, 0, sizeof st); ncnum = 0; steps_found = NAN; steps_th_valid = false;
    ac_unknown = unknown;
    for (e = 0; e < ne; e++) {
        if (etype(e) == EL_AOP) { line(LK_NOTE, "AOP : utilise la simulation (Bode)"); return ST_UNSUPPORTED; }
        if (etype(e) == EL_GBF) { if (src != 0xFF) { line(LK_NOTE, "Un seul GBF pour le calcul a la main"); return ST_UNSUPPORTED; } src = e; }
    }
    if (src == 0xFF) { line(LK_NOTE, "Il faut un GBF (source sinusoidale)"); return ST_UNSUPPORTED; }
    amp = net->e[src].v[0];
    acw = 2.0f * 3.14159265f * f;

    line(LK_TITLE, "Regime sinusoidal (complexes)");
    Lc(); Ls(" f = "); Lu(f, "Hz"); Ls(", w = 2.pi.f = "); Lu(acw, " rad/s"); out(LK_RESULT);
    Lc(); Ls(" E = "); Ls(ename[src]); Ls(" : amplitude "); Lu(amp, "V"); Ls(", phase 0"); out(LK_TEXT);
    if (unknown >= 0) { Lc(); Ls(" Inconnue : "); Ls(ename[unknown]); out(LK_NOTE); }

    /* réseau d'impédances : sources continues éteintes */
    memcpy(&w, m, sizeof w);
    for (e = 0; e < NN; e++) uf2[e] = e;
    for (e = 0; e < w.net.ne; e++)
        if (w.net.e[e].type == EL_V) { uint8_t x = f2(w.net.e[e].a), y = f2(w.net.e[e].b); if (x != y) uf2[x] = y; }
    for (e = 0; e < w.net.ne; e++) {
        elem_t *x = &w.net.e[e];
        x->a = f2(x->a); x->b = f2(x->b);
        if (x->type == EL_V || x->type == EL_I) x->type = 0;
    }
    pa = w.net.e[src].a; pb = w.net.e[src].b;
    net = &w.net; X = -1;
    ac_mode = true;
    build_comps();

    if (unknown < 0) {
        /* impédances des bobines et condensateurs */
        for (e = 0; e < ne; e++) {
            uint8_t t = etype(e);
            if (t != EL_L && t != EL_C) continue;
            Lc(); Lname(e); Ls(t == EL_L ? " = j.L.w = j x " : " = 1/(j.C.w) = -j/("); Lv(net->e[e].v[0]);
            Ls(t == EL_L ? " x " : " x "); Lv(acw); if (t == EL_C) Lch(')'); out(LK_TEXT);
            Lc(); Ls("  = "); Lz(zleaf(e), " Ohm"); out(LK_RESULT);
        }
        /* associations */
        for (c = 0; c < ncomp; c++) if (comp[c].n) {
            comp_t *p = &comp[c];
            cx z = C2(0, 0);
            if (p->ser) for (k = 0; k < p->n; k++) z = cadd(z, zbr(p->ch[k]));
            else {
                cx y = C2(0, 0);
                for (k = 0; k < p->n; k++) y = cadd(y, cdiv(C2(1, 0), zbr(p->ch[k])));
                z = cdiv(C2(1, 0), y);
            }
            czv[c] = z;
            if ((p->x == pa && p->y == pb) || (p->x == pb && p->y == pa)) top = (int8_t)c;
        }
        if (top < 0) {
            line(LK_NOTE, "Pas d'association simple vue du GBF :");
            line(LK_NOTE, "lois des noeuds en complexe (simulation)");
        } else {
            memset(used, 0, sizeof used);
            ac_mark((uint8_t)top);
            line(LK_TITLE, "Impedance vue du GBF");
            for (c = 0; c <= (uint8_t)top; c++) {
                comp_t *p = &comp[c];
                if (!used[c] || !p->n) continue;
                name_comp(c);
                for (k = 0; k < p->n; k++) name_br(p->ch[k]);
                Lc(); Lname((uint8_t)(CBASE + c)); Ls(" = ");
                if (p->ser) { for (k = 0; k < p->n; k++) { if (k) Ls(" + "); Lname(p->ch[k]); } Ls(" (serie)"); }
                else if (p->n == 2) { Lname(p->ch[0]); Ls("."); Lname(p->ch[1]); Ls("/("); Lname(p->ch[0]); Lch('+'); Lname(p->ch[1]); Lch(')'); }
                else { Ls("1/("); for (k = 0; k < p->n; k++) { if (k) Lch('+'); Ls("1/"); Lname(p->ch[k]); } Lch(')'); }
                out(LK_TEXT);
                Lc(); Ls("  = "); Lz(czv[c], " Ohm"); out(LK_RESULT);
            }
            Zeq = czv[top];
            Lpol("Zeq", Zeq, " Ohm");
            E = C2(amp, 0);
            I = cdiv(E, Zeq);
            line(LK_TITLE, "Courant debite");
            Lc(); Ls(" I = E/Zeq = "); Lz(I, " A"); out(LK_RESULT);
            Lpol("I", I, "A");
            Lc(); Ls("  Ieff = |I|/rac2 = "); Lu(cmod(I) * 0.70710678f, "A"); out(LK_TEXT);

            /* sortie : nœud intermédiaire de l'association série vue du GBF */
            if (comp[top].ser && f2(0) == pb) {
                comp_t *p = &comp[top];
                bool fwd = p->x == pa;
                for (k = 0; k + 1 < p->n; k++) if (p->mid[k] == f2(out_node)) mid = k;
                if (mid != 0xFF) {
                    cx num = C2(0, 0);
                    uint8_t from = fwd ? (uint8_t)(mid + 1) : 0, to = fwd ? p->n : (uint8_t)(mid + 1);
                    for (k = from; k < to; k++) num = cadd(num, zbr(p->ch[k]));
                    H = cdiv(num, Zeq);
                    have_h = true;
                    line(LK_TITLE, "Sortie : diviseur de tension");
                    Lc(); Ls(" "); LV(out_node); Ls(" = E x ");
                    if (to - from > 1) Lch('(');
                    for (k = from; k < to; k++) { if (k > from) Lch('+'); Lname(p->ch[k]); }
                    if (to - from > 1) Lch(')');
                    Ls("/"); Lname((uint8_t)(CBASE + top)); out(LK_TEXT);
                    Lc(); Ls(" H = "); LV(out_node); Ls("/E = "); Lz(H, NULL); out(LK_RESULT);
                    /* filtre canonique du 1er ordre : 2 éléments, une R et un L ou C */
                    if (p->n == 2 && p->ch[0] < CBASE && p->ch[1] < CBASE) {
                        uint8_t a0 = p->ch[0], a1 = p->ch[1];
                        if (etype(a0) == EL_R && (etype(a1) == EL_C || etype(a1) == EL_L)) { r_el = a0; x_el = a1; }
                        if (etype(a1) == EL_R && (etype(a0) == EL_C || etype(a0) == EL_L)) { r_el = a1; x_el = a0; }
                        out_el = p->ch[fwd ? 1 : 0];
                        canon = r_el != 0xFF;
                    }
                } else if (f2(out_node) == pa) { H = C2(1, 0); have_h = true; line(LK_TEXT, " La sortie est aux bornes du GBF : H = 1"); }
            }
        }
    }
    ac_mode = false;
    net = &m->net;

    {
        static net_t ww;
        real g, ph;
        memcpy(&ww, &m->net, sizeof ww);
        if (unknown < 0) {
            if (!have_h) {
                if (ac_point(&ww, f, out_node, &g, &ph) == 0) {
                    line(LK_TITLE, "Transfert (lois des noeuds, simulation)");
                    Lc(); Ls(" G = "); Lv(g); Ls(" dB, phase = "); Lv(ph); Ls(" deg"); out(LK_RESULT);
                }
            } else {
                real gm = 20.0f * log10f(cmod(H));
                Lpol("H", H, NULL);
                Lc(); Ls("  G = 20.log|H| = "); Lv(gm); Ls(" dB"); out(LK_RESULT);
                Lc(); Ls("  "); LV(out_node); Ls(" : amplitude "); Lu(cmod(H) * amp, "V"); Ls(", dephasage "); Lv(cargd(H)); Ls(" deg"); out(LK_RESULT);
                if (ac_point(&ww, f, out_node, &g, &ph) == 0) {
                    Lc(); Ls("Verification (simulation) : "); Lv(g); Ls(" dB, "); Lv(ph); Ls(" deg"); out(LK_NOTE);
                }
            }
            /* fréquence de coupure */
            {
                real fc[2], gmx;
                uint8_t kind, n = find_fc(&ww, f, out_node, fc, &gmx, &kind);
                static const char *const kn[] = { "", "passe-bas", "passe-haut", "passe-bande" };
                line(LK_TITLE, "Frequence de coupure (-3 dB)");
                if (canon) {
                    real R = net->e[r_el].v[0], V = net->e[x_el].v[0], fcc;
                    bool isc = etype(x_el) == EL_C;
                    bool low = isc ? (out_el == x_el) : (out_el == r_el);
                    fcc = isc ? 1.0f / (2.0f * 3.14159265f * R * V) : R / (2.0f * 3.14159265f * V);
                    Lc(); Ls(" Filtre "); Ls(isc ? "RC" : "RL"); Ls(" du 1er ordre "); Ls(low ? "passe-bas" : "passe-haut"); out(LK_TEXT);
                    Lc(); Ls(" fc = "); Ls(isc ? "1/(2.pi." : ""); Ls(ename[r_el]); Ls(isc ? "." : "/(2.pi."); Ls(ename[x_el]); Lch(')');
                    Ls(" = "); Lu(fcc, "Hz"); out(LK_RESULT);
                    Lc(); Ls(" H = 1/(1 "); Ls(low ? "+ j.f/fc)" : "- j.fc/f)"); out(LK_TEXT);
                } else if (n) {
                    Lc(); Ls(" Filtre "); Ls(kn[kind]); Ls(", Gmax = "); Lv(gmx); Ls(" dB"); out(LK_TEXT);
                    for (k = 0; k < n; k++) { Lc(); Ls(" fc = "); Lu(fc[k], "Hz"); Ls(" (G = Gmax - 3 dB)"); out(LK_RESULT); }
                    line(LK_NOTE, " (trouvee par balayage en frequence)");
                } else line(LK_TEXT, " Pas de coupure a -3 dB autour de f");
            }
        } else {
            /* inconnue : condition sur fc ou sur le gain à f */
            uint8_t t = etype((uint8_t)unknown);
            real lo = t == EL_C ? -14.0f : (t == EL_L ? -9.0f : -1.0f), hi = t == EL_C ? 0.0f : (t == EL_L ? 3.0f : 8.0f);
            real target, gmx = 0.0f, ftest = f, v = NAN;
            uint8_t i, kind;
            if (ctype == 1) {
                real fcs[2];
                line(LK_TITLE, "Condition : frequence de coupure");
                Lc(); Ls(" fc = "); Lu(cval, "Hz"); Ls(" : G(fc) = Gmax - 3 dB"); out(LK_TEXT);
                find_fc(&ww, cval, out_node, fcs, &gmx, &kind);
                target = gmx - 3.0103f; ftest = cval;
                Lc(); Ls(" Gmax = "); Lv(gmx); Ls(" dB, donc G(fc) = "); Lv(target); Ls(" dB"); out(LK_TEXT);
            } else {
                line(LK_TITLE, "Condition : gain a la frequence f");
                Lc(); Ls(" G("); Lu(f, "Hz"); Ls(") = "); Lv(cval); Ls(" dB"); out(LK_TEXT);
                target = cval;
            }
            /* filtre canonique : formule directe pour fc */
            {
                /* repère RC/RL à deux éléments vu du GBF */
                uint8_t nr = 0, nx = 0, rr = 0xFF, xx = 0xFF;
                for (e = 0; e < ne; e++) {
                    uint8_t te = etype(e);
                    if (te == EL_R) { nr++; rr = e; }
                    if (te == EL_C || te == EL_L) { nx++; xx = e; }
                }
                if (ctype == 1 && nr == 1 && nx == 1) {
                    real R = net->e[rr].v[0], V = net->e[xx].v[0], tw = 2.0f * 3.14159265f * cval;
                    bool isc = etype(xx) == EL_C;
                    line(LK_TITLE, "Methode rapide (1er ordre)");
                    Lc(); Ls(isc ? " fc = 1/(2.pi.R.C)" : " fc = R/(2.pi.L)"); out(LK_TEXT);
                    if ((uint8_t)unknown == xx) {
                        v = isc ? 1.0f / (tw * R) : R / tw;
                        Lc(); Ls(" => "); Ls(ename[xx]); Ls(isc ? " = 1/(2.pi.fc." : " = "); Ls(isc ? ename[rr] : ename[rr]);
                        Ls(isc ? ")" : "/(2.pi.fc)"); Ls(" = "); Lu(v, isc ? "F" : "H"); out(LK_RESULT);
                    } else {
                        v = isc ? 1.0f / (tw * V) : tw * V;
                        Lc(); Ls(" => "); Ls(ename[rr]); Ls(isc ? " = 1/(2.pi.fc." : " = 2.pi.fc."); Ls(ename[xx]);
                        if (isc) Lch(')');
                        Ls(" = "); Lu(v, "Ohm"); out(LK_RESULT);
                    }
                }
            }
            if (!(v == v)) {
                /* recherche numérique (dichotomie en échelle log) */
                real flo, fhi, g, ph;
                line(LK_NOTE, " Resolution numerique de G = cible :");
                ww.e[unknown].v[0] = powf(10.0f, lo); ac_point(&ww, ftest, out_node, &flo, &ph); flo -= target;
                ww.e[unknown].v[0] = powf(10.0f, hi); ac_point(&ww, ftest, out_node, &fhi, &ph); fhi -= target;
                if ((flo > 0) == (fhi > 0)) { line(LK_RESULT, " Aucune valeur ne donne cette condition"); return ST_NOSOL; }
                for (i = 0; i < 40; i++) {
                    real md = 0.5f * (lo + hi);
                    ww.e[unknown].v[0] = powf(10.0f, md);
                    ac_point(&ww, ftest, out_node, &g, &ph);
                    if ((g - target > 0) == (flo > 0)) { lo = md; flo = g - target; } else hi = md;
                }
                v = powf(10.0f, 0.5f * (lo + hi));
                Lc(); Ls(" => "); Ls(ename[unknown]); Ls(" = "); Lu(v, t == EL_C ? "F" : (t == EL_L ? "H" : "Ohm")); out(LK_RESULT);
            }
            steps_found = v;
            {
                real g, ph;
                ww.e[unknown].v[0] = v;
                if (ac_point(&ww, ftest, out_node, &g, &ph) == 0) {
                    Lc(); Ls("Verification : G("); Lu(ftest, "Hz"); Ls(") = "); Lv(g); Ls(" dB"); out(LK_NOTE);
                }
            }
        }
    }
    return ST_OK;
}
