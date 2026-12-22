/* circuit.c - schéma sur grille -> netlist MNA */
#include <string.h>
#include <math.h>
#include "circuit.h"

const char *const part_name[P_COUNT] = {
    "", "Resistance", "Condensateur", "Bobine", "Source tension", "GBF",
    "Source courant", "AOP", "Fil", "Masse"
};

uint8_t part_terms(const part_t *p, int8_t *tx, int8_t *ty)
{
    switch (p->type) {
    case P_GND:
        tx[0] = p->x1; ty[0] = p->y1;
        return 1;
    case P_AOP:
        tx[0] = p->x1;     ty[0] = p->y1;       /* e- */
        tx[1] = p->x1;     ty[1] = p->y1 + 2;   /* e+ */
        tx[2] = p->x1 + 3; ty[2] = p->y1 + 1;   /* sortie */
        return 3;
    default:
        tx[0] = p->x1; ty[0] = p->y1;
        tx[1] = p->x2; ty[1] = p->y2;
        return 2;
    }
}

void part_defaults(part_t *p)
{
    memset(p->p, 0, sizeof p->p);
    switch (p->type) {
    case P_R:   p->p[0] = 1000.0f; break;
    case P_C:   p->p[0] = 100e-9f; break;
    case P_L:   p->p[0] = 10e-3f;  break;
    case P_V:   p->p[0] = 5.0f;    break;
    case P_GBF: p->p[0] = 1.0f; p->p[1] = 1000.0f; p->p[2] = 0.0f; p->p[3] = WAVE_SIN; break;
    case P_I:   p->p[0] = 1e-3f;   break;
    }
}

static int8_t sgn(int v) { return (int8_t)((v > 0) - (v < 0)); }

int circuit_find(const circuit_t *c, int8_t x, int8_t y)
{
    int k;
    /* parcours à l'envers : le dernier posé est au-dessus */
    for (k = c->nparts - 1; k >= 0; k--) {
        const part_t *p = &c->part[k];
        if (p->type == P_AOP) {
            if (x >= p->x1 && x <= p->x1 + 3 && y >= p->y1 && y <= p->y1 + 2) return k;
        } else if (p->type == P_GND) {
            if (x == p->x1 && y == p->y1) return k;
        } else {
            int8_t minx = p->x1 < p->x2 ? p->x1 : p->x2, maxx = p->x1 ^ p->x2 ^ minx;
            int8_t miny = p->y1 < p->y2 ? p->y1 : p->y2, maxy = p->y1 ^ p->y2 ^ miny;
            if (x >= minx && x <= maxx && y >= miny && y <= maxy) return k;
        }
    }
    return -1;
}

/* --- union-find sur les points de grille ---------------------------- */
static uint16_t uf[GRID_W * GRID_H];

static uint16_t uf_find(uint16_t a)
{
    while (uf[a] != a) { uf[a] = uf[uf[a]]; a = uf[a]; }
    return a;
}
static void uf_union(uint16_t a, uint16_t b) { a = uf_find(a); b = uf_find(b); if (a != b) uf[a] = b; }

#define PT(x, y) ((uint16_t)((y) * GRID_W + (x)))

int circuit_build(const circuit_t *c, netmap_t *m)
{
    static uint8_t used[GRID_W * GRID_H];
    static uint8_t rootnode[GRID_W * GRID_H];
    uint16_t i, gnd_root = 0xFFFF;
    uint8_t k, nn = 0;
    int8_t tx[3], ty[3];
    net_t *net = &m->net;

    memset(net, 0, sizeof *net);
    memset(used, 0, sizeof used);
    memset(m->node_of, 0xFF, sizeof m->node_of);
    for (i = 0; i < GRID_W * GRID_H; i++) uf[i] = i;

    /* 1. Les fils relient tous les points qu'ils traversent */
    for (k = 0; k < c->nparts; k++) {
        const part_t *p = &c->part[k];
        if (p->type == P_WIRE) {
            int8_t x = p->x1, y = p->y1, dx = sgn(p->x2 - p->x1), dy = sgn(p->y2 - p->y1);
            used[PT(x, y)] = 1;
            while (x != p->x2 || y != p->y2) {
                uint16_t a = PT(x, y);
                x += dx; y += dy;
                uf_union(a, PT(x, y));
                used[PT(x, y)] = 1;
            }
        } else {
            uint8_t nt = part_terms(p, tx, ty);
            for (i = 0; i < nt; i++) used[PT(tx[i], ty[i])] = 1;
        }
    }
    /* 2. Masse */
    for (k = 0; k < c->nparts; k++)
        if (c->part[k].type == P_GND) {
            uint16_t r = uf_find(PT(c->part[k].x1, c->part[k].y1));
            if (gnd_root == 0xFFFF) gnd_root = r; else uf_union(r, gnd_root);
        }
    if (gnd_root == 0xFFFF) return CIR_ERR_NOGND;
    gnd_root = uf_find(gnd_root);

    /* 3. Numérotation des nœuds */
    memset(rootnode, 0xFF, sizeof rootnode);
    rootnode[gnd_root] = 0;
    for (i = 0; i < GRID_W * GRID_H; i++) {
        uint16_t r;
        if (!used[i]) continue;
        r = uf_find(i);
        if (rootnode[r] == 0xFF) {
            if (nn >= MNA_MAXN) return CIR_ERR_SIZE;
            rootnode[r] = ++nn;
        }
        m->node_of[i / GRID_W][i % GRID_W] = rootnode[r];
    }

    /* 4. Éléments */
    for (k = 0; k < c->nparts; k++) {
        const part_t *p = &c->part[k];
        elem_t *e;
        m->elem_of[k] = -1;
        if (p->type == P_WIRE || p->type == P_GND) continue;
        if (net->ne >= MNA_MAXE) return CIR_ERR_SIZE;
        part_terms(p, tx, ty);
        e = &net->e[net->ne];
        e->type = p->type;
        memcpy(e->v, p->p, sizeof e->v);
        if (p->type == P_AOP) {
            e->b = m->node_of[ty[0]][tx[0]];   /* e- */
            e->a = m->node_of[ty[1]][tx[1]];   /* e+ */
            e->c = m->node_of[ty[2]][tx[2]];
        } else {
            e->a = m->node_of[ty[0]][tx[0]];
            e->b = m->node_of[ty[1]][tx[1]];
        }
        m->elem_of[k] = (int8_t)net->ne++;
    }
    if (net->ne == 0) return CIR_ERR_EMPTY;
    net->nn = nn;
    if (mna_prepare(net) != MNA_OK) return CIR_ERR_SIZE;
    return CIR_OK;
}

/* --- Formatage ingénieur sans printf flottant ------------------------- */

static char *put_uint(char *s, unsigned v)
{
    char tmp[8];
    int n = 0;
    do { tmp[n++] = (char)('0' + v % 10); v /= 10; } while (v);
    while (n) *s++ = tmp[--n];
    return s;
}

void fmt_eng(real v, char *buf, const char *unit)
{
    static const char pre[] = "pnum kMG";   /* 1e-12 .. 1e9, ' ' = rien */
    int e3 = 4;                             /* indice de ' ' */
    char *s = buf;
    real a;
    unsigned ip, dec, nd;

    if (v < 0) { *s++ = '-'; v = -v; }
    if (v != v) { strcpy(s, "?"); return; }
    if (v < 1e-13f) { *s++ = '0'; goto unit; }
    a = v;
    while (a >= 1000.0f && e3 < 7) { a *= 0.001f; e3++; }
    while (a < 1.0f && e3 > 0) { a *= 1000.0f; e3--; }
    /* 3 chiffres significatifs (l'arrondi peut faire passer 9.996 à 10.0) */
    for (;;) {
        unsigned sc, r;
        nd = a >= 100.0f ? 0 : (a >= 10.0f ? 1 : 2);
        sc = nd == 0 ? 1 : (nd == 1 ? 10 : 100);
        r = (unsigned)(a * (real)sc + 0.5f);
        if (r < 1000 || e3 == 7) { ip = r / sc; dec = r % sc; break; }
        a = (real)r / (real)sc;
        if (a >= 1000.0f) { a *= 0.001f; e3++; }
    }
    s = put_uint(s, ip);
    if (dec) {
        *s++ = '.';
        if (nd == 2) {
            *s++ = (char)('0' + dec / 10);
            if (dec % 10) *s++ = (char)('0' + dec % 10);
        } else {
            *s++ = (char)('0' + dec);
        }
    }
    if (pre[e3] != ' ') *s++ = pre[e3];
unit:
    while (unit && *unit) *s++ = *unit++;
    *s = 0;
}
