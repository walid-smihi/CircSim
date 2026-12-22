/* app.c - interface du simulateur (éditeur de schéma, résultats, courbes)
 * Portable : n'utilise que graphx (réel sur calculatrice, simulé sur PC) et platform.h
 */
#include <string.h>
#include <math.h>
#include <graphx.h>
#include "app.h"
#include "circuit.h"
#include "platform.h"
#include "steps.h"

/* ------------------------------------------------------------------ */
/* Palette                                                             */
/* ------------------------------------------------------------------ */
enum {
    C_BG = 0, C_FG, C_GRID, C_RED, C_BLUE, C_GREEN, C_LIGHT, C_BAR, C_CURSOR,
    C_ORANGE, C_WHITE, C_GHOST, C_SEL, C_PURPLE, C_TRANSP = 255
};
static const uint16_t palette[] = {
    gfx_RGBTo1555(255, 255, 255), /* fond               */
    gfx_RGBTo1555(20, 20, 30),    /* traits             */
    gfx_RGBTo1555(200, 200, 210), /* points de grille   */
    gfx_RGBTo1555(220, 30, 40),   /* sonde 1            */
    gfx_RGBTo1555(30, 80, 220),   /* sonde 2            */
    gfx_RGBTo1555(20, 150, 60),   /* sonde 3            */
    gfx_RGBTo1555(235, 235, 240), /* fonds clairs       */
    gfx_RGBTo1555(40, 50, 70),    /* barres             */
    gfx_RGBTo1555(240, 120, 0),   /* curseur            */
    gfx_RGBTo1555(200, 110, 0),   /* valeurs            */
    gfx_RGBTo1555(255, 255, 255), /* texte des barres   */
    gfx_RGBTo1555(150, 150, 160), /* fantôme            */
    gfx_RGBTo1555(255, 230, 170), /* surbrillance       */
    gfx_RGBTo1555(140, 40, 170),  /* lettres des noeuds */
};
static const uint8_t probe_col[MAX_PROBES] = { C_RED, C_BLUE, C_GREEN };

/* ------------------------------------------------------------------ */
/* État                                                                */
/* ------------------------------------------------------------------ */
enum { M_EDIT, M_PLACE, M_WIRE, M_DC, M_TRAN, M_BODE, M_STEPS };

#define TR_NPTS  286     /* un point par pixel de la zone de tracé */
#define AC_NPTS  144     /* un point tous les deux pixels          */

#define SAVE_MAGIC 0x43530005UL

/* Inconnue / condition : p[1] = inconnue (1/0), p[2] = valeur de la condition, p[3] = type */
#define HAS_COND(p) ((p)->type != P_GBF && (p)->type <= P_I)

static struct {
    uint32_t  magic;
    circuit_t cir;
    real      tstop, fmin, fmax;
    uint8_t   zero_ic;
} doc;

static uint8_t mode;
static int8_t  cx = 4, cy = 4;          /* curseur (grille)            */
static part_t  ghost;                    /* composant en cours de pose  */
static int8_t  wx, wy;                   /* origine du fil en cours     */
static const char *msg;                  /* message d'état temporaire   */

static netmap_t nm;
static real     dcx[MNA_MAXN];
static real     tr_out[TR_NPTS * MAX_PROBES];
static real     ac_mag[AC_NPTS], ac_ph[AC_NPTS];
static uint8_t  tr_nprobe;
static uint8_t  last_plot;               /* M_TRAN / M_BODE / 0         */
static int16_t  pcur;                    /* curseur de courbe           */
static bool     steps_schem;             /* vue schéma pendant les étapes */
static uint8_t  steps_fig;               /* 0 : texte, 1..3 : figures de Thévenin */
static int8_t   steps_unk_part = -1;     /* composant inconnu (pour appliquer) */
static uint16_t srow, nrows;
#define MAXROWS 420
static uint16_t rline[MAXROWS];
static uint8_t  rstart[MAXROWS], rlen[MAXROWS];

/* ------------------------------------------------------------------ */
/* Petits outils de dessin                                             */
/* ------------------------------------------------------------------ */
/* Vue : pas de grille (zoom) et origine (défilement) */
static const uint8_t zlev[4] = { 8, 12, 16, 24 };
static uint8_t zi = 2, zs = 16;
static int8_t  vx, vy;
#define SX(x) (8 + ((int)(x) - vx) * (int)zs)
#define SY(y) (22 + ((int)(y) - vy) * (int)zs)
#define SC(v) ((int)(v) * (int)zs / 16)          /* longueur mise à l'échelle */
#define VIEW_W ((312) / zs + 1)
#define VIEW_H ((190) / zs + 1)
static void view_follow(void);

static void text(const char *s, int x, int y, uint8_t col)
{
    gfx_SetTextFGColor(col);
    gfx_PrintStringXY(s, x, y);
}

static void text_center(const char *s, int x, int y, uint8_t col)
{
    text(s, x - (int)gfx_GetStringWidth(s) / 2, y, col);
}

/* Repère local : point = centre + a.u + b.v, avec v = u tourné de 90° */
static int lcx, lcy, lux, luy;
static void lline(int a1, int b1, int a2, int b2)
{
    gfx_Line(lcx + SC(a1 * lux - b1 * luy), lcy + SC(a1 * luy + b1 * lux),
             lcx + SC(a2 * lux - b2 * luy), lcy + SC(a2 * luy + b2 * lux));
}

/* Petites tables trigonométriques (pas de sinf dans la boucle de dessin) */
static const int8_t cos6[7] = { 6, 5, 3, 0, -3, -5, -6 };   /* 6 cos(k.30°) */
static const int8_t sin6[7] = { 0, 3, 5, 6, 5, 3, 0 };

static const char *lbl_ovr;   /* étiquette imposée (figures) */

/* Nom affiché du composant k (R1, C2, E1...) : numérotation par type */
static void part_label(uint8_t k, char *out)
{
    static const char pre[] = { '?', 'R', 'C', 'L', 'E', 'G', 'J', 'A' };
    uint8_t i, cnt = 0, t = doc.cir.part[k].type;
    if (doc.cir.part[k].name[0]) { memcpy(out, doc.cir.part[k].name, 5); out[5] = 0; return; }
    for (i = 0; i <= k; i++) if (doc.cir.part[i].type == t) cnt++;
    out[0] = pre[t < 8 ? t : 0];
    if (cnt >= 10) { out[1] = (char)('0' + cnt / 10); out[2] = (char)('0' + cnt % 10); out[3] = 0; }
    else { out[1] = (char)('0' + cnt); out[2] = 0; }
}

static void draw_value_label(const part_t *p, uint8_t k, int x1, int y1, int x2, int y2, uint8_t col)
{
    char buf[32], b2[16];
    static const char *const unit[] = { "", "", "F", "H", "V", "", "A", "" };
    static const char *const cu[] = { "", "U=", "I=", "P=" };
    static const char *const cuu[] = { "", "V", "A", "W" };
    if (p->type > P_AOP || zs < 12) return;
    if (lbl_ovr) {
        if (y1 == y2) text_center(lbl_ovr, (x1 + x2) / 2, y1 - SC(8) - 9, col);
        else          text(lbl_ovr, x1 + SC(8) + 2, (y1 + y2) / 2 - 8, col);
        return;
    }
    part_label(k, buf);
    if (p->type == P_AOP) { text(buf, x1 + SC(16), y1 + SC(12), col); return; }
    if (zs < 16) {   /* zoom arrière : les noms seulement */
        if (y1 == y2) text_center(buf, (x1 + x2) / 2, y1 - SC(8) - 9, col);
        else          text(buf, x1 + SC(8) + 2, (y1 + y2) / 2 - 4, col);
        return;
    }
    strcat(buf, " ");
    if (p->type == P_GBF) {
        fmt_eng(p->p[0], b2, "V "); strcat(buf, b2);
        fmt_eng(p->p[1], b2, "Hz"); strcat(buf, b2);
    } else if (p->p[1] != 0.0f) {
        strcat(buf, "= ?");
    } else {
        fmt_eng(p->p[0], b2, unit[p->type]); strcat(buf, b2);
    }
    if (y1 == y2) text_center(buf, (x1 + x2) / 2, y1 - SC(8) - 9, col);
    else          text(buf, x1 + SC(8) + 2, (y1 + y2) / 2 - 8, col);
    if (HAS_COND(p) && (uint8_t)p->p[3]) {
        uint8_t c = (uint8_t)p->p[3] & 3;
        strcpy(buf, cu[c]); fmt_eng(p->p[2], b2, cuu[c]); strcat(buf, b2);
        if (y1 == y2) text_center(buf, (x1 + x2) / 2, y1 + SC(8) + 1, C_GREEN);
        else          text(buf, x1 + SC(8) + 2, (y1 + y2) / 2 + 2, C_GREEN);
    }
}

static void draw_part(const part_t *p, uint8_t idx, uint8_t col, bool label)
{
    int x1 = SX(p->x1), y1 = SY(p->y1);
    gfx_SetColor(col);

    if (p->type == P_WIRE) {
        gfx_Line(x1, y1, SX(p->x2), SY(p->y2));
        return;
    }
    if (p->type == P_GND) {
        gfx_VertLine(x1, y1, SC(7));
        gfx_HorizLine(x1 - SC(7), y1 + SC(7), SC(15));
        gfx_HorizLine(x1 - SC(4), y1 + SC(10), SC(9));
        gfx_HorizLine(x1 - SC(1), y1 + SC(13), SC(3) + 1);
        return;
    }
    if (p->type == P_AOP) {
        gfx_HorizLine(x1, y1, SC(9));                     /* e- */
        gfx_HorizLine(x1, y1 + SC(32), SC(9));            /* e+ */
        gfx_HorizLine(x1 + SC(40), y1 + SC(16), SC(9));   /* sortie */
        gfx_Line(x1 + SC(8), y1 - SC(7), x1 + SC(8), y1 + SC(39));
        gfx_Line(x1 + SC(8), y1 - SC(7), x1 + SC(40), y1 + SC(16));
        gfx_Line(x1 + SC(8), y1 + SC(39), x1 + SC(40), y1 + SC(16));
        gfx_HorizLine(x1 + SC(11), y1, SC(5));            /* - */
        gfx_HorizLine(x1 + SC(11), y1 + SC(32), SC(5));   /* + */
        gfx_VertLine(x1 + SC(13), y1 + SC(30), SC(5));
        if (label) draw_value_label(p, idx, x1, y1, x1, y1, C_ORANGE);
        return;
    }

    /* Dipôles : 32 px entre bornes */
    {
        int x2 = SX(p->x2), y2 = SY(p->y2), hl = 8, k;
        lux = (x2 > x1) - (x2 < x1);
        luy = (y2 > y1) - (y2 < y1);
        lcx = (x1 + x2) / 2;
        lcy = (y1 + y2) / 2;
        switch (p->type) {
        case P_C: hl = 3; break;
        case P_L: hl = 9; break;
        case P_V: case P_GBF: case P_I: hl = 8; break;
        }
        lline(-16, 0, -hl, 0);
        lline(hl, 0, 16, 0);
        switch (p->type) {
        case P_R:
            lline(-8, -4, 8, -4); lline(8, -4, 8, 4);
            lline(8, 4, -8, 4);   lline(-8, 4, -8, -4);
            break;
        case P_C:
            lline(-3, -7, -3, 7); lline(3, -7, 3, 7);
            lline(-2, -7, -2, 7); lline(2, -7, 2, 7);
            break;
        case P_L:   /* trois demi-cercles de rayon 3 */
            for (k = -1; k <= 1; k++) {
                int i, ac = k * 6;
                for (i = 0; i < 6; i++)
                    lline(ac - cos6[i] / 2, -sin6[i] / 2, ac - cos6[i + 1] / 2, -sin6[i + 1] / 2);
            }
            break;
        default: {  /* sources : cercle */
            gfx_Circle(lcx, lcy, SC(8));
            if (p->type == P_V) {        /* + côté borne 1 */
                lline(-5, -6, -5, -2); lline(-7, -4, -3, -4);
                lline(3, -4, 7, -4);
            } else if (p->type == P_GBF) {
                static const int8_t sb[7] = { 0, -3, -3, 0, 3, 3, 0 };
                for (k = 0; k < 6; k++) lline(-6 + 2 * k, sb[k], -4 + 2 * k, sb[k + 1]);
            } else {                     /* courant : flèche vers la borne 2 */
                lline(-5, 0, 5, 0); lline(5, 0, 2, -3); lline(5, 0, 2, 3);
            }
        }
        }
        if (label) draw_value_label(p, idx, x1, y1, x2, y2, C_ORANGE);
    }
}

/* Points de jonction : un point où se rejoignent au moins trois branches */
static void draw_junctions(void)
{
    static uint8_t cnt[GRID_H][GRID_W];
    uint8_t k, i;
    int8_t tx[3], ty[3];
    memset(cnt, 0, sizeof cnt);
    for (k = 0; k < doc.cir.nparts; k++) {
        const part_t *p = &doc.cir.part[k];
        if (p->type == P_WIRE) {
            int8_t x = p->x1, y = p->y1;
            int8_t dx = (int8_t)((p->x2 > x) - (p->x2 < x)), dy = (int8_t)((p->y2 > y) - (p->y2 < y));
            cnt[y][x]++; cnt[p->y2][p->x2]++;
            for (x += dx, y += dy; x != p->x2 || y != p->y2; x += dx, y += dy) cnt[y][x] += 2;
        } else {
            uint8_t n = part_terms(p, tx, ty);
            for (i = 0; i < n; i++) cnt[ty[i]][tx[i]]++;
        }
    }
    gfx_SetColor(C_FG);
    for (i = 0; i < GRID_H; i++) {
        uint8_t j;
        for (j = 0; j < GRID_W; j++) if (cnt[i][j] >= 3) gfx_FillCircle(SX(j), SY(i), zs >= 16 ? 2 : 1);
    }
}

/* ------------------------------------------------------------------ */
/* Barres du haut et du bas                                            */
/* ------------------------------------------------------------------ */
static void top_bar(const char *title, const char *right)
{
    gfx_SetColor(C_BAR);
    gfx_FillRectangle(0, 0, 320, 13);
    text(title, 3, 3, C_WHITE);
    if (right) text(right, 317 - (int)gfx_GetStringWidth(right), 3, C_WHITE);
}

static void fkeys(const char *a, const char *b, const char *c, const char *d, const char *e)
{
    const char *l[5];
    uint8_t i;
    l[0] = a; l[1] = b; l[2] = c; l[3] = d; l[4] = e;
    gfx_SetColor(C_BAR);
    gfx_FillRectangle(0, 228, 320, 12);
    for (i = 0; i < 5; i++) {
        if (i) { gfx_SetColor(C_GRID); gfx_VertLine(i * 64, 229, 10); }
        if (l[i]) text_center(l[i], i * 64 + 32, 230, C_WHITE);
    }
}

static void status(const char *s, uint8_t col)
{
    gfx_SetColor(C_LIGHT);
    gfx_FillRectangle(0, 214, 320, 14);
    gfx_SetColor(C_GRID);
    gfx_HorizLine(0, 214, 320);
    if (s) text(s, 3, 218, col);
}

/* ------------------------------------------------------------------ */
/* Boîtes de dialogue                                                  */
/* ------------------------------------------------------------------ */
static void box(int x, int y, int w, int h, const char *title)
{
    gfx_SetColor(C_FG);
    gfx_FillRectangle(x + 3, y + 3, w, h);         /* ombre */
    gfx_SetColor(C_BG);
    gfx_FillRectangle(x, y, w, h);
    gfx_SetColor(C_BAR);
    gfx_FillRectangle(x, y, w, 13);
    gfx_Rectangle(x, y, w, h);
    text(title, x + 4, y + 3, C_WHITE);
}

/* Attend une touche : implémentée dans main_*.c */
extern uint8_t plat_wait_key(void);
extern void    plat_swap(void);

/* Menu numéroté ; retourne 1..n ou 0 si annulé */
static uint8_t menu(const char *title, const char *const *items, uint8_t n)
{
    uint8_t sel = 0;
    for (;;) {
        uint8_t i, k;
        int h = 18 + n * 13, y0 = 120 - h / 2;
        app_draw();
        box(55, y0, 210, h, title);
        for (i = 0; i < n; i++) {
            char num[3] = { (char)('1' + i), ':', 0 };
            if (i == sel) { gfx_SetColor(C_SEL); gfx_FillRectangle(57, y0 + 15 + i * 13, 206, 12); }
            text(num, 63, y0 + 17 + i * 13, C_BLUE);
            text(items[i], 81, y0 + 17 + i * 13, C_FG);
        }
        plat_swap();
        k = plat_wait_key();
        if (k == K_CLEAR) return 0;
        if (k == K_UP) sel = (uint8_t)(sel ? sel - 1 : n - 1);
        if (k == K_DOWN) sel = (uint8_t)((sel + 1) % n);
        if (k == K_ENTER) return (uint8_t)(sel + 1);
        if (k >= K_1 && k < K_1 + n) return (uint8_t)(k - K_1 + 1);
    }
}

/* --- Saisie de valeurs ------------------------------------------------ */
enum { F_NUM, F_WAVE, F_BOOL, F_COND, F_TEXT, F_ACT };
typedef struct {
    const char *label;
    uint8_t     kind;
    const char *unit;
    real       *val;
    bool        positive;     /* valeur strictement positive exigée */
    char       *txt;          /* F_TEXT : nom (5 caractères max) */
} field_t;

/* Lettres du mode alpha, comme sur la calculatrice */
static const struct { uint8_t k; char c; } amap[] = {
    { K_MATH, 'A' }, { K_APPS, 'B' }, { K_PRGM, 'C' }, { K_RECIP, 'D' }, { K_SIN, 'E' }, { K_COS, 'F' },
    { K_TAN, 'G' }, { K_POW, 'H' }, { K_SQR, 'I' }, { K_COMMA, 'J' }, { K_LPAR, 'K' }, { K_RPAR, 'L' },
    { K_DIV, 'M' }, { K_LOG, 'N' }, { K_7, 'O' }, { K_8, 'P' }, { K_9, 'Q' }, { K_MUL, 'R' }, { K_LN, 'S' },
    { K_4, 'T' }, { K_5, 'U' }, { K_6, 'V' }, { K_SUB, 'W' }, { K_STO, 'X' }, { K_1, 'Y' }, { K_2, 'Z' },
};
static uint8_t tmode;   /* 0 : MAJ, 1 : min, 2 : chiffres */

static const char prefixes[] = "pnum kMG";

static real parse_num(const char *s)
{
    real v = 0.0f, f = 0.1f;
    bool neg = false, dec = false;
    if (*s == '-') { neg = true; s++; }
    for (; *s; s++) {
        if (*s == '.') { dec = true; continue; }
        if (!dec) v = v * 10.0f + (real)(*s - '0');
        else { v += f * (real)(*s - '0'); f *= 0.1f; }
    }
    return neg ? -v : v;
}

static real pow1000(int8_t e)
{
    real r = 1.0f;
    while (e > 0) { r *= 1000.0f; e--; }
    while (e < 0) { r *= 0.001f; e++; }
    return r;
}

/* Découpe une valeur en mantisse texte + préfixe */
static void split_value(real v, char *mant, int8_t *pre)
{
    char tmp[16];
    size_t n;
    const char *p;
    fmt_eng(v, tmp, NULL);
    n = strlen(tmp);
    *pre = 4;
    if (n && (p = strchr(prefixes, tmp[n - 1])) != NULL && tmp[n - 1] != ' ') {
        *pre = (int8_t)(p - prefixes);
        tmp[n - 1] = 0;
    }
    strcpy(mant, tmp);
}

static const char *const wave_name[] = { "Sinus", "Carre", "Triangle" };

/* Édite une liste de champs ; retourne true si validé */
static bool edit_fields(const char *title, field_t *f, uint8_t n)
{
    static char mant[8][12];
    static int8_t pre[8];
    static real wv[8];
    static char tb[8][6];
    uint8_t sel = 0, i;
    bool fresh = true;

    for (i = 0; i < n; i++) {
        if (f[i].kind == F_TEXT) { memcpy(tb[i], f[i].txt, 6); tb[i][5] = 0; continue; }
        wv[i] = *f[i].val;
        if (f[i].kind == F_NUM) split_value(wv[i], mant[i], &pre[i]);
    }
    for (;;) {
        uint8_t k;
        int h = 22 + n * 15, y0 = 112 - h / 2;
        app_draw();
        box(40, y0, 240, h + 12, title);
        for (i = 0; i < n; i++) {
            int y = y0 + 18 + i * 15;
            char val[24];
            if (i == sel) { gfx_SetColor(C_SEL); gfx_FillRectangle(42, y - 3, 236, 14); }
            text(f[i].label, 48, y, C_FG);
            if (f[i].kind == F_NUM) {
                size_t l;
                strcpy(val, mant[i]);
                l = strlen(val);
                if (i == sel && !fresh) val[l++] = '_';
                val[l++] = ' ';
                if (pre[i] != 4) val[l++] = prefixes[pre[i]];
                val[l] = 0;
                strcat(val, f[i].unit);
            } else if (f[i].kind == F_WAVE) {
                strcpy(val, "< "); strcat(val, wave_name[(uint8_t)wv[i]]); strcat(val, " >");
            } else if (f[i].kind == F_TEXT) {
                static const char *const tm[] = { " [A]", " [a]", " [1]" };
                strcpy(val, tb[i][0] ? tb[i] : (i == sel ? "" : "(auto)"));
                if (i == sel) { strcat(val, "_"); strcat(val, tm[tmode]); }
            } else if (f[i].kind == F_COND) {
                static const char *const cn[] = { "< Aucune >", "< U (V) >", "< I (A) >", "< P (W) >" };
                strcpy(val, cn[(uint8_t)wv[i] & 3]);
            } else if (f[i].kind == F_ACT) {
                static const char *const an[] = { "< Aucune >", "< fc (Hz) >", "< Gain (dB) >" };
                strcpy(val, an[(uint8_t)wv[i] % 3]);
            } else {
                strcpy(val, wv[i] != 0.0f ? "< Oui >" : "< Non >");
            }
            text(val, 160, y, i == sel ? C_BLUE : C_FG);
        }
        text(f[sel].kind == F_NUM ? "chiffres  </>: prefixe  entrer: OK"
             : f[sel].kind == F_TEXT ? "alpha: A/a/1  suppr: effacer"
                                     : "</>: changer        entrer: OK",
             46, y0 + h - 2, C_BAR);
        plat_swap();
        k = plat_wait_key();
        if (k == K_CLEAR) return false;
        if (k == K_UP && sel) { sel--; fresh = true; }
        else if (k == K_DOWN && sel + 1 < n) { sel++; fresh = true; }
        else if (k == K_ENTER) break;
        else if (f[sel].kind == F_TEXT) {
            char *t = tb[sel], c = 0;
            size_t l = strlen(t);
            if (k == K_ALPHA) tmode = (uint8_t)((tmode + 1) % 3);
            else if (k == K_DEL) { if (l) t[l - 1] = 0; }
            else if (k == K_NEG) c = '_';
            else if (tmode == 2) { if (k >= K_0 && k <= K_9) c = (char)('0' + k - K_0); }
            else {
                uint8_t q;
                for (q = 0; q < sizeof amap / sizeof amap[0]; q++)
                    if (amap[q].k == k) c = (char)(tmode ? amap[q].c + 32 : amap[q].c);
            }
            if (c && l < 5) { t[l] = c; t[l + 1] = 0; }
        }
        else if (f[sel].kind == F_NUM) {
            char *m = mant[sel];
            size_t l = strlen(m);
            if (k >= K_0 && k <= K_9) {
                if (fresh) { l = 0; fresh = false; }
                if (l < 8) { m[l++] = (char)('0' + k - K_0); m[l] = 0; }
            } else if (k == K_DOT) {
                if (fresh) { strcpy(m, "0"); l = 1; fresh = false; }
                if (!strchr(m, '.') && l < 8) { m[l++] = '.'; m[l] = 0; }
            } else if (k == K_NEG) {
                if (m[0] == '-') memmove(m, m + 1, l);
                else if (l < 8) { memmove(m + 1, m, l + 1); m[0] = '-'; }
                fresh = false;
            } else if (k == K_DEL) {
                fresh = false;
                if (l) m[l - 1] = 0;
            } else if (k == K_LEFT && pre[sel] > 0) pre[sel]--;
            else if (k == K_RIGHT && pre[sel] < 7) pre[sel]++;
        } else if (f[sel].kind == F_ACT) {
            if (k == K_LEFT)  wv[sel] = (real)(((uint8_t)wv[sel] + 2) % 3);
            if (k == K_RIGHT) wv[sel] = (real)(((uint8_t)wv[sel] + 1) % 3);
        } else if (f[sel].kind == F_COND) {
            if (k == K_LEFT)  wv[sel] = (real)(((uint8_t)wv[sel] + 3) % 4);
            if (k == K_RIGHT) wv[sel] = (real)(((uint8_t)wv[sel] + 1) % 4);
        } else if (f[sel].kind == F_WAVE) {
            if (k == K_LEFT)  wv[sel] = (real)(((uint8_t)wv[sel] + 2) % 3);
            if (k == K_RIGHT) wv[sel] = (real)(((uint8_t)wv[sel] + 1) % 3);
        } else if (k == K_LEFT || k == K_RIGHT) {
            wv[sel] = wv[sel] != 0.0f ? 0.0f : 1.0f;
        }
    }
    /* Validation */
    for (i = 0; i < n; i++) {
        if (f[i].kind == F_NUM) {
            real v = parse_num(mant[i]) * pow1000((int8_t)(pre[i] - 4));
            if (f[i].positive && !(v > 0.0f)) { msg = "Valeur refusee : elle doit etre > 0"; return false; }
            wv[i] = v;
        }
    }
    for (i = 0; i < n; i++) {
        if (f[i].kind == F_TEXT) memcpy(f[i].txt, tb[i], 6);
        else *f[i].val = wv[i];
    }
    return true;
}

static bool edit_part(part_t *p)
{
    field_t f[8];
    uint8_t n = 1;
    memset(f, 0, sizeof f);
    f[0].kind = F_NUM; f[0].val = &p->p[0]; f[0].positive = true;
    switch (p->type) {
    case P_R:   f[0].label = "Resistance";  f[0].unit = "Ohm"; break;
    case P_C:   f[0].label = "Capacite";    f[0].unit = "F";   break;
    case P_L:   f[0].label = "Inductance";  f[0].unit = "H";   break;
    case P_V:   f[0].label = "Tension";     f[0].unit = "V"; f[0].positive = false; break;
    case P_I:   f[0].label = "Courant";     f[0].unit = "A"; f[0].positive = false; break;
    case P_GBF:
        f[0].label = "Amplitude"; f[0].unit = "V";  f[0].positive = false;
        f[1].label = "Frequence"; f[1].unit = "Hz"; f[1].kind = F_NUM; f[1].val = &p->p[1]; f[1].positive = true;
        f[2].label = "Offset";    f[2].unit = "V";  f[2].kind = F_NUM; f[2].val = &p->p[2];
        f[3].label = "Forme";     f[3].kind = F_WAVE; f[3].val = &p->p[3];
        n = 4;
        break;
    case P_AOP:
        n = 0;
        break;
    default:
        return true;
    }
    if (HAS_COND(p)) {
        f[1].label = "Inconnue"; f[1].kind = F_BOOL; f[1].val = &p->p[1];
        f[2].label = "Condition"; f[2].kind = F_COND; f[2].val = &p->p[3];
        f[3].label = "Valeur visee"; f[3].kind = F_NUM; f[3].unit = ""; f[3].val = &p->p[2];
        n = 4;
    }
    f[n].label = "Nom"; f[n].kind = F_TEXT; f[n].txt = p->name; n++;
    if (HAS_COND(p)) {
        f[n].label = "Nom tension"; f[n].kind = F_TEXT; f[n].txt = p->uname; n++;
        f[n].label = "Nom courant"; f[n].kind = F_TEXT; f[n].txt = p->iname; n++;
    }
    return edit_fields(part_name[p->type], f, n);
}

/* ------------------------------------------------------------------ */
/* Simulation                                                          */
/* ------------------------------------------------------------------ */
static bool progress(uint16_t done, uint16_t total)
{
    static uint16_t last;
    uint16_t w = (uint16_t)((uint32_t)done * 200 / total);
    if (done == 1 || w != last) {
        last = w;
        gfx_SetColor(C_BG);
        gfx_FillRectangle(60, 100, 200, 40);
        gfx_SetColor(C_FG);
        gfx_Rectangle(60, 100, 200, 40);
        text_center("Simulation...  [annul] = stop", 160, 106, C_FG);
        gfx_Rectangle(70, 120, 180, 10);
        gfx_SetColor(C_BLUE);
        gfx_FillRectangle(71, 121, (int)((uint32_t)done * 178 / total), 8);
        plat_swap();
    }
    return !plat_abort_pressed();
}

static const char *err_text(int e)
{
    switch (e) {
    case CIR_ERR_NOGND: return "Il manque la masse (touche 8)";
    case CIR_ERR_EMPTY: return "Circuit vide";
    case CIR_ERR_SIZE:  return "Circuit trop grand pour la calculatrice";
    default:            return "Erreur";
    }
}

static const char *mna_err_text(int e)
{
    if (e == MNA_ERR_SINGULAR) return "Insoluble : source en court-circuit ?";
    if (e == MNA_ERR_ABORT)    return "Simulation interrompue";
    if (e == MNA_ERR_SIZE)     return "Il faut une source (GBF ou tension)";
    return "Erreur de calcul";
}

static bool build(void)
{
    int e = circuit_build(&doc.cir, &nm);
    if (e != CIR_OK) { msg = err_text(e); return false; }
    return true;
}

static void run_dc(void)
{
    int e;
    if (!build()) return;
    if ((e = mna_dc(&nm.net, dcx)) != MNA_OK) { msg = mna_err_text(e); return; }
    steps_names(&nm, &doc.cir);
    mode = M_DC;
    msg = NULL;
}

static void run_tran(void)
{
    static field_t f[2];
    tran_t tr;
    uint8_t i;
    real zic = doc.zero_ic ? 1.0f : 0.0f;
    int e;
    if (!doc.cir.nprobe) { msg = "Place d'abord une sonde (F4)"; return; }
    f[0].label = "Duree"; f[0].kind = F_NUM; f[0].unit = "s"; f[0].val = &doc.tstop; f[0].positive = true;
    f[1].label = "CI nulles"; f[1].kind = F_BOOL; f[1].val = &zic;
    if (!edit_fields("Transitoire", f, 2)) return;
    doc.zero_ic = zic != 0.0f;
    if (!build()) return;
    memset(&tr, 0, sizeof tr);
    tr.tstop = doc.tstop; tr.npts = TR_NPTS; tr.sub = 2; tr.zero_ic = doc.zero_ic;
    tr.nprobe = doc.cir.nprobe;
    for (i = 0; i < tr.nprobe; i++) {
        uint8_t nd = nm.node_of[doc.cir.py[i]][doc.cir.px[i]];
        if (nd == 0xFF) { msg = "Une sonde n'est sur aucun fil"; return; }
        tr.probe[i] = nd;
    }
    tr.out = tr_out; tr.progress = progress;
    if ((e = mna_tran(&nm.net, &tr)) != MNA_OK) { msg = mna_err_text(e); return; }
    tr_nprobe = tr.nprobe;
    mode = last_plot = M_TRAN;
    pcur = TR_NPTS / 2;
    msg = NULL;
}

static void run_bode(void)
{
    static field_t f[2];
    ac_t ac;
    uint8_t nd;
    int e;
    if (!doc.cir.nprobe) { msg = "Place une sonde sur la sortie (F4)"; return; }
    f[0].label = "f min"; f[0].kind = F_NUM; f[0].unit = "Hz"; f[0].val = &doc.fmin; f[0].positive = true;
    f[1].label = "f max"; f[1].kind = F_NUM; f[1].unit = "Hz"; f[1].val = &doc.fmax; f[1].positive = true;
    if (!edit_fields("Bode (sortie = derniere sonde)", f, 2)) return;
    if (doc.fmax <= doc.fmin * 1.01f) { msg = "Il faut f max > f min"; return; }
    if (!build()) return;
    {
        uint8_t last = (uint8_t)(doc.cir.nprobe - 1);
        nd = nm.node_of[doc.cir.py[last]][doc.cir.px[last]];
    }
    if (nd == 0xFF) { msg = "La sonde de sortie n'est sur aucun fil"; return; }
    memset(&ac, 0, sizeof ac);
    ac.fmin = doc.fmin; ac.fmax = doc.fmax; ac.npts = AC_NPTS; ac.probe = nd;
    ac.mag_db = ac_mag; ac.phase_deg = ac_ph; ac.progress = progress;
    if ((e = mna_ac(&nm.net, &ac)) != MNA_OK) { msg = mna_err_text(e); return; }
    mode = last_plot = M_BODE;
    pcur = AC_NPTS / 2;
    msg = NULL;
}

/* ------------------------------------------------------------------ */
/* Courbes                                                             */
/* ------------------------------------------------------------------ */
#define PX0 30
#define PX1 315
#define PW  (PX1 - PX0)

static void minmax(const real *v, uint16_t n, uint8_t stride, real *lo, real *hi)
{
    uint16_t i;
    for (i = 0; i < n; i++) {
        real x = v[(unsigned)i * stride];
        if (x < *lo) *lo = x;
        if (x > *hi) *hi = x;
    }
}

static void nice_range(real *lo, real *hi)
{
    real span = *hi - *lo, m;
    if (span < 1e-9f + 1e-4f * fabsf(*hi)) { span = fabsf(*hi) * 0.2f + 1e-3f; *lo -= span / 2; *hi += span / 2; return; }
    m = span * 0.08f;
    *lo -= m; *hi += m;
}

/* Cadre + graduations ; retourne la conversion valeur -> pixel via ylo/yhi */
static void frame(int y0, int y1, real lo, real hi, const char *unit)
{
    char b[16];
    uint8_t i;
    gfx_SetColor(C_LIGHT);
    for (i = 1; i < 4; i++) gfx_HorizLine(PX0, y0 + (y1 - y0) * i / 4, PW);
    gfx_SetColor(C_FG);
    gfx_Rectangle(PX0, y0, PW + 1, y1 - y0 + 1);
    fmt_eng(hi, b, unit); text(b, PX0 + 3, y0 + 3, C_BAR);
    fmt_eng(lo, b, unit); text(b, PX0 + 3, y1 - 10, C_BAR);
    if (lo < 0 && hi > 0) {   /* axe du zéro */
        int yz = y1 - (int)((0 - lo) / (hi - lo) * (real)(y1 - y0));
        gfx_SetColor(C_GRID);
        gfx_HorizLine(PX0, yz, PW);
    }
}

static int ypix(real v, real lo, real hi, int y0, int y1)
{
    int y = y1 - (int)((v - lo) / (hi - lo) * (real)(y1 - y0) + 0.5f);
    if (y < y0) y = y0;
    if (y > y1) y = y1;
    return y;
}

static void curve(const real *v, uint16_t n, uint8_t stride, real lo, real hi, int y0, int y1, uint8_t col)
{
    uint16_t i;
    int px = PX0, py = ypix(v[0], lo, hi, y0, y1);
    gfx_SetColor(col);
    for (i = 1; i < n; i++) {
        int x = PX0 + (int)((uint32_t)i * PW / (n - 1));
        int y = ypix(v[(unsigned)i * stride], lo, hi, y0, y1);
        gfx_Line(px, py, x, y);
        px = x; py = y;
    }
}

static void draw_tran(void)
{
    real lo = 1e30f, hi = -1e30f;
    uint8_t p;
    char b[48], b2[16];
    int xc = PX0 + (int)((uint32_t)pcur * PW / (TR_NPTS - 1));
    gfx_FillScreen(C_BG);
    top_bar("Transitoire", NULL);
    for (p = 0; p < tr_nprobe; p++) minmax(tr_out + p, TR_NPTS, tr_nprobe, &lo, &hi);
    nice_range(&lo, &hi);
    frame(18, 196, lo, hi, "V");
    for (p = 0; p < tr_nprobe; p++) curve(tr_out + p, TR_NPTS, tr_nprobe, lo, hi, 18, 196, probe_col[p]);
    fmt_eng(0, b, "s"); text(b, PX0, 199, C_FG);
    fmt_eng(doc.tstop, b, "s"); text(b, PX1 - (int)gfx_GetStringWidth(b), 199, C_FG);
    /* curseur */
    gfx_SetColor(C_CURSOR);
    gfx_VertLine(xc, 19, 177);
    fmt_eng(doc.tstop * (real)pcur / (real)(TR_NPTS - 1), b, "s");
    text_center(b, 160, 199, C_CURSOR);
    status(NULL, C_FG);
    {
        int x = 3;
        for (p = 0; p < tr_nprobe; p++) {
            b[0] = 'V'; b[1] = (char)('1' + p); b[2] = '='; b[3] = 0;
            fmt_eng(tr_out[(unsigned)pcur * tr_nprobe + p], b2, "V");
            strcat(b, b2);
            text(b, x, 218, probe_col[p]);
            x += 105;
        }
    }
    fkeys(NULL, NULL, NULL, NULL, "Retour");
}

static void draw_bode(void)
{
    real lo = 1e30f, hi = -1e30f, plo = 1e30f, phi = -1e30f;
    char b[48], b2[16];
    real lmin = log10f(doc.fmin), lspan = log10f(doc.fmax) - lmin;
    int d, xc = PX0 + (int)((uint32_t)pcur * PW / (AC_NPTS - 1));
    gfx_FillScreen(C_BG);
    top_bar("Bode : gain (dB) et phase (deg)", NULL);
    minmax(ac_mag, AC_NPTS, 1, &lo, &hi);
    if (lo < hi - 120.0f) lo = hi - 120.0f;   /* pas de -300 dB qui écrase tout */
    minmax(ac_ph, AC_NPTS, 1, &plo, &phi);
    nice_range(&lo, &hi);
    nice_range(&plo, &phi);
    /* décades */
    gfx_SetColor(C_LIGHT);
    for (d = (int)ceilf(lmin); d <= (int)floorf(lmin + lspan); d++) {
        int x = PX0 + (int)(((real)d - lmin) / lspan * PW);
        gfx_VertLine(x, 18, 88);
        gfx_VertLine(x, 112, 84);
    }
    frame(18, 106, lo, hi, "");
    frame(112, 196, plo, phi, "");
    curve(ac_mag, AC_NPTS, 1, lo, hi, 18, 106, C_BLUE);
    curve(ac_ph, AC_NPTS, 1, plo, phi, 112, 196, C_RED);
    fmt_eng(doc.fmin, b, "Hz"); text(b, PX0, 199, C_FG);
    fmt_eng(doc.fmax, b, "Hz"); text(b, PX1 - (int)gfx_GetStringWidth(b), 199, C_FG);
    gfx_SetColor(C_CURSOR);
    gfx_VertLine(xc, 19, 177);
    fmt_eng(powf(10.0f, lmin + lspan * (real)pcur / (real)(AC_NPTS - 1)), b, "Hz");
    text_center(b, 160, 199, C_CURSOR);
    status(NULL, C_FG);
    /* gain et phase arrondis au dixième, sans printf flottant */
    {
        int g = (int)(ac_mag[pcur] * 10.0f + (ac_mag[pcur] < 0 ? -0.5f : 0.5f));
        int ph = (int)(ac_ph[pcur] + (ac_ph[pcur] < 0 ? -0.5f : 0.5f));
        char *s = b;
        strcpy(s, "G = ");
        s += 4;
        if (g < 0) { *s++ = '-'; g = -g; }
        fmt_eng((real)(g / 10), b2, NULL); strcpy(s, b2); s += strlen(b2);
        *s++ = '.'; *s++ = (char)('0' + g % 10);
        strcpy(s, " dB");
        text(b, 3, 218, C_BLUE);
        strcpy(b, "phase = ");
        fmt_eng((real)ph, b2, NULL); strcat(b, b2); strcat(b, " deg");
        text(b, 130, 218, C_RED);
    }
    fkeys(NULL, NULL, NULL, NULL, "Retour");
}

/* ------------------------------------------------------------------ */
/* Calcul détaillé                                                     */
/* ------------------------------------------------------------------ */
static void draw_node_letters(void)
{
    uint8_t n, i, j;
    for (n = 1; n <= nm.net.nn; n++) {
        bool done = false;
        for (i = 0; i < GRID_H && !done; i++)
            for (j = 0; j < GRID_W && !done; j++)
                if (nm.node_of[i][j] == n) {
                    const char *s = steps_node_name(n);
                    gfx_SetColor(C_BG);
                    gfx_FillRectangle(SX(j) + 2, SY(i) + 2, (int)gfx_GetStringWidth(s) + 2, 9);
                    text(s, SX(j) + 3, SY(i) + 3, C_PURPLE);
                    done = true;
                }
    }
}

/* Découpe les lignes en lignes d'écran (largeur 312 px), coupure aux espaces */
static void wrap_rows(void)
{
    uint16_t l;
    nrows = 0;
    for (l = 0; l < st.n && nrows < MAXROWS; l++) {
        const char *s = st.pool + st.off[l];
        uint8_t start = 0, len = (uint8_t)strlen(s);
        do {
            unsigned w = 0;
            uint8_t i = start, brk = 0;
            while (i < len) {
                w += gfx_GetCharWidth(s[i]);
                if (w > 312) break;
                if (s[i] == ' ') brk = i;
                i++;
            }
            if (i < len && brk > start) i = (uint8_t)(brk + 1);
            rline[nrows] = l; rstart[nrows] = start; rlen[nrows] = (uint8_t)(i - start);
            nrows++;
            start = i;
        } while (start < len && nrows < MAXROWS);
        if (!len && nrows < MAXROWS) { rline[nrows] = l; rstart[nrows] = 0; rlen[nrows++] = 0; }
    }
}

static void run_steps(void)
{
    sgoal_t g;
    uint8_t k, nunk = 0, ncond = 0;
    int tp = circuit_find(&doc.cir, cx, cy), r;
    if (!build()) return;
    memset(&g, 0, sizeof g);
    g.unknown = -1; g.cond_elem = -1; g.target = -1;
    steps_unk_part = -1;
    for (k = 0; k < doc.cir.nparts; k++) {
        const part_t *p = &doc.cir.part[k];
        if (!HAS_COND(p)) continue;
        if (p->p[1] != 0.0f) {
            nunk++; g.unknown = nm.elem_of[k]; steps_unk_part = (int8_t)k;
            if (p->type == P_C || p->type == P_L) { msg = "En continu, C et L ne jouent pas : pas d'inconnue"; return; }
        }
        if ((uint8_t)p->p[3]) {
            ncond++; g.cond_elem = nm.elem_of[k]; g.cond_type = (uint8_t)p->p[3] & 3; g.cond_val = p->p[2];
        }
    }
    if (nunk > 1) { msg = "Une seule inconnue a la fois"; return; }
    if (nunk == 1 && ncond != 1) { msg = "Mets une condition (U, I ou P) sur 1 composant"; return; }
    if (!nunk) g.cond_type = COND_NONE;
    if (nunk && g.cond_elem == g.unknown) {
        uint8_t t = nm.net.e[g.unknown].type;
        if ((t == EL_V && g.cond_type == COND_U) || (t == EL_I && g.cond_type == COND_I)) {
            msg = "Condition sur l'inconnue elle-meme : mets-la ailleurs";
            return;
        }
    }
    if (tp >= 0 && nm.elem_of[tp] >= 0 && !nunk) g.target = nm.elem_of[tp];
    steps_names(&nm, &doc.cir);
    r = steps_solve(&nm, &g);
    (void)r;
    wrap_rows();
    srow = 0;
    steps_schem = false;
    steps_fig = 0;
    mode = M_STEPS;
    msg = NULL;
}

static void run_steps_tran(void)
{
    int tp = circuit_find(&doc.cir, cx, cy);
    int8_t el = -1;
    uint8_t k, n = 0;
    if (!build()) return;
    if (tp >= 0 && (doc.cir.part[tp].type == P_C || doc.cir.part[tp].type == P_L)) el = nm.elem_of[tp];
    else for (k = 0; k < doc.cir.nparts; k++)
        if (doc.cir.part[k].type == P_C || doc.cir.part[k].type == P_L) { el = nm.elem_of[k]; n++; }
    if (el < 0) { msg = "Il faut un condensateur ou une bobine"; return; }
    if (n > 1) { msg = "Place le curseur sur le C ou la L etudie"; return; }
    steps_names(&nm, &doc.cir);
    steps_transient(&nm, (uint8_t)el);
    steps_unk_part = -1;
    wrap_rows();
    srow = 0;
    steps_schem = false;
    steps_fig = 0;
    mode = M_STEPS;
    msg = NULL;
}

static real ac_f, ac_ct, ac_cv;

static void run_steps_ac(void)
{
    static field_t f[3];
    uint8_t k, nd, last;
    int8_t unk = -1;
    real fdef = 0.0f;
    if (!build()) return;
    if (!doc.cir.nprobe) { msg = "Place une sonde sur la sortie (F4)"; return; }
    last = (uint8_t)(doc.cir.nprobe - 1);
    nd = nm.node_of[doc.cir.py[last]][doc.cir.px[last]];
    if (nd == 0xFF || nd == 0) { msg = "La sonde de sortie doit etre sur un fil"; return; }
    for (k = 0; k < doc.cir.nparts; k++) {
        const part_t *p = &doc.cir.part[k];
        if (p->type == P_GBF && fdef == 0.0f) fdef = p->p[1];
        if (HAS_COND(p) && p->p[1] != 0.0f && (p->type == P_R || p->type == P_C || p->type == P_L)) unk = nm.elem_of[k];
    }
    if (ac_f <= 0.0f) ac_f = fdef > 0.0f ? fdef : 1000.0f;
    memset(f, 0, sizeof f);
    f[0].label = "Frequence"; f[0].kind = F_NUM; f[0].unit = "Hz"; f[0].val = &ac_f; f[0].positive = true;
    f[1].label = "Cible"; f[1].kind = F_ACT; f[1].val = &ac_ct;
    f[2].label = "Valeur cible"; f[2].kind = F_NUM; f[2].unit = ""; f[2].val = &ac_cv;
    if (!edit_fields(unk >= 0 ? "Sinusoidal : trouver l'inconnue" : "Regime sinusoidal", f, unk >= 0 ? 3 : 1)) return;
    if (unk >= 0 && (uint8_t)ac_ct == 0) { msg = "Choisis une cible (fc ou gain)"; return; }
    steps_names(&nm, &doc.cir);
    steps_ac(&nm, ac_f, nd, unk, unk >= 0 ? (uint8_t)ac_ct : 0, ac_cv);
    steps_unk_part = -1;
    if (unk >= 0) for (k = 0; k < doc.cir.nparts; k++) if (nm.elem_of[k] == unk) steps_unk_part = (int8_t)k;
    wrap_rows();
    srow = 0; steps_schem = false; steps_fig = 0;
    mode = M_STEPS;
    msg = NULL;
}

/* Nommer le nœud sous le curseur (touche sto) */
static void name_node(void)
{
    static field_t f[1];
    static char buf[6];
    uint8_t nd, k, slot = 0xFF;
    if (!build()) return;
    nd = nm.node_of[cy][cx];
    if (nd == 0xFF) { msg = "Place le curseur sur un fil pour nommer le noeud"; return; }
    if (nd == 0) { msg = "C'est la masse (potentiel 0)"; return; }
    for (k = 0; k < doc.cir.nlab; k++)
        if (nm.node_of[doc.cir.ly[k]][doc.cir.lx[k]] == nd) slot = k;
    memset(buf, 0, sizeof buf);
    if (slot != 0xFF) memcpy(buf, doc.cir.lname[slot], 6);
    memset(f, 0, sizeof f);
    f[0].label = "Nom du noeud"; f[0].kind = F_TEXT; f[0].txt = buf;
    if (!edit_fields("Noeud", f, 1)) return;
    if (!buf[0]) {   /* nom vide : on retire l'étiquette */
        if (slot != 0xFF) {
            for (k = slot; k + 1 < doc.cir.nlab; k++) {
                doc.cir.lx[k] = doc.cir.lx[k + 1]; doc.cir.ly[k] = doc.cir.ly[k + 1];
                memcpy(doc.cir.lname[k], doc.cir.lname[k + 1], 6);
            }
            doc.cir.nlab--;
        }
        return;
    }
    if (slot == 0xFF) {
        if (doc.cir.nlab >= MAX_NLAB) { msg = "8 noms de noeuds maximum"; return; }
        slot = doc.cir.nlab++;
    }
    doc.cir.lx[slot] = cx; doc.cir.ly[slot] = cy;
    memcpy(doc.cir.lname[slot], buf, 6);
}

/* Figures de Thévenin : 1 = composant retiré, 2 = sources éteintes, 3 = équivalent */
static void draw_figure(uint8_t f)
{
    int8_t port = -1, tx[3], ty[3];
    uint8_t i;
    char b[48], b2[16];
    for (i = 0; i < doc.cir.nparts; i++) if (nm.elem_of[i] == (int8_t)steps_th_port) port = (int8_t)i;
    gfx_FillScreen(C_BG);
    top_bar(f == 1 ? "Fig.1 : charge retiree" : f == 2 ? "Fig.2 : sources eteintes" : "Fig.3 : Thevenin equivalent",
            "fenetre: suite");
    if (port < 0) return;
    if (f < 3) {
        for (i = 0; i < doc.cir.nparts; i++) {
            const part_t *p = &doc.cir.part[i];
            if ((int8_t)i == port) continue;
            if (f == 2 && (p->type == P_V || p->type == P_GBF || p->type == P_L)) {
                gfx_SetColor(C_BLUE);
                gfx_Line(SX(p->x1), SY(p->y1), SX(p->x2), SY(p->y2));   /* source éteinte = fil */
                continue;
            }
            if (f == 2 && (p->type == P_I || p->type == P_C)) continue; /* coupé */
            draw_part(p, i, C_FG, true);
        }
        part_terms(&doc.cir.part[port], tx, ty);
        for (i = 0; i < 2; i++) {
            char s[2] = { (char)('a' + i), 0 };
            gfx_SetColor(C_BG); gfx_FillCircle(SX(tx[i]), SY(ty[i]), 3);
            gfx_SetColor(C_RED); gfx_Circle(SX(tx[i]), SY(ty[i]), 3);
            text(s, SX(tx[i]) + 5, SY(ty[i]) - 3, C_RED);
        }
        if (f == 1) { strcpy(b, "Eth = U(a,b) a vide = "); fmt_eng(steps_th_eth, b2, "V"); }
        else { strcpy(b, "Rth vue entre a et b = "); fmt_eng(steps_th_rth, b2, " Ohm"); }
        strcat(b, b2);
        status(b, C_BLUE);
    } else {
        static part_t eq[7];
        static const int8_t pos[7][5] = {
            { P_V, 4, 4, 4, 6 }, { P_WIRE, 4, 4, 4, 2 }, { P_WIRE, 4, 2, 6, 2 }, { P_R, 6, 2, 8, 2 },
            { P_WIRE, 8, 2, 11, 2 }, { 0, 11, 2, 11, 4 }, { P_WIRE, 11, 4, 11, 6 } };
        part_t bot;
        uint8_t ozs = zs;
        int8_t ovx = vx, ovy = vy;
        zs = 16; vx = vy = 0;
        memset(eq, 0, sizeof eq);
        for (i = 0; i < 7; i++) {
            eq[i].type = (uint8_t)pos[i][0]; eq[i].x1 = pos[i][1]; eq[i].y1 = pos[i][2]; eq[i].x2 = pos[i][3]; eq[i].y2 = pos[i][4];
        }
        eq[5].type = doc.cir.part[port].type;
        memset(&bot, 0, sizeof bot);
        bot.type = P_WIRE; bot.x1 = 4; bot.y1 = 6; bot.x2 = 11; bot.y2 = 6;
        for (i = 0; i < 7; i++) {
            if (i == 0) { strcpy(b, "Eth "); fmt_eng(steps_th_eth, b2, "V"); strcat(b, b2); lbl_ovr = b; }
            else if (i == 3) { strcpy(b, "Rth "); fmt_eng(steps_th_rth, b2, NULL); strcat(b, b2); lbl_ovr = b; }
            else if (i == 5) { part_label((uint8_t)port, b); if (doc.cir.part[port].p[1] != 0.0f && HAS_COND(&doc.cir.part[port])) strcat(b, " = ?"); lbl_ovr = b; }
            else lbl_ovr = NULL;
            draw_part(&eq[i], 0, i == 5 ? C_RED : C_FG, true);
        }
        lbl_ovr = NULL;
        draw_part(&bot, 0, C_FG, false);
        text("a", SX(11) + 5, SY(2) - 3, C_RED);
        text("b", SX(11) + 5, SY(4) - 3, C_RED);
        strcpy(b, "Eth = "); fmt_eng(steps_th_eth, b2, "V"); strcat(b, b2);
        strcat(b, "   Rth = "); fmt_eng(steps_th_rth, b2, " Ohm"); strcat(b, b2);
        status(b, C_BLUE);
        zs = ozs; vx = ovx; vy = ovy;
    }
    top_bar(f == 1 ? "Fig.1 : charge retiree" : f == 2 ? "Fig.2 : sources eteintes" : "Fig.3 : Thevenin equivalent",
            "fenetre: suite");
    fkeys(NULL, "Suivante", NULL, NULL, "Texte");
}

static void draw_steps(void)
{
    uint16_t i;
    static const uint8_t kcol[] = { C_ORANGE, C_FG, C_BLUE, C_GREEN };
    char buf[130];
    gfx_FillScreen(C_BG);
    top_bar("Calcul detaille", nrows > 15 ? "haut/bas: defiler" : NULL);
    for (i = 0; i < 15 && srow + i < nrows; i++) {
        uint16_t r = srow + i;
        const char *s = st.pool + st.off[rline[r]];
        memcpy(buf, s + rstart[r], rlen[r]);
        buf[rlen[r]] = 0;
        text(buf, 4, 17 + i * 13, kcol[st.kind[rline[r]] & 3]);
    }
    if (nrows > 15) {   /* ascenseur */
        int h = 195 * 15 / nrows, y = 16 + (int)((uint32_t)195 * srow / nrows);
        gfx_SetColor(C_LIGHT); gfx_FillRectangle(316, 16, 4, 197);
        gfx_SetColor(C_GRID);  gfx_FillRectangle(316, y, 4, h < 6 ? 6 : h);
    }
    fkeys("Schema", steps_th_valid ? "Figures" : NULL,
          steps_unk_part >= 0 && steps_found == steps_found ? "Appliquer" : NULL, NULL, "Retour");
}

/* ------------------------------------------------------------------ */
/* Écran principal                                                     */
/* ------------------------------------------------------------------ */
static void cursor_info(char *b)
{
    int k = circuit_find(&doc.cir, cx, cy);
    char t[16];
    b[0] = 0;
    if (mode == M_DC) {
        if (k >= 0 && nm.elem_of[k] >= 0) {
            real v, i;
            const part_t *p = &doc.cir.part[k];
            mna_elem_vi_dc(&nm.net, dcx, (uint8_t)nm.elem_of[k], &v, &i);
            strcpy(b, p->type == P_AOP ? "Vs=" : "U=");
            fmt_eng(v, t, "V"); strcat(b, t);
            strcat(b, p->type == P_AOP ? " Is=" : " I=");
            fmt_eng(i, t, "A"); strcat(b, t);
            if (p->type != P_AOP) { strcat(b, " P="); fmt_eng(v * i, t, "W"); strcat(b, t); }
            return;
        }
        if (nm.node_of[cy][cx] != 0xFF) {
            strcpy(b, "V(noeud) = ");
            fmt_eng(mna_v(dcx, nm.node_of[cy][cx]), t, "V");
            strcat(b, t);
            return;
        }
        strcpy(b, "Deplace le curseur sur un fil ou composant");
        return;
    }
    if (k >= 0) {
        const part_t *p = &doc.cir.part[k];
        strcpy(b, part_name[p->type]);
        if (p->type != P_WIRE && p->type != P_GND) strcat(b, "  [entrer]=modifier");
    }
}

static void draw_schematic(void)
{
    uint8_t i, j;
    char b[56];
    gfx_FillScreen(C_BG);


    gfx_SetColor(C_GRID);
    for (i = (uint8_t)vy; i < GRID_H && i < vy + VIEW_H; i++)
        for (j = (uint8_t)vx; j < GRID_W && j < vx + VIEW_W; j++) gfx_SetPixel(SX(j), SY(i));

    for (i = 0; i < doc.cir.nparts; i++) draw_part(&doc.cir.part[i], i, C_FG, true);
    draw_junctions();

    /* sondes */
    for (i = 0; i < doc.cir.nprobe; i++) {
        int x = SX(doc.cir.px[i]), y = SY(doc.cir.py[i]);
        char s[3] = { 'V', (char)('1' + i), 0 };
        gfx_SetColor(probe_col[i]);
        gfx_FillCircle(x, y, 3);
        text(s, x + 4, y - 11, probe_col[i]);
    }
    /* tensions des nœuds sondés en mode résultats */
    if (mode == M_DC) {
        for (i = 0; i < doc.cir.nprobe; i++) {
            uint8_t nd = nm.node_of[doc.cir.py[i]][doc.cir.px[i]];
            if (nd != 0xFF) {
                b[0] = '='; fmt_eng(mna_v(dcx, nd), b + 1, "V");
                text(b, SX(doc.cir.px[i]) + 4 + (int)gfx_GetStringWidth("V1"), SY(doc.cir.py[i]) - 11, probe_col[i]);
            }
        }
    }

    if (mode == M_DC || mode == M_STEPS) draw_node_letters();
    else if (zs >= 12) for (i = 0; i < doc.cir.nlab; i++)
        text(doc.cir.lname[i], SX(doc.cir.lx[i]) + 3, SY(doc.cir.ly[i]) + 3, C_PURPLE);
    if (mode == M_PLACE) draw_part(&ghost, 0, C_GHOST, false);
    if (mode == M_WIRE) {
        gfx_SetColor(C_GHOST);
        gfx_Line(SX(wx), SY(wy), SX(cx), SY(wy));
        gfx_Line(SX(cx), SY(wy), SX(cx), SY(cy));
    }

    /* curseur */
    gfx_SetColor(C_CURSOR);
    gfx_Rectangle(SX(cx) - 3, SY(cy) - 3, 7, 7);
    gfx_HorizLine(SX(cx) - 7, SY(cy), 4);
    gfx_HorizLine(SX(cx) + 4, SY(cy), 4);
    gfx_VertLine(SX(cx), SY(cy) - 7, 4);
    gfx_VertLine(SX(cx), SY(cy) + 4, 4);

    /* barres dessinées en dernier : elles masquent ce qui déborde */
    if (mode == M_STEPS) top_bar("Noeuds du calcul", "f(x): etapes");
    else if (mode == M_DC) top_bar("Point de fonctionnement", "annul: retour");
    else if (mode == M_PLACE) top_bar(part_name[ghost.type], "2nde: tourner");
    else if (mode == M_WIRE) top_bar("Fil", "entrer: poser  annul: fin");
    else top_bar("CircSim", "+/-: zoom  mode: menu");

    if (msg) status(msg, C_RED);
    else { cursor_info(b); status(b, C_FG); }

    switch (mode) {
    case M_PLACE: fkeys(NULL, NULL, NULL, NULL, "Poser"); break;
    case M_WIRE:  fkeys(NULL, NULL, NULL, NULL, "Fin"); break;
    case M_DC:    fkeys("Compo", "Fil", "Modif", "Sonde", "Simu"); break;
    case M_STEPS: fkeys("Etapes", NULL, NULL, NULL, "Retour"); break;
    default:      fkeys("Compo", "Fil", "Modif", "Sonde", "Simu"); break;
    }
}

void app_draw(void)
{
    view_follow();
    if (mode == M_STEPS && steps_fig) draw_figure(steps_fig);
    else if (mode == M_STEPS && !steps_schem) draw_steps();
    else if (mode == M_TRAN) draw_tran();
    else if (mode == M_BODE) draw_bode();
    else draw_schematic();
}

/* ------------------------------------------------------------------ */
/* Édition                                                             */
/* ------------------------------------------------------------------ */
static bool fits(const part_t *p)
{
    int8_t tx[3], ty[3];
    uint8_t n = part_terms(p, tx, ty), i;
    for (i = 0; i < n; i++)
        if (tx[i] < 0 || ty[i] < 0 || tx[i] >= GRID_W || ty[i] >= GRID_H) return false;
    if (p->type == P_GND && p->y1 >= GRID_H - 1) return false;
    return true;
}

static uint8_t ghost_rot;
static void ghost_at(void)
{
    static const int8_t dx[4] = { 2, 0, -2, 0 }, dy[4] = { 0, 2, 0, -2 };
    ghost.x1 = cx; ghost.y1 = cy;
    ghost.x2 = (int8_t)(cx + dx[ghost_rot]);
    ghost.y2 = (int8_t)(cy + dy[ghost_rot]);
}

static void start_place(uint8_t type)
{
    if (doc.cir.nparts >= MAX_PARTS) { msg = "Trop de composants"; return; }
    memset(&ghost, 0, sizeof ghost);
    ghost.type = type;
    part_defaults(&ghost);
    ghost_at();
    mode = M_PLACE;
}

static void add_part(const part_t *p)
{
    if (doc.cir.nparts < MAX_PARTS) doc.cir.part[doc.cir.nparts++] = *p;
}

static void delete_part(int k)
{
    if (k < 0) return;
    memmove(&doc.cir.part[k], &doc.cir.part[k + 1], (size_t)(doc.cir.nparts - k - 1) * sizeof(part_t));
    doc.cir.nparts--;
}

static void toggle_probe(void)
{
    uint8_t i;
    for (i = 0; i < doc.cir.nprobe; i++)
        if (doc.cir.px[i] == cx && doc.cir.py[i] == cy) {
            for (; i + 1 < doc.cir.nprobe; i++) { doc.cir.px[i] = doc.cir.px[i + 1]; doc.cir.py[i] = doc.cir.py[i + 1]; }
            doc.cir.nprobe--;
            return;
        }
    if (doc.cir.nprobe >= MAX_PROBES) { msg = "3 sondes maximum"; return; }
    doc.cir.px[doc.cir.nprobe] = cx;
    doc.cir.py[doc.cir.nprobe] = cy;
    doc.cir.nprobe++;
}

static void add_wire(int8_t x1, int8_t y1, int8_t x2, int8_t y2)
{
    part_t w;
    if (x1 == x2 && y1 == y2) return;
    if (doc.cir.nparts >= MAX_PARTS) { msg = "Trop de composants"; return; }
    memset(&w, 0, sizeof w);
    w.type = P_WIRE; w.x1 = x1; w.y1 = y1; w.x2 = x2; w.y2 = y2;
    add_part(&w);
}

static const char *const comp_items[] = {
    "Resistance", "Condensateur", "Bobine", "Source de tension",
    "GBF", "Source de courant", "AOP", "Masse"
};
static const uint8_t comp_types[] = { P_R, P_C, P_L, P_V, P_GBF, P_I, P_AOP, P_GND };

/* La vue suit le curseur (marge d'une case) et le composant en cours de pose */
static void follow_pt(int8_t x, int8_t y)
{
    int8_t w = (int8_t)VIEW_W, h = (int8_t)VIEW_H;
    if (x < vx + 1) vx = (int8_t)(x - 1);
    if (x > vx + w - 2) vx = (int8_t)(x - w + 2);
    if (y < vy + 1) vy = (int8_t)(y - 1);
    if (y > vy + h - 2) vy = (int8_t)(y - h + 2);
}
static void view_follow(void)
{
    int8_t w = (int8_t)VIEW_W, h = (int8_t)VIEW_H;
    if (mode == M_PLACE) {
        if (ghost.type == P_AOP) follow_pt((int8_t)(ghost.x1 + 3), (int8_t)(ghost.y1 + 2));
        else follow_pt(ghost.x2, ghost.y2);
    }
    follow_pt(cx, cy);
    if (vx > GRID_W - w) vx = (int8_t)(GRID_W - w);
    if (vy > GRID_H - h) vy = (int8_t)(GRID_H - h);
    if (vx < 0) vx = 0;
    if (vy < 0) vy = 0;
}

static bool zoom_key(uint8_t k)
{
    if (k == K_ADD && zi < 3) { zs = zlev[++zi]; return true; }
    if (k == K_SUB && zi > 0) { zs = zlev[--zi]; return true; }
    return k == K_ADD || k == K_SUB;
}

static void move_cursor(uint8_t k)
{
    if (k == K_UP && cy > 0) cy--;
    if (k == K_DOWN && cy < GRID_H - 1) cy++;
    if (k == K_LEFT && cx > 0) cx--;
    if (k == K_RIGHT && cx < GRID_W - 1) cx++;
}

static void sim_menu(void)
{
    static const char *const items[] = { "Continu a la main", "RC / RL a la main", "Sinusoidal a la main",
                                         "Point de fonctionnement", "Transitoire (simulation)", "Bode (simulation)",
                                         "Revoir la courbe" };
    uint8_t c = menu("Simulation", items, last_plot ? 7 : 6);
    if (c == 1) run_steps();
    else if (c == 2) run_steps_tran();
    else if (c == 3) run_steps_ac();
    else if (c == 4) run_dc();
    else if (c == 5) run_tran();
    else if (c == 6) run_bode();
    else if (c == 7) mode = last_plot;
}

/* --- Modèles de circuits (forme compacte) ------------------------- */
typedef struct { uint8_t t, x1, y1, x2, y2; float v; } tp_t;
#define W_(a, b, c, d) { P_WIRE, a, b, c, d, 0 }
static const tp_t T_div[] = { {P_V,3,5,3,7,12}, W_(3,5,3,3), W_(3,3,5,3), {P_R,5,3,7,3,1000}, W_(7,3,9,3),
    {P_R,9,3,9,5,2000}, W_(9,5,9,7), W_(3,7,9,7), {P_GND,6,7,0,0,0} };
static const tp_t T_rpar[] = { {P_V,3,5,3,7,12}, W_(3,5,3,3), W_(3,3,5,3), {P_R,5,3,7,3,1000}, W_(7,3,13,3),
    {P_R,10,3,10,5,2000}, {P_R,13,3,13,5,2000}, W_(10,5,10,7), W_(13,5,13,7), W_(3,7,13,7), {P_GND,8,7,0,0,0} };
static const tp_t T_pont[] = { {P_V,3,5,3,7,10}, W_(3,5,3,2), W_(3,2,10,2), {P_R,6,2,6,4,1000}, {P_R,6,4,6,6,3000},
    W_(6,6,6,7), {P_R,10,2,10,4,2000}, {P_R,10,4,10,6,1000}, W_(10,6,10,7), W_(6,4,7,4), {P_R,7,4,9,4,500},
    W_(9,4,10,4), W_(3,7,10,7), {P_GND,8,7,0,0,0} };
static const tp_t T_mill[] = { {P_V,3,5,3,7,12}, W_(3,5,3,3), {P_R,3,3,5,3,1000}, W_(5,3,7,3), {P_R,7,3,9,3,2000},
    W_(9,3,11,3), W_(11,3,11,5), {P_V,11,5,11,7,5}, {P_R,6,3,6,5,1000}, W_(6,5,6,7), W_(3,7,11,7), {P_GND,8,7,0,0,0} };
static const tp_t T_norton[] = { {P_I,3,7,3,5,1e-3f}, W_(3,5,3,3), W_(3,3,9,3), {P_R,6,3,6,5,1000}, W_(6,5,6,7),
    {P_R,9,3,9,5,2000}, W_(9,5,9,7), W_(3,7,9,7), {P_GND,5,7,0,0,0} };
static const tp_t T_rc[] = { {P_V,3,5,3,7,5}, W_(3,5,3,3), W_(3,3,5,3), {P_R,5,3,7,3,1000}, W_(7,3,9,3),
    {P_C,9,3,9,5,1e-6f}, W_(9,5,9,7), W_(3,7,9,7), {P_GND,6,7,0,0,0} };
static const tp_t T_rl[] = { {P_V,3,5,3,7,10}, W_(3,5,3,3), W_(3,3,5,3), {P_R,5,3,7,3,100}, W_(7,3,9,3),
    {P_L,9,3,9,5,10e-3f}, W_(9,5,9,7), W_(3,7,9,7), {P_GND,6,7,0,0,0} };
static const tp_t T_pbas[] = { {P_GBF,3,5,3,7,1000}, W_(3,5,3,3), W_(3,3,5,3), {P_R,5,3,7,3,1591.55f}, W_(7,3,9,3),
    {P_C,9,3,9,5,100e-9f}, W_(9,5,9,7), W_(3,7,9,7), {P_GND,6,7,0,0,0} };
static const tp_t T_phaut[] = { {P_GBF,3,5,3,7,1000}, W_(3,5,3,3), W_(3,3,5,3), {P_C,5,3,7,3,100e-9f}, W_(7,3,9,3),
    {P_R,9,3,9,5,1591.55f}, W_(9,5,9,7), W_(3,7,9,7), {P_GND,6,7,0,0,0} };
static const tp_t T_rlf[] = { {P_GBF,3,5,3,7,1000}, W_(3,5,3,3), W_(3,3,5,3), {P_L,5,3,7,3,10e-3f}, W_(7,3,9,3),
    {P_R,9,3,9,5,62.83f}, W_(9,5,9,7), W_(3,7,9,7), {P_GND,6,7,0,0,0} };
static const tp_t T_rlc[] = { {P_GBF,3,5,3,7,1591.5f}, W_(3,5,3,3), W_(3,3,5,3), {P_L,5,3,7,3,10e-3f}, W_(7,3,8,3),
    {P_C,8,3,10,3,1e-6f}, W_(10,3,12,3), {P_R,12,3,12,5,100}, W_(12,5,12,7), W_(3,7,12,7), {P_GND,7,7,0,0,0} };
static const tp_t T_inv[] = { {P_V,3,5,3,7,0.5f}, W_(3,5,3,3), {P_R,3,3,5,3,1000}, W_(5,3,8,3), W_(7,3,7,1),
    {P_R,7,1,9,1,10000}, W_(9,1,11,1), W_(11,1,11,4), {P_AOP,8,3,0,0,0}, W_(8,5,8,7), W_(3,7,8,7), {P_GND,6,7,0,0,0} };
static const tp_t T_ninv[] = { {P_V,3,6,3,8,1}, W_(3,6,8,6), {P_AOP,8,4,0,0,0}, W_(8,4,7,4), W_(7,4,7,2),
    {P_R,5,2,7,2,1000}, {P_GND,5,2,0,0,0}, {P_R,7,2,9,2,2000}, W_(9,2,11,2), W_(11,2,11,5), W_(3,8,4,8), {P_GND,4,8,0,0,0} };

typedef struct { const char *name; const tp_t *p; uint8_t n; int8_t p1x, p1y, p2x, p2y; } tpl_t;
#define TPL(nm, a, x1, y1, x2, y2) { nm, a, sizeof a / sizeof a[0], x1, y1, x2, y2 }
static const tpl_t tpls[] = {
    TPL("Diviseur de tension", T_div, 3, 3, 9, 3),
    TPL("R + (R // R)", T_rpar, 3, 3, 10, 3),
    TPL("Pont de Wheatstone", T_pont, 6, 4, 10, 4),
    TPL("Deux sources (Millman)", T_mill, -1, 0, 6, 3),
    TPL("Source de courant", T_norton, -1, 0, 9, 3),
    TPL("Charge RC (echelon)", T_rc, 3, 3, 9, 3),
    TPL("Etablissement RL", T_rl, 3, 3, 9, 3),
    TPL("Filtre RC passe-bas", T_pbas, 3, 3, 9, 3),
    TPL("Filtre RC passe-haut", T_phaut, 3, 3, 9, 3),
    TPL("Filtre RL passe-bas", T_rlf, 3, 3, 9, 3),
    TPL("RLC serie (resonance)", T_rlc, 3, 3, 12, 3),
    TPL("AOP inverseur", T_inv, 3, 3, 11, 4),
    TPL("AOP non inverseur", T_ninv, 3, 6, 11, 5),
};
#define NTPL (sizeof tpls / sizeof tpls[0])

static void load_template(uint8_t i)
{
    const tpl_t *t = &tpls[i];
    uint8_t k;
    memset(&doc.cir, 0, sizeof doc.cir);
    for (k = 0; k < t->n; k++) {
        part_t *p = &doc.cir.part[k];
        p->type = t->p[k].t; p->x1 = (int8_t)t->p[k].x1; p->y1 = (int8_t)t->p[k].y1;
        p->x2 = (int8_t)t->p[k].x2; p->y2 = (int8_t)t->p[k].y2;
        part_defaults(p);
        if (p->type == P_GBF) p->p[1] = t->p[k].v;
        else if (p->type != P_WIRE && p->type != P_GND && p->type != P_AOP) p->p[0] = t->p[k].v;
    }
    doc.cir.nparts = t->n;
    if (t->p1x >= 0) { doc.cir.px[doc.cir.nprobe] = t->p1x; doc.cir.py[doc.cir.nprobe++] = t->p1y; }
    doc.cir.px[doc.cir.nprobe] = t->p2x; doc.cir.py[doc.cir.nprobe++] = t->p2y;
    last_plot = 0;
    vx = vy = 0; cx = 4; cy = 4;
}

static bool main_menu(void)
{
    static const char *const items[] = { "Reprendre", "Nouveau circuit", "Exemples / modeles", "Quitter" };
    uint8_t c = menu("Menu", items, 4);
    if (c == 2) { memset(&doc.cir, 0, sizeof doc.cir); last_plot = 0; }
    if (c == 3) {
        static const char *names[NTPL];
        uint8_t i;
        for (i = 0; i < NTPL; i++) names[i] = tpls[i].name;
        i = menu("Exemples", names, NTPL);
        if (i) load_template((uint8_t)(i - 1));
    }
    return c != 4;
}

bool app_key(uint8_t k)
{
    msg = NULL;

    if ((mode == M_EDIT || mode == M_DC || mode == M_PLACE || mode == M_WIRE || (mode == M_STEPS && steps_schem && !steps_fig))
        && zoom_key(k)) return true;

    if (mode == M_STEPS) {
        if (steps_fig) {
            if (k == K_F2) steps_fig = (uint8_t)(steps_fig % 3 + 1);
            else if (k == K_CLEAR || k == K_F5 || k == K_ENTER) steps_fig = 0;
            return true;
        }
        if (k == K_F2 && steps_th_valid) { steps_fig = 1; return true; }
        if (steps_schem) { if (k == K_F1 || k == K_CLEAR || k == K_ENTER) steps_schem = false; else if (k == K_F5) mode = M_EDIT; else move_cursor(k); return true; }
        if (k == K_UP && srow) srow--;
        else if (k == K_DOWN && srow + 15 < nrows) srow++;
        else if (k == K_LEFT) srow = srow > 14 ? srow - 14 : 0;
        else if (k == K_RIGHT) { srow += 14; if (srow + 15 > nrows) srow = nrows > 15 ? nrows - 15 : 0; }
        else if (k == K_F1) steps_schem = true;
        else if (k == K_F3 && steps_unk_part >= 0 && steps_found == steps_found) {
            part_t *p = &doc.cir.part[steps_unk_part];
            p->p[0] = steps_found; p->p[1] = 0.0f;
            mode = M_EDIT; msg = "Valeur trouvee appliquee au composant";
        }
        else if (k == K_CLEAR || k == K_F5) mode = M_EDIT;
        return true;
    }

    if (mode == M_TRAN || mode == M_BODE) {
        uint16_t n = mode == M_TRAN ? TR_NPTS : AC_NPTS;
        if (k == K_LEFT && pcur > 0) pcur -= 1;
        else if (k == K_RIGHT && pcur < (int16_t)n - 1) pcur += 1;
        else if (k == K_UP) pcur = pcur + 10 < (int16_t)n ? pcur + 10 : (int16_t)(n - 1);
        else if (k == K_DOWN) pcur = pcur > 10 ? pcur - 10 : 0;
        else if (k == K_CLEAR || k == K_F5 || k == K_ENTER) mode = M_EDIT;
        return true;
    }

    if (mode == M_PLACE) {
        if (k >= K_UP && k <= K_RIGHT) { move_cursor(k); ghost_at(); }
        else if (k == K_2ND) { ghost_rot = (uint8_t)((ghost_rot + 1) & 3); ghost_at(); }
        else if (k == K_CLEAR) mode = M_EDIT;
        else if (k == K_ENTER || k == K_F5) {
            if (ghost.type == P_AOP) { ghost.x1 = cx; ghost.y1 = (int8_t)(cy - 1); }
            if (!fits(&ghost)) { msg = "Ne rentre pas ici"; ghost_at(); return true; }
            mode = M_EDIT;
            if (edit_part(&ghost)) add_part(&ghost);
        }
        if (mode == M_PLACE && ghost.type == P_AOP) { ghost.x1 = cx; ghost.y1 = (int8_t)(cy - 1); }
        return true;
    }

    if (mode == M_WIRE) {
        if (k >= K_UP && k <= K_RIGHT) move_cursor(k);
        else if (k == K_ENTER) {
            add_wire(wx, wy, cx, wy);
            add_wire(cx, wy, cx, cy);
            wx = cx; wy = cy;           /* on continue depuis le bout */
        } else if (k == K_CLEAR || k == K_F5) mode = M_EDIT;
        return true;
    }

    /* M_EDIT et M_DC : toute modification invalide les résultats */
    switch (k) {
    case K_UP: case K_DOWN: case K_LEFT: case K_RIGHT:
        move_cursor(k);
        break;
    case K_F1: {
        uint8_t c;
        mode = M_EDIT;
        c = menu("Composant", comp_items, 8);
        if (c) start_place(comp_types[c - 1]);
        break;
    }
    case K_1: case K_2: case K_3: case K_4: case K_5: case K_6: case K_7: case K_8:
        mode = M_EDIT;
        start_place(comp_types[k - K_1]);
        break;
    case K_F2:
        mode = M_WIRE; wx = cx; wy = cy;
        break;
    case K_F3: case K_ENTER: {
        int p = circuit_find(&doc.cir, cx, cy);
        if (p >= 0 && doc.cir.part[p].type <= P_AOP) { mode = M_EDIT; edit_part(&doc.cir.part[p]); }
        else if (k == K_ENTER && mode == M_EDIT) { mode = M_WIRE; wx = cx; wy = cy; }
        break;
    }
    case K_F4:
        mode = M_EDIT; toggle_probe();
        break;
    case K_STO:
        mode = M_EDIT; name_node();
        break;
    case K_DEL:
        mode = M_EDIT; delete_part(circuit_find(&doc.cir, cx, cy));
        break;
    case K_F5:
        mode = M_EDIT; sim_menu();
        break;
    case K_MODE:
        mode = M_EDIT;
        return main_menu();
    case K_CLEAR:
        if (mode == M_DC) mode = M_EDIT;
        else return main_menu();
        break;
    }
    return true;
}

void app_init(void)
{
    gfx_SetPalette(palette, sizeof palette, 0);
    gfx_SetTextTransparentColor(C_TRANSP);
    gfx_SetTextBGColor(C_TRANSP);
    if (!plat_load(&doc, sizeof doc) || doc.magic != SAVE_MAGIC) {
        memset(&doc, 0, sizeof doc);
        doc.magic = SAVE_MAGIC;
        doc.tstop = 5e-3f; doc.zero_ic = 1;
        doc.fmin = 10.0f; doc.fmax = 100e3f;
    }
    mode = M_EDIT;
}

void app_save(void)
{
    plat_save(&doc, sizeof doc);
}
