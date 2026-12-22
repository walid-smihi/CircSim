/* host.c - fait tourner l'interface sur PC avec une suite de touches scriptée.
 * Usage : ./host "<script>" prefixe
 * Script : mots séparés par des espaces (up down left right enter clear del mode 2nd
 *          f1..f5 0..9 . neg), "!" = capture de l'écran courant.
 */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include "graphx.h"
#include "font.h"
#include "../src/app.h"
#include "../src/platform.h"

uint8_t host_fb[240][320];
uint16_t host_pal[256];
static uint8_t col, tcol;

void gfx_Begin(void) {}
void gfx_End(void) {}
void gfx_SetDrawBuffer(void) {}
void gfx_SwapDraw(void) {}
void gfx_SetPalette(const void *pal, size_t size, uint8_t off) { memcpy(host_pal + off, pal, size); }
uint8_t gfx_SetColor(uint8_t c) { uint8_t o = col; col = c; return o; }
void gfx_SetTextFGColor(uint8_t c) { tcol = c; }
void gfx_SetTextBGColor(uint8_t c) { (void)c; }
void gfx_SetTextTransparentColor(uint8_t c) { (void)c; }

static void px(int x, int y, uint8_t c) { if (x >= 0 && x < 320 && y >= 0 && y < 240) host_fb[y][x] = c; }
void gfx_SetPixel(int x, int y) { px(x, y, col); }
void gfx_FillScreen(uint8_t c) { memset(host_fb, c, sizeof host_fb); }

unsigned gfx_GetStringWidth(const char *s)
{
    unsigned w = 0;
    for (; *s; s++) w += (*s >= 32 && *s < 127) ? font_w[*s - 32] : 4;
    return w;
}
void gfx_PrintStringXY(const char *s, int x, int y)
{
    for (; *s; s++) {
        int c = (*s >= 32 && *s < 127) ? *s - 32 : 0, i, j;
        for (j = 0; j < 8; j++) for (i = 0; i < 8; i++)
            if (font_bits[c][j] >> i & 1) px(x + i, y + j, tcol);
        x += font_w[c];
    }
}
void gfx_Line(int x0, int y0, int x1, int y1)
{
    int dx = abs(x1 - x0), sx = x0 < x1 ? 1 : -1, dy = -abs(y1 - y0), sy = y0 < y1 ? 1 : -1, e = dx + dy;
    for (;;) {
        px(x0, y0, col);
        if (x0 == x1 && y0 == y1) break;
        int e2 = 2 * e;
        if (e2 >= dy) { e += dy; x0 += sx; }
        if (e2 <= dx) { e += dx; y0 += sy; }
    }
}
void gfx_HorizLine(int x, int y, int len) { for (int i = 0; i < len; i++) px(x + i, y, col); }
void gfx_VertLine(int x, int y, int len) { for (int i = 0; i < len; i++) px(x, y + i, col); }
void gfx_Rectangle(int x, int y, int w, int h)
{
    gfx_HorizLine(x, y, w); gfx_HorizLine(x, y + h - 1, w);
    gfx_VertLine(x, y, h); gfx_VertLine(x + w - 1, y, h);
}
void gfx_FillRectangle(int x, int y, int w, int h) { for (int j = 0; j < h; j++) gfx_HorizLine(x, y + j, w); }
void gfx_Circle(int xc, int yc, int r)
{
    int x = r, y = 0, e = 1 - r;
    while (x >= y) {
        px(xc + x, yc + y, col); px(xc + y, yc + x, col); px(xc - y, yc + x, col); px(xc - x, yc + y, col);
        px(xc - x, yc - y, col); px(xc - y, yc - x, col); px(xc + y, yc - x, col); px(xc + x, yc - y, col);
        y++;
        if (e < 0) e += 2 * y + 1; else { x--; e += 2 * (y - x) + 1; }
    }
}
void gfx_FillCircle(int xc, int yc, int r)
{
    for (int y = -r; y <= r; y++) for (int x = -r; x <= r; x++) if (x * x + y * y <= r * r + r) px(xc + x, yc + y, col);
}

/* --- plateforme -------------------------------------------------- */
static char *tokens[512];
static int ntok, itok, shot;
static const char *prefix;

static void dump(void)
{
    char name[256];
    FILE *f;
    sprintf(name, "%s%02d.ppm", prefix, shot++);
    f = fopen(name, "wb");
    fprintf(f, "P6\n320 240\n255\n");
    for (int y = 0; y < 240; y++) for (int x = 0; x < 320; x++) {
        uint16_t c = host_pal[host_fb[y][x]];
        unsigned char rgb[3] = { (unsigned char)(((c >> 10) & 31) << 3), (unsigned char)(((c >> 5) & 31) << 3), (unsigned char)((c & 31) << 3) };
        fwrite(rgb, 1, 3, f);
    }
    fclose(f);
}

static const struct { const char *n; uint8_t k; } names[] = {
    {"up",K_UP},{"down",K_DOWN},{"left",K_LEFT},{"right",K_RIGHT},{"enter",K_ENTER},{"clear",K_CLEAR},
    {"del",K_DEL},{"mode",K_MODE},{"2nd",K_2ND},{"f1",K_F1},{"f2",K_F2},{"f3",K_F3},{"f4",K_F4},{"f5",K_F5},
    {"0",K_0},{"1",K_1},{"2",K_2},{"3",K_3},{"4",K_4},{"5",K_5},{"6",K_6},{"7",K_7},{"8",K_8},{"9",K_9},
    {".",K_DOT},{"neg",K_NEG},{"alpha",K_ALPHA},{"math",K_MATH},{"apps",K_APPS},{"prgm",K_PRGM},
    {"recip",K_RECIP},{"sin",K_SIN},{"cos",K_COS},{"tan",K_TAN},{"pow",K_POW},{"sqr",K_SQR},{"comma",K_COMMA},
    {"lpar",K_LPAR},{"rpar",K_RPAR},{"div",K_DIV},{"log",K_LOG},{"mul",K_MUL},{"ln",K_LN},{"sub",K_SUB},{"sto",K_STO},{"add",K_ADD},
};

uint8_t plat_wait_key(void)
{
    while (itok < ntok) {
        char *t = tokens[itok++];
        int rep = 1;
        char *star = strchr(t, '*');
        if (!strcmp(t, "!")) { dump(); continue; }
        if (star) { *star = 0; rep = atoi(star + 1); }
        for (size_t i = 0; i < sizeof names / sizeof names[0]; i++)
            if (!strcmp(t, names[i].n)) {
                if (rep > 1) { /* réinjecte les répétitions */
                    static char buf[16]; strcpy(buf, t); sprintf(buf + strlen(buf), "*%d", rep - 1);
                    tokens[--itok] = strdup(buf);
                }
                return names[i].k;
            }
        fprintf(stderr, "touche inconnue: %s\n", t);
    }
    exit(0);
}
void plat_swap(void) {}
bool plat_abort_pressed(void) { return false; }
bool plat_save(const void *d, size_t s) { (void)d; (void)s; return true; }
bool plat_load(void *d, size_t s) { (void)d; (void)s; return false; }

int main(int argc, char **argv)
{
    char *s = strdup(argc > 1 ? argv[1] : ""), *t;
    prefix = argc > 2 ? argv[2] : "shot";
    for (t = strtok(s, " "); t; t = strtok(NULL, " ")) tokens[ntok++] = t;
    app_init();
    for (;;) {
        app_draw();
        if (!app_key(plat_wait_key())) break;
    }
    return 0;
}
unsigned gfx_GetCharWidth(char c) { return (c >= 32 && c < 127) ? font_w[c - 32] : 4; }
