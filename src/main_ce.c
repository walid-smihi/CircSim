/* main_ce.c - partie propre à la TI-83 Premium CE : clavier, écran, sauvegarde */
#include <graphx.h>
#include <keypadc.h>
#include <fileioc.h>
#include <sys/timers.h>
#include "app.h"
#include "platform.h"

static const struct { uint8_t grp, mask, key; } keymap[] = {
    { 7, kb_Up, K_UP }, { 7, kb_Down, K_DOWN }, { 7, kb_Left, K_LEFT }, { 7, kb_Right, K_RIGHT },
    { 6, kb_Enter, K_ENTER }, { 6, kb_Clear, K_CLEAR },
    { 1, kb_Del, K_DEL }, { 1, kb_Mode, K_MODE }, { 1, kb_2nd, K_2ND },
    { 1, kb_Yequ, K_F1 }, { 1, kb_Window, K_F2 }, { 1, kb_Zoom, K_F3 },
    { 1, kb_Trace, K_F4 }, { 1, kb_Graph, K_F5 },
    { 3, kb_0, K_0 }, { 3, kb_1, K_1 }, { 4, kb_2, K_2 }, { 5, kb_3, K_3 },
    { 3, kb_4, K_4 }, { 4, kb_5, K_5 }, { 5, kb_6, K_6 }, { 3, kb_7, K_7 },
    { 4, kb_8, K_8 }, { 5, kb_9, K_9 }, { 4, kb_DecPnt, K_DOT }, { 5, kb_Chs, K_NEG },
    { 2, kb_Alpha, K_ALPHA }, { 2, kb_Math, K_MATH }, { 3, kb_Apps, K_APPS }, { 4, kb_Prgm, K_PRGM },
    { 2, kb_Recip, K_RECIP }, { 3, kb_Sin, K_SIN }, { 4, kb_Cos, K_COS }, { 5, kb_Tan, K_TAN },
    { 6, kb_Power, K_POW }, { 2, kb_Square, K_SQR }, { 3, kb_Comma, K_COMMA }, { 4, kb_LParen, K_LPAR },
    { 5, kb_RParen, K_RPAR }, { 6, kb_Div, K_DIV }, { 2, kb_Log, K_LOG }, { 6, kb_Mul, K_MUL },
    { 2, kb_Ln, K_LN }, { 6, kb_Sub, K_SUB }, { 2, kb_Sto, K_STO }, { 6, kb_Add, K_ADD },
};

static uint8_t pressed(void)
{
    uint8_t i;
    kb_Scan();
    for (i = 0; i < sizeof keymap / sizeof keymap[0]; i++)
        if (kb_Data[keymap[i].grp] & keymap[i].mask) return keymap[i].key;
    return K_NONE;
}

/* Front montant + répétition automatique des flèches */
uint8_t plat_wait_key(void)
{
    static uint8_t held = K_NONE;
    static uint8_t count = 0;
    for (;;) {
        uint8_t k = pressed();
        if (k == K_NONE) { held = K_NONE; delay(10); continue; }
        if (k != held) { held = k; count = 0; return k; }
        if (k <= K_RIGHT) {
            delay(20);
            if (++count > 14 && (count & 1)) return k;   /* ~300 ms puis toutes les 40 ms */
        } else {
            delay(10);
        }
    }
}

void plat_swap(void)
{
    gfx_SwapDraw();
}

bool plat_abort_pressed(void)
{
    kb_Scan();
    return (kb_Data[6] & kb_Clear) != 0;
}

#define SAVE_NAME "CircSim"

bool plat_save(const void *data, size_t size)
{
    uint8_t h = ti_Open(SAVE_NAME, "w");
    bool ok;
    if (!h) return false;
    ok = ti_Write(data, size, 1, h) == 1;
    ti_SetArchiveStatus(true, h);
    ti_Close(h);
    return ok;
}

bool plat_load(void *data, size_t size)
{
    uint8_t h = ti_Open(SAVE_NAME, "r");
    bool ok;
    if (!h) return false;
    ok = ti_Read(data, size, 1, h) == 1;
    ti_Close(h);
    return ok;
}

int main(void)
{
    gfx_Begin();
    gfx_SetDrawBuffer();
    app_init();
    for (;;) {
        uint8_t k;
        app_draw();
        gfx_SwapDraw();
        k = plat_wait_key();
        if (!app_key(k)) break;
    }
    app_save();
    gfx_End();
    return 0;
}
