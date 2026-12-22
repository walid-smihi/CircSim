/* platform.h - ce que l'application attend de la plateforme (calculatrice ou PC de test) */
#ifndef PLATFORM_H
#define PLATFORM_H

#include <stdbool.h>
#include <stddef.h>

enum {
    K_NONE = 0,
    K_UP, K_DOWN, K_LEFT, K_RIGHT,
    K_ENTER, K_CLEAR, K_DEL, K_MODE, K_2ND,
    K_F1, K_F2, K_F3, K_F4, K_F5,
    K_0, K_1, K_2, K_3, K_4, K_5, K_6, K_7, K_8, K_9,
    K_DOT, K_NEG,
    /* touches lettres (mode alpha) */
    K_ALPHA, K_MATH, K_APPS, K_PRGM, K_RECIP, K_SIN, K_COS, K_TAN, K_POW, K_SQR,
    K_COMMA, K_LPAR, K_RPAR, K_DIV, K_LOG, K_MUL, K_LN, K_SUB, K_STO, K_ADD
};

/* Touche [annul] enfoncée ? (pour interrompre une simulation) */
bool plat_abort_pressed(void);

/* Sauvegarde / chargement d'un bloc binaire (variable AppVar sur la calculatrice) */
bool plat_save(const void *data, size_t size);
bool plat_load(void *data, size_t size);

#endif
