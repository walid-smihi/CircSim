#ifndef APP_H
#define APP_H
#include <stdbool.h>
#include <stdint.h>

void app_init(void);
/* Traite une touche ; retourne false quand l'utilisateur quitte */
bool app_key(uint8_t key);
void app_draw(void);
void app_save(void);

#endif
