/* steps.h - calcul "à la main" rédigé étape par étape (régime continu)
 *
 * Principe : chaque méthode humaine (loi d'Ohm, mailles, nœuds, diviseurs,
 * associations, Millman, lois des nœuds en système) est une règle avec un coût.
 * On cherche la dérivation de coût minimal jusqu'à la grandeur demandée
 * (Dijkstra sur les faits connus), puis on ne rédige que les étapes utiles.
 */
#ifndef STEPS_H
#define STEPS_H

#include "circuit.h"

/* Condition imposée (pour trouver une inconnue) */
enum { COND_NONE = 0, COND_U, COND_I, COND_P };

typedef struct {
    int8_t  target;      /* élément (indice net.e) dont on veut U, I, P ; -1 : tout */
    int8_t  unknown;     /* élément dont la valeur est inconnue ; -1 : aucune */
    int8_t  cond_elem;   /* élément portant la condition */
    uint8_t cond_type;
    real    cond_val;
} sgoal_t;

/* Résultat */
enum { ST_OK = 0, ST_STUCK, ST_UNSUPPORTED, ST_NOSOL };

/* Lignes produites : kind = style d'affichage */
enum { LK_TITLE = 0, LK_TEXT, LK_RESULT, LK_NOTE };

#define ST_MAXLINES 260
typedef struct {
    uint16_t n;
    uint16_t off[ST_MAXLINES];
    uint8_t  kind[ST_MAXLINES];
    char     pool[9000];
    uint16_t used;
} stext_t;

extern stext_t st;

/* Noms affichés : R1, C1, L1, E1 (source de tension), J1 (source de courant)...
 * et lettres des nœuds (A, B, ...). */
void steps_names(const netmap_t *m, const circuit_t *c);
const char *steps_elem_name(uint8_t e);
const char *steps_node_name(uint8_t node);

int  steps_solve(const netmap_t *m, const sgoal_t *g);

/* Transitoire RC/RL du 1er ordre rédigé ; el = le C ou la L */
int  steps_transient(const netmap_t *m, uint8_t el);

/* Régime sinusoïdal à la fréquence f, sortie = nœud out_node.
 * ctype : 0 rien, 1 fc = cval, 2 gain (dB) à f = cval ; unknown : élément inconnu ou -1 */
int  steps_ac(const netmap_t *m, real f, uint8_t out_node, int8_t unknown, uint8_t ctype, real cval);

/* Valeur trouvée pour l'inconnue (si ST_OK et unknown >= 0) */
extern real steps_found;

/* Dernier découpage de Thévenin (pour les figures) */
extern bool steps_th_valid;
extern uint8_t steps_th_port;
extern real steps_th_eth, steps_th_rth;

#endif
