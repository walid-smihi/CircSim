/* circuit.h - schéma sur grille et conversion en netlist (portable) */
#ifndef CIRCUIT_H
#define CIRCUIT_H

#include "mna.h"

#define GRID_W   32      /* points de grille en largeur   */
#define GRID_H   24      /* points de grille en hauteur   */
#define GRID_S   16      /* pas de grille en pixels       */
#define GRID_X0  16      /* origine écran                 */
#define GRID_Y0  22

#define MAX_PARTS 60
#define MAX_PROBES 3
#define MAX_NLAB   8      /* noms de nœuds posés par l'utilisateur */

/* Types de composants du schéma (les premiers reprennent les EL_ du moteur) */
enum {
    P_NONE = 0,
    P_R = EL_R, P_C = EL_C, P_L = EL_L, P_V = EL_V, P_GBF = EL_GBF, P_I = EL_I, P_AOP = EL_AOP,
    P_WIRE, P_GND,
    P_COUNT
};

typedef struct {
    uint8_t type;
    int8_t  x1, y1, x2, y2;   /* bornes (fil, dipôles) ; AOP : ancre en x1,y1 */
    real    p[4];             /* paramètres (voir mna.h)                      */
    char    name[6];          /* nom personnalisé ("" : automatique R1, C2...) */
    char    uname[6];         /* nom de sa tension ("" : U(nom))              */
    char    iname[6];         /* nom de son courant ("" : I(nom))             */
} part_t;

typedef struct {
    uint8_t nparts;
    part_t  part[MAX_PARTS];
    uint8_t nprobe;
    int8_t  px[MAX_PROBES], py[MAX_PROBES];
    uint8_t nlab;
    int8_t  lx[MAX_NLAB], ly[MAX_NLAB];
    char    lname[MAX_NLAB][6];
} circuit_t;

/* Résultat de la conversion schéma -> netlist */
typedef struct {
    net_t   net;
    uint8_t node_of[GRID_H][GRID_W];  /* nœud de chaque point (0xFF : rien) */
    int8_t  elem_of[MAX_PARTS];       /* indice dans net.e (-1 : fil/masse) */
} netmap_t;

enum { CIR_OK = 0, CIR_ERR_NOGND, CIR_ERR_EMPTY, CIR_ERR_SIZE };

/* Bornes d'un composant ; retourne leur nombre (1 à 3).
 * Dipôles : borne 0 = (x1,y1) = "+" / origine de la flèche. AOP : e-, e+, sortie. */
uint8_t part_terms(const part_t *p, int8_t *tx, int8_t *ty);

int  circuit_build(const circuit_t *c, netmap_t *m);

/* Composant dont une borne ou le corps passe par le point (x,y), -1 sinon */
int  circuit_find(const circuit_t *c, int8_t x, int8_t y);

/* Valeurs par défaut d'un nouveau composant */
void part_defaults(part_t *p);

/* Formate une valeur avec préfixe ingénieur : 4700 -> "4.7k" */
void fmt_eng(real v, char *buf, const char *unit);

extern const char *const part_name[P_COUNT];

#endif
