/* mna.h - moteur d'analyse nodale modifiée (MNA), portable (PC et TI-83 Premium CE)
 * Tout le calcul est en float 32 bits : c'est le seul type flottant rapide sur l'eZ80.
 */
#ifndef MNA_H
#define MNA_H

#include <stdint.h>
#include <stdbool.h>

typedef float real;

/* Types d'éléments du netlist */
enum {
    EL_R = 1,   /* résistance        : v0 = R (ohm)                         */
    EL_C,       /* condensateur      : v0 = C (F)                           */
    EL_L,       /* bobine            : v0 = L (H)                           */
    EL_V,       /* source de tension continue : v0 = E (V), a = borne +     */
    EL_GBF,     /* GBF : v0 = amplitude crête, v1 = fréquence, v2 = offset, v3 = forme */
    EL_I,       /* source de courant : v0 = I (A), courant injecté dans b   */
    EL_AOP      /* AOP idéal (gain 1e5) : a = e+, b = e-, c = sortie        */
};

enum { WAVE_SIN = 0, WAVE_SQR, WAVE_TRI };

#define MNA_MAXE  50   /* éléments max                         */
#define MNA_MAXN  28   /* inconnues max (nœuds + courants)     */

typedef struct {
    uint8_t type;
    uint8_t a, b, c;     /* nœuds (0 = masse)                    */
    real v[4];
} elem_t;

typedef struct {
    uint8_t nn;          /* nœuds hors masse                     */
    uint8_t ne;
    elem_t e[MNA_MAXE];
    uint8_t x[MNA_MAXE]; /* indice de la variable courant ajoutée, 0xFF sinon */
    uint8_t n;           /* nombre total d'inconnues             */
} net_t;

/* Codes d'erreur */
enum { MNA_OK = 0, MNA_ERR_SIZE, MNA_ERR_SINGULAR, MNA_ERR_ABORT };

/* Prépare les indices des inconnues. À appeler après avoir rempli e[] et nn. */
int  mna_prepare(net_t *net);

/* Point de fonctionnement continu (C ouverts, L en court-circuit, GBF à t = 0).
 * x reçoit les n inconnues. */
int  mna_dc(const net_t *net, real *x);

/* Tension d'un nœud dans un vecteur solution */
real mna_v(const real *x, uint8_t node);

/* Tension aux bornes (a - b) et courant de a vers b à travers l'élément k,
 * pour une solution continue. */
void mna_elem_vi_dc(const net_t *net, const real *x, uint8_t k, real *v, real *i);

/* Valeur instantanée d'une source à l'instant t */
real mna_source(const elem_t *e, real t);

/* --- Transitoire ----------------------------------------------------- */
typedef struct {
    real tstop;
    uint16_t npts;       /* points enregistrés                    */
    uint8_t  sub;        /* sous-pas par point                    */
    bool     zero_ic;    /* conditions initiales nulles           */
    uint8_t  nprobe;
    uint8_t  probe[3];   /* nœuds observés                        */
    real    *out;        /* npts * nprobe valeurs                 */
    bool   (*progress)(uint16_t done, uint16_t total); /* false = annuler */
} tran_t;

int  mna_tran(const net_t *net, tran_t *tr);

/* --- Analyse fréquentielle (Bode) ------------------------------------ */
typedef struct {
    real fmin, fmax;
    uint16_t npts;
    uint8_t  probe;      /* nœud de sortie                        */
    real    *mag_db;     /* npts                                  */
    real    *phase_deg;  /* npts                                  */
    bool   (*progress)(uint16_t done, uint16_t total);
} ac_t;

/* L'entrée est le premier GBF (ou à défaut la première source de tension),
 * excitée avec une amplitude de 1. Retourne MNA_ERR_SIZE s'il n'y a aucune source. */
int  mna_ac(const net_t *net, ac_t *ac);

#endif
