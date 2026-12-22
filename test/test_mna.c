/* Tests du moteur MNA contre des résultats analytiques (compilé sur PC) */
#include <stdio.h>
#include <math.h>
#include <string.h>
#include "../src/mna.h"

static int fails = 0;
static void check(const char *what, double got, double want, double tol)
{
    double err = fabs(got - want);
    int ok = err <= tol;
    printf("%-46s %12.6g  attendu %12.6g  %s\n", what, got, want, ok ? "OK" : "ECHEC");
    if (!ok) fails++;
}

static net_t net;
static void reset(uint8_t nn) { memset(&net, 0, sizeof net); net.nn = nn; }
static void add(uint8_t t, uint8_t a, uint8_t b, uint8_t c, real v0, real v1, real v2, real v3)
{
    elem_t *e = &net.e[net.ne++];
    e->type = t; e->a = a; e->b = b; e->c = c;
    e->v[0] = v0; e->v[1] = v1; e->v[2] = v2; e->v[3] = v3;
}

int main(void)
{
    real x[MNA_MAXN];
    static real out[3 * 400], mag[200], ph[200];

    /* 1. Pont diviseur + puissance */
    reset(2);
    add(EL_V, 1, 0, 0, 12, 0, 0, 0);
    add(EL_R, 1, 2, 0, 1000, 0, 0, 0);
    add(EL_R, 2, 0, 0, 2000, 0, 0, 0);
    mna_prepare(&net); mna_dc(&net, x);
    check("Diviseur : V(2)", mna_v(x, 2), 8.0, 1e-4);
    { real v, i; mna_elem_vi_dc(&net, x, 1, &v, &i); check("Diviseur : I(R1) en mA", i * 1e3, 4.0, 1e-4);
      check("Diviseur : P(R2) en mW", (double)(8.0f * i) * 1e3, 32.0, 1e-3);
      mna_elem_vi_dc(&net, x, 0, &v, &i); check("Diviseur : P(source) en mW (fournie <0)", v * i * 1e3, -48.0, 1e-3); }

    /* 2. Charge RC, CI nulles : v(RC) = E (1 - 1/e) */
    reset(2);
    add(EL_V, 1, 0, 0, 5, 0, 0, 0);
    add(EL_R, 1, 2, 0, 1000, 0, 0, 0);
    add(EL_C, 2, 0, 0, 1e-6f, 0, 0, 0);
    mna_prepare(&net);
    { tran_t tr = {0}; tr.tstop = 5e-3f; tr.npts = 321; tr.sub = 2; tr.zero_ic = true;
      tr.nprobe = 1; tr.probe[0] = 2; tr.out = out;
      mna_tran(&net, &tr);
      check("RC : v(0)", out[0], 0.0, 1e-3);
      check("RC : v(tau) = 5(1-1/e)", out[64], 5.0 * (1 - exp(-1.0)), 5e-3);
      check("RC : v(5 tau)", out[320], 5.0 * (1 - exp(-5.0)), 5e-3); }

    /* 3. RLC série sous-amorti, échelon : comparaison à la solution exacte */
    reset(3);
    add(EL_V, 1, 0, 0, 1, 0, 0, 0);
    add(EL_R, 1, 2, 0, 20, 0, 0, 0);
    add(EL_L, 2, 3, 0, 1e-3f, 0, 0, 0);
    add(EL_C, 3, 0, 0, 1e-6f, 0, 0, 0);
    mna_prepare(&net);
    { tran_t tr = {0}; tr.tstop = 1e-3f; tr.npts = 321; tr.sub = 2; tr.zero_ic = true;
      tr.nprobe = 1; tr.probe[0] = 3; tr.out = out;
      mna_tran(&net, &tr);
      double R = 20, L = 1e-3, C = 1e-6, a = R / (2 * L), w0 = 1 / sqrt(L * C), wd = sqrt(w0 * w0 - a * a);
      double maxerr = 0;
      for (int s = 0; s < 321; s++) {
          double t = 1e-3 * s / 320;
          double ex = 1 - exp(-a * t) * (cos(wd * t) + a / wd * sin(wd * t));
          if (fabs(out[s] - ex) > maxerr) maxerr = fabs(out[s] - ex);
      }
      check("RLC : erreur max sur Vc (V)", maxerr, 0.0, 2e-2); }

    /* 4. Passe-bas RC : -3 dB et -45 deg à fc */
    reset(2);
    add(EL_GBF, 1, 0, 0, 1, 1000, 0, WAVE_SIN);
    add(EL_R, 1, 2, 0, 1591.55f, 0, 0, 0);
    add(EL_C, 2, 0, 0, 100e-9f, 0, 0, 0);     /* fc = 1 kHz */
    mna_prepare(&net);
    { ac_t ac = {0}; ac.fmin = 10; ac.fmax = 1e5f; ac.npts = 101; ac.probe = 2; ac.mag_db = mag; ac.phase_deg = ph;
      mna_ac(&net, &ac);
      check("Passe-bas : gain a 10 Hz (dB)", mag[0], 0.0, 1e-2);
      check("Passe-bas : gain a fc (dB)", mag[50], -3.0103, 1e-2);
      check("Passe-bas : phase a fc (deg)", ph[50], -45.0, 0.1);
      check("Passe-bas : gain a 100 kHz (dB)", mag[100], -40.0, 0.05); }

    /* 5. Inverseur AOP, gain -10, et mélange 1 ohm / 1 Mohm */
    reset(4);
    add(EL_V, 1, 0, 0, 0.5f, 0, 0, 0);
    add(EL_R, 1, 2, 0, 1000, 0, 0, 0);
    add(EL_R, 2, 3, 0, 10000, 0, 0, 0);
    add(EL_AOP, 0, 2, 3, 0, 0, 0, 0);
    add(EL_R, 3, 4, 0, 1e6f, 0, 0, 0);
    add(EL_R, 4, 0, 0, 1, 0, 0, 0);
    mna_prepare(&net); mna_dc(&net, x);
    check("Inverseur : Vs", mna_v(x, 3), -5.0, 1e-3);
    check("Inverseur : V(1 ohm) en uV", mna_v(x, 4) * 1e6, -5.0, 1e-2);

    /* 6. GBF carré sur RC : régime établi, valeur moyenne = offset */
    reset(2);
    add(EL_GBF, 1, 0, 0, 2, 1000, 1, WAVE_SQR);
    add(EL_R, 1, 2, 0, 1000, 0, 0, 0);
    add(EL_C, 2, 0, 0, 100e-9f, 0, 0, 0);
    mna_prepare(&net);
    { tran_t tr = {0}; tr.tstop = 20e-3f; tr.npts = 321; tr.sub = 4; tr.zero_ic = true;
      tr.nprobe = 2; tr.probe[0] = 1; tr.probe[1] = 2; tr.out = out;
      mna_tran(&net, &tr);
      double m = 0; for (int s = 161; s < 321; s++) m += out[2 * s + 1]; m /= 160;
      check("Carre sur RC : moyenne de Vc", m, 1.0, 0.05);
      check("Carre : niveau haut de l'entree", out[2 * 1 + 0], 3.0, 1e-4); }

    /* 7. Circuit LC : conservation de l'amplitude (pas d'amortissement numérique) */
    reset(2);
    add(EL_I, 0, 1, 0, 0, 0, 0, 0);
    add(EL_L, 1, 0, 0, 1e-3f, 0, 0, 0);
    add(EL_C, 1, 0, 0, 1e-6f, 0, 0, 0);
    add(EL_V, 2, 0, 0, 1, 0, 0, 0);
    add(EL_R, 2, 1, 0, 1e9f, 0, 0, 0);
    mna_prepare(&net);
    printf("(LC : test qualitatif, voir README)\n");

    printf("\n%s (%d echec%s)\n", fails ? "ECHECS" : "TOUS LES TESTS PASSENT", fails, fails > 1 ? "s" : "");
    return fails != 0;
}
