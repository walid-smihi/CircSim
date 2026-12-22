#include <stdio.h>
#include <string.h>
#include <math.h>
#include "../src/steps.h"
static netmap_t m;
static void reset(uint8_t nn){ memset(&m,0,sizeof m); m.net.nn=nn; }
static int add(uint8_t t,uint8_t a,uint8_t b,real v){ elem_t*e=&m.net.e[m.net.ne]; e->type=t;e->a=a;e->b=b;e->v[0]=v; return m.net.ne++; }
static void show(const char*title, sgoal_t g){
  mna_prepare(&m.net); steps_names(&m,NULL);
  int r=steps_solve(&m,&g);
  printf("\n===== %s (res=%d) =====\n",title,r);
  for(int i=0;i<st.n;i++){ static const char*k[]={"#","","=",">"}; printf("%s %s\n",k[st.kind[i]],st.pool+st.off[i]); }
}
static sgoal_t tg(int t){ sgoal_t g={0}; g.target=t; g.unknown=-1; g.cond_elem=-1; return g; }
int main(){
  /* 1. diviseur simple : E1 - R1 - A - R2 - masse ; cible R2 */
  reset(2); add(EL_V,1,0,12); add(EL_R,1,2,1000); int r2=add(EL_R,2,0,2000);
  show("Diviseur, I(R2)", tg(r2));
  /* 2. R1 puis R2//R3 */
  reset(2); add(EL_V,1,0,12); add(EL_R,1,2,1000); add(EL_R,2,0,2000); int r3=add(EL_R,2,0,2000);
  show("R1 + R2//R3, cible R3", tg(r3));
  /* 3. deux sources : E1-R1-A-R2-E2, R3 A-masse -> Millman */
  reset(3); add(EL_V,1,0,12); add(EL_R,1,2,1000); add(EL_V,3,0,5); add(EL_R,3,2,2000); r3=add(EL_R,2,0,1000);
  show("Deux sources, cible R3", tg(r3));
  /* 4. inverse : trouver R2 pour U(R2)=3 V */
  reset(2); add(EL_V,1,0,12); add(EL_R,1,2,1000); r2=add(EL_R,2,0,2000);
  { sgoal_t g=tg(-1); g.unknown=r2; g.cond_elem=r2; g.cond_type=COND_U; g.cond_val=3; show("Inverse R2 : U(R2)=3V", g); }
  /* 5. inverse : trouver E pour I(R3)=1mA dans R1 + R2//R3 */
  reset(2); int e=add(EL_V,1,0,12); add(EL_R,1,2,1000); add(EL_R,2,0,2000); r3=add(EL_R,2,0,2000);
  { sgoal_t g=tg(-1); g.unknown=e; g.cond_elem=r3; g.cond_type=COND_I; g.cond_val=1e-3f; show("Inverse E : I(R3)=1mA", g); }
  /* 6. pont de Wheatstone deseq : E-A ; A-R1-B ; A-R2-C ; B-R3-0 ; C-R4-0 ; B-R5-C */
  reset(3); add(EL_V,1,0,10); add(EL_R,1,2,1000); add(EL_R,1,3,2000); add(EL_R,2,0,3000); add(EL_R,3,0,1000); int r5=add(EL_R,2,3,500);
  show("Pont, cible R5", tg(r5));
  /* 7. puissance : trouver R2 pour P(R2)=10mW (E=12, R1=1k) -> 2 solutions */
  reset(2); add(EL_V,1,0,12); add(EL_R,1,2,1000); r2=add(EL_R,2,0,2000);
  { sgoal_t g=tg(-1); g.unknown=r2; g.cond_elem=r2; g.cond_type=COND_P; g.cond_val=10e-3f; show("Inverse R2 : P(R2)=10mW", g); }
  /* 8. inverse dans l'autre sens : R1 inconnue, U(R2)=3V (R2 oriente a l'envers) */
  reset(2); add(EL_V,1,0,12); int r1=add(EL_R,1,2,1000); r2=add(EL_R,0,2,2000);
  { sgoal_t g=tg(-1); g.unknown=r1; g.cond_elem=r2; g.cond_type=COND_U; g.cond_val=3; show("Inverse R1 : U(R2)=3V, R2 a l'envers", g); }
  return 0;
}
