# CircSim

Simulateur de circuits électroniques pour TI-83 Premium CE et TI-84 Plus CE, écrit en C.

On dessine le circuit à l'écran (résistances, sources continues, GBF, sources de courant, condensateurs, bobines, AOP), puis CircSim le résout avec un moteur MNA : point de fonctionnement, régime transitoire, diagramme de Bode. Il peut aussi rédiger la résolution comme on la ferait sur une copie, en choisissant la méthode la plus courte (loi d'Ohm, diviseur de tension ou de courant, Millman, Thévenin…) plutôt qu'une inversion de matrice.

## Fonctions

- **Édition** : grille 32 × 24, zoom +/−, noms personnalisés pour les composants, les tensions, les courants et les nœuds.
- **Simulation numérique** : point de fonctionnement (tensions, courants, puissances), transitoire (méthode des trapèzes), réponse fréquentielle en gain et en phase.
- **Calcul à la main**
  - *Continu* : recherche d'une grandeur ou d'une inconnue (R, E…) à partir d'une condition sur une tension, un courant ou une puissance. La méthode rapide est affichée en tête, suivie du détail des étapes.
  - *Thévenin* : Eth, Rth, figures du découpage en sous-circuits, puissance maximale.
  - *RC / RL* : constante de temps, u(t) et i(t).
  - *Sinusoïdal* : impédances complexes, fonction de transfert, fréquence de coupure, recherche d'une valeur pour un gain ou une fc donnés.
- **13 modèles** prêts à l'emploi : diviseur, pont, Millman, filtres RC / RL, RLC série, montages à AOP…

| Calcul détaillé | Thévenin | Sinusoïdal |
|---|---|---|
| ![](docs/calcul-detaille.png) | ![](docs/thevenin.png) | ![](docs/sinusoidal.png) |

## Installation sur la calculatrice

Prérequis : OS 5.5 ou plus récent avec [arTIfiCE](https://yvantt.github.io/arTIfiCE/), et les [bibliothèques C du CE](https://github.com/CE-Programming/libraries/releases) (clibs).

1. Compiler (voir plus bas) ou récupérer les trois fichiers de la [dernière release](https://github.com/walid-smihi/CircSim/releases/latest) : `CIRCSIM.8xp`, `CIRCSIM.8xp.0.8xv`, `CIRCSIM.8xp.1.8xv`.
2. Les envoyer avec TI Connect CE ou WebTILP. Les deux AppVars se rangent en archive ; seul le lanceur (moins de 1 Ko) reste en RAM.
3. Lancer arTIfiCE, puis choisir `CIRCSIM`.

Le programme a besoin d'environ 110 Ko de RAM libre au lancement. Le circuit en cours est sauvegardé dans l'AppVar `CircSim`.

## Compilation

Avec la toolchain [CEdev](https://github.com/CE-Programming/toolchain) v15 :

```sh
make
```

Le binaire dépassant 64 Ko, CEdev le découpe automatiquement en un lanceur et deux AppVars (`bin/`).

### Tests sur PC

Le moteur MNA et le moteur de rédaction se compilent avec gcc. `host/` contient un faux `graphx` qui fait tourner l'interface hors calculatrice et enregistre des captures d'écran.

```sh
make -f host.mk test       # tests du MNA et des étapes de calcul
make -f host.mk build/host # banc d'essai de l'interface
./build/host "2nd 1 enter !" capture
```

## Organisation du code

| Fichier | Rôle |
|---|---|
| `src/mna.c` | Analyse nodale modifiée : continu, transitoire, alternatif complexe, factorisation LU |
| `src/circuit.c` | Grille, composants, construction des nœuds (union-find) |
| `src/steps.c` | Rédaction du calcul : réduction série/parallèle, recherche de la méthode la plus courte (Dijkstra sur des règles pondérées), Thévenin, RC/RL, sinusoïdal |
| `src/app.c` | Interface : éditeur, menus, courbes, écrans de calcul, modèles |
| `src/main_ce.c` | Clavier et sauvegarde propres à la calculatrice |

## Limites

- 60 composants et 28 nœuds au maximum.
- Calculs en flottants 32 bits (environ 7 chiffres significatifs).
- AOP idéal (gain de 10⁵), sans saturation.
- Pas encore de transistors ni de diodes.

## Licence

MIT, voir [LICENSE](LICENSE).
