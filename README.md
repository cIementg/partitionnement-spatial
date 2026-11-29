# Partitionnement spatial pour les jeux vidéo

Implémentation en C99/C11 et comparaison de plusieurs structures de
partitionnement spatial dans un monde 2D : recherche des objets dans une zone
(rectangle ou disque), k plus proches voisins, détection de toutes les paires
en collision et mise à jour quand les objets bougent.

Structures implémentées :

| Structure | Fichier | Idée |
|---|---|---|
| Force brute | [src/naive.c](src/naive.c) | référence, tout est testé contre tout |
| Grille uniforme | [src/grid.c](src/grid.c) | grille bornée au monde, stockage compact (CSR) |
| Spatial hashing | [src/spatial_hash.c](src/spatial_hash.c) | grille infinie hachée dans une table de taille ~2n (Teschner 2003) |
| Quadtree | [src/quadtree.c](src/quadtree.c) | quadtree région, objets étendus stockés dans le plus petit nœud qui les contient, mise à jour incrémentale |
| kd-tree | [src/kdtree.c](src/kdtree.c) | coupe à la médiane (Bentley 1975), refit + reconstruction adaptative |
| Sweep and Prune | [src/sap.c](src/sap.c) | tri sur l'axe x, tri par insertion exploitant la cohérence temporelle (I-COLLIDE) |

## Compilation et utilisation

Prérequis : `gcc` et `make` (sous Windows : MinGW-w64, `mingw32-make`).

```bash
make            # ou mingw32-make sous Windows
./tests_run     # vérifie toutes les structures contre la force brute
./bench         # campagne complète -> results.csv (quelques minutes)
./bench --quick # version courte
./plot results/results.csv docs/plots   # graphiques SVG
./visu all 800 clustered variable docs/img   # visualisations SVG
```

Options de `bench` : `--out fichier.csv`, `--frames F` (nombre d'images de la
simulation dynamique, 60 par défaut), `--only nom` (une seule structure).
`visu <structure|all> [n] [uniform|clustered] [homogeneous|variable] [dossier] [images]`.

## Organisation du code

```
include/common.h   types (Object, World, AABB), listes dynamiques, tests géométriques, tas k-NN
include/index.h    interface commune (table de fonctions) de toutes les structures
include/world.h    génération des scènes et simulation du mouvement
src/*.c            une structure par fichier
tests/tests.c      tests de correction
tools/bench.c      mesures de performance
tools/visu.c       visualisation SVG
tools/plot.c       tracé des courbes
results/           résultats bruts (CSV + journal)
docs/              graphiques et visualisations
```

Toutes les structures implémentent la même interface :

```c
typedef struct {
    const char *name;
    void *(*create)(const World *w);
    void (*destroy)(void *self);
    void (*build)(void *self, const World *w);
    void (*update)(void *self, const World *w);
    void (*query_rect)(void *self, const World *w, AABB rect, IdList *out);
    void (*query_circle)(void *self, const World *w, float cx, float cy, float rad, IdList *out);
    int  (*knn)(void *self, const World *w, float px, float py, int k, int *out);
    void (*pairs)(void *self, const World *w, PairList *out);
    size_t (*memory)(const void *self);
    void (*draw_svg)(const void *self, const World *w, FILE *f, float scale);
} IndexVTable;
```

Les structures ne stockent que des indices d'objets ; les positions restent
dans le tableau du monde. Le benchmark et les tests manipulent donc toutes les
structures de la même manière.

### Modèle de scène

- Les objets sont des **disques** (centre, rayon, vitesse). Deux objets se
  touchent si `distance(centres) < r1 + r2` (test strict, identique partout).
- Le k-NN utilise la distance au **centre** des objets ; en cas d'égalité,
  le plus petit identifiant gagne, ce qui rend les résultats comparables.
- La surface du monde est proportionnelle à n (400 unités² par objet) : la
  **densité moyenne est constante** quand n augmente.
- **Répartition** : `uniform` (uniforme) ou `clustered` (n/1000 amas
  gaussiens, au moins 4, écart-type = 2 % du côté du monde).
- **Taille** : `homogeneous` (rayon 2) ou `variable` (rayon de 1 à 32,
  `r = 1 + 31 u^10` : beaucoup de petits objets et quelques très gros).
- **Dynamique** : vitesses aléatoires jusqu'à 60 unités/s, pas de 1/60 s,
  rebond sur les bords.

## Validation

`tests_run` génère des scènes de 1, 7, 300 et 2500 objets dans les 4
configurations, et compare pour chaque structure, avec la force brute, les
résultats de 40 requêtes rectangle, 40 requêtes disque (y compris hors du
monde), 40 k-NN (k = 1, 8, 50) et la liste complète des paires (sans
doublons). Le contrôle est refait pendant 40 images de simulation à grande
vitesse pour valider les mises à jour. Toutes les structures passent.

Les tests ont permis de trouver un vrai bug du quadtree : un gros objet qui
dépasse du bord du monde était descendu dans un enfant de la racine alors
que sa boîte n'y était pas contenue, et devenait invisible aux requêtes.

## Complexité théorique

Notations : n objets, k résultats, c = nombre moyen de cellules couvertes par
un objet, m = nombre moyen d'objets par cellule, P = paires en collision.

| | Construction | Requête zone | k-NN | Toutes les paires | Mise à jour | Mémoire |
|---|---|---|---|---|---|---|
| Force brute | O(1) | O(n) | O(n log k) | O(n²) | O(1) | O(1) |
| Grille uniforme | O(nc + C) | O(cellules × m) | O(anneaux × m) | O(n c m) | rebuild O(nc + C) | O(nc + C), C = nb cellules |
| Spatial hash | O(nc + T) | O(cellules × m') | O(anneaux × m') | O(n c m') | rebuild O(nc + T) | O(nc + T), T ≈ 2n |
| Quadtree | O(n log n) | O(log n + k) + objets bloqués en haut | O(log n + k) | O(n log n + P) | O(objets ayant changé de nœud × log n) | O(n) |
| kd-tree | O(n log n) | O(√n + k) pire cas | O(log n + k) en moyenne | O(n log n + P) | refit O(n) | O(n) |
| Sweep and Prune | O(n log n) | O(log n + bande en x) | O(log n + bande) | O(n + chevauchements en x) | O(n + échanges) | O(n) |

Pour la grille, à densité constante et cellule bien dimensionnée, c et m sont
des constantes : requêtes en O(1) (taille fixe) et paires en O(n). m' est plus
grand que m car plusieurs cellules partagent un seau de hachage.

## Résultats

Machine : Windows 11, gcc 16.1 `-O2`, un seul thread. Requêtes : rectangle
80 × 80, disque de rayon 45, k = 8 ; 2000 requêtes centrées près d'objets
(comme une IA qui cherche autour d'elle). Simulation dynamique sur 60 images.
Construction : meilleur temps sur plusieurs essais. Données brutes :
[results/results.csv](results/results.csv).

### n = 50 000 objets

**Uniforme, tailles homogènes** (3 151 paires)

| Structure | Construction (ms) | Mémoire (Ko) | Rectangle (µs) | Disque (µs) | 8-NN (µs) | Paires (ms) | Mise à jour (ms) | Image dyn. (ms) |
|---|---|---|---|---|---|---|---|---|
| naive | 0 | 0 | 344 | 49 | 101 | 1429 | 0 | – |
| grid | 1.61 | 2240 | **0.87** | 1.44 | **1.15** | 1.91 | 1.67 | 3.61 |
| spatial_hash | 1.75 | 1523 | 4.79 | 4.10 | 3.86 | 3.33 | 1.88 | 5.32 |
| quadtree | 4.73 | 1613 | 3.59 | 2.02 | 4.41 | 2.00 | **0.50** | **2.62** |
| kdtree | 8.83 | 1956 | 0.88 | **0.96** | 1.39 | **1.17** | 2.16 | 4.00 |
| sweep_prune | 5.70 | **391** | 7.86 | 2.63 | 9.94 | 12.03 | 0.58 | 12.78 |

**Uniforme, tailles variables** (25 615 paires)

| Structure | Construction (ms) | Mémoire (Ko) | Rectangle (µs) | Disque (µs) | 8-NN (µs) | Paires (ms) | Mise à jour (ms) | Image dyn. (ms) |
|---|---|---|---|---|---|---|---|---|
| naive | 0 | 0 | 353 | 50 | 100 | 1433 | 0 | – |
| grid | 1.57 | 1589 | **1.04** | 1.40 | **1.34** | 4.17 | 1.64 | 5.75 |
| spatial_hash | 2.05 | 1683 | 2.69 | 2.53 | 2.38 | 6.07 | 2.08 | 8.12 |
| quadtree | 4.62 | 1613 | 5.61 | 2.88 | 5.32 | 3.92 | **0.52** | **4.46** |
| kdtree | 9.04 | 1956 | 1.02 | **1.16** | 1.40 | **2.58** | 2.23 | 5.36 |
| sweep_prune | 5.76 | **391** | 10.76 | 3.99 | 12.50 | 23.86 | 0.58 | 25.54 |

**En amas, tailles homogènes** (16 999 paires)

| Structure | Construction (ms) | Mémoire (Ko) | Rectangle (µs) | Disque (µs) | 8-NN (µs) | Paires (ms) | Mise à jour (ms) | Image dyn. (ms) |
|---|---|---|---|---|---|---|---|---|
| naive | 0 | 0 | 351 | 52 | 99 | 1440 | 0 | – |
| grid | 1.62 | 2242 | 2.75 | 3.35 | **1.24** | 3.66 | 1.66 | 5.11 |
| spatial_hash | 1.76 | 1525 | 7.40 | 7.32 | 2.50 | 4.78 | 2.07 | 7.05 |
| quadtree | 4.74 | 1101 | 5.32 | 3.94 | 4.61 | 3.90 | **0.77** | **4.85** |
| kdtree | 8.74 | 1956 | **1.92** | **2.18** | 1.46 | **2.70** | 2.41 | 6.11 |
| sweep_prune | 5.64 | **391** | 13.32 | 4.86 | 8.02 | 17.48 | 0.62 | 18.33 |

**En amas, tailles variables** (145 130 paires) - le cas le plus défavorable

| Structure | Construction (ms) | Mémoire (Ko) | Rectangle (µs) | Disque (µs) | 8-NN (µs) | Paires (ms) | Mise à jour (ms) | Image dyn. (ms) |
|---|---|---|---|---|---|---|---|---|
| naive | 0 | 0 | 360 | 51 | 101 | 1443 | 0 | – |
| grid | 1.56 | 1581 | 3.46 | 3.46 | 1.56 | 9.98 | 1.63 | 10.86 |
| spatial_hash | 2.02 | 1682 | 5.27 | 4.87 | 2.08 | 11.32 | 2.16 | 13.44 |
| quadtree | 4.57 | 1101 | 7.38 | 4.89 | 6.22 | 9.05 | **0.78** | **10.20** |
| kdtree | 8.66 | 1956 | **2.64** | **3.09** | **1.47** | **7.08** | 2.21 | 10.89 |
| sweep_prune | 5.64 | **391** | 17.73 | 7.62 | 11.70 | 40.18 | 0.66 | 40.84 |

« Image dyn. » = mise à jour + détection de toutes les paires, moyenne sur 60
images. Pour la force brute au-delà de 10 000 objets, la simulation dynamique
n'est pas mesurée (plus d'une seconde par image).

### Évolution avec n

Les graphiques sont en échelle log-log : une pente de 1 signifie un coût
linéaire, une pente de 0 un coût constant.

| | Uniforme / homogène | En amas / tailles variables |
|---|---|---|
| Toutes les paires | ![](docs/plots/pairs_ms_uniform_homogeneous.svg) | ![](docs/plots/pairs_ms_clustered_variable.svg) |
| Requête rectangle | ![](docs/plots/rect_us_uniform_homogeneous.svg) | ![](docs/plots/rect_us_clustered_variable.svg) |
| 8 plus proches voisins | ![](docs/plots/knn_us_uniform_homogeneous.svg) | ![](docs/plots/knn_us_clustered_variable.svg) |
| Construction | ![](docs/plots/build_ms_uniform_homogeneous.svg) | ![](docs/plots/build_ms_clustered_variable.svg) |
| Mise à jour par image | ![](docs/plots/update_ms_uniform_homogeneous.svg) | ![](docs/plots/update_ms_clustered_variable.svg) |
| Image dynamique complète | ![](docs/plots/frame_ms_uniform_homogeneous.svg) | ![](docs/plots/frame_ms_clustered_variable.svg) |
| Mémoire | ![](docs/plots/mem_kb_uniform_homogeneous.svg) | ![](docs/plots/mem_kb_clustered_variable.svg) |

Tous les graphiques (4 scénarios × 8 métriques) sont dans [docs/plots](docs/plots).

### Théorie contre mesures

Pentes mesurées en log-log entre n = 5 000 et n = 50 000, scène uniforme et
homogène (densité constante, donc taille des résultats constante) :

| Structure | Requête rectangle | k-NN | Paires | Construction | Théorie attendue |
|---|---|---|---|---|---|
| naive | 0.91 | 0.92 | **2.01** | – | O(n) / O(n) / O(n²) |
| grid | **0.03** | 0.02 | 1.08 | 1.02 | O(1) / O(1) / O(n) / O(n) |
| spatial_hash | 0.07 | 0.05 | 1.09 | 1.03 | O(1) / O(1) / O(n) / O(n) |
| quadtree | 0.37 | 0.26 | 1.15 | 1.13 | O(log n) / O(log n) / O(n log n) / O(n log n) |
| kdtree | 0.11 | 0.06 | 0.99 | 1.08 | O(log n) / O(log n) / O(n log n) / O(n log n) |
| sweep_prune | **0.51** | 0.44 | **1.41** | 1.09 | O(√n) / O(√n) / O(n√n) / O(n log n) |

Le nombre de paires croît comme n (pente 1.07), conformément à la densité
constante.

- **Force brute** : pentes 1 et 2, exactement la théorie.
- **Grille et hash** : requêtes en temps constant, paires et construction
  linéaires. C'est le comportement idéal à densité constante.
- **kd-tree** : la pente de 0.06 à 0.11 correspond bien à un log n (log n ne
  varie que de 12 à 16 sur l'intervalle). Les paires sont quasi linéaires grâce
  à l'auto-traversée simultanée.
- **Sweep and Prune** : la pente de 0.5 pour les requêtes et de 1.4 pour les
  paires se vérifie précisément. À densité constante, un objet chevauche sur
  l'axe x une bande de hauteur égale au côté du monde, soit O(√n) objets. Le
  balayage 1D devient donc O(n√n). SAP n'est pas fait pour les grandes scènes
  denses projetées sur un seul axe.
- **Quadtree** : la pente de 0.37 est plus forte que le log n attendu. C'est la
  limite connue de la variante « objet stocké dans le plus petit nœud qui le
  contient ». Les objets à cheval sur une ligne de découpe restent bloqués en
  haut de l'arbre. À la racine, ils sont environ n × 4r / côté, donc O(√n), et
  chaque requête doit les tester. Un *loose quadtree* (nœuds agrandis d'un
  facteur 2) éliminerait cet effet.
- **Scènes en amas** : la densité locale n'est pas constante avec n (4 amas
  fixes en dessous de 4 000 objets, puis n/1000 amas), d'où des pentes
  inférieures à 1. On compare donc les structures à n fixé.

## Visualisations

Générées par `visu` (800 objets en amas de tailles variables, puis 1500 objets
uniformes). Objets gris, collisions en rouge, requête rectangle en bleu avec
ses résultats entourés de vert, et les 8 plus proches voisins d'un point en
orange.

| Grille uniforme | Spatial hash (couleur = seau) | Quadtree |
|---|---|---|
| ![](docs/img/grid_clustered_variable.svg) | ![](docs/img/spatial_hash_clustered_variable.svg) | ![](docs/img/quadtree_clustered_variable.svg) |

| kd-tree (plans de coupe en rouge, feuilles en orange) | Sweep and Prune (intervalles en x sous la scène) |
|---|---|
| ![](docs/img/kdtree_clustered_variable.svg) | ![](docs/img/sweep_prune_clustered_variable.svg) |

On voit bien sur le quadtree que les gros objets et ceux qui chevauchent les
lignes de découpe restent dans les grands nœuds, et que la subdivision suit
les amas. Le kd-tree, lui, s'adapte à la densité grâce à la coupe à la
médiane : toutes ses feuilles ont le même nombre d'objets.

## Analyse

### Nombre d'objets

En dessous de ~1 000 objets, tout se vaut : la force brute ne coûte que
0.5 ms pour toutes les paires à 1 000 objets, et les structures sont dans un
rapport de 2 à 3 entre elles. Au-delà de quelques milliers d'objets, la force
brute devient inutilisable (1.4 s pour les paires à 50 000), alors que les
structures restent sous 12 ms (hors Sweep and Prune, jusqu'à 40 ms dans le
pire scénario).

### Répartition

- La **grille** est la plus sensible aux amas. Ses cellules ont une taille
  fixe : dans un amas, une cellule contient beaucoup d'objets. La requête
  rectangle passe de 0.87 µs (uniforme) à 2.75 µs (amas), et jusqu'à 7.5 µs à
  5 000 objets, quand les amas sont les plus denses (9.6 µs avec des tailles
  variables). Dans les zones vides, la
  grille gaspille de la mémoire (cellules vides).
- Le **kd-tree** coupe à la médiane : il s'adapte à la densité et reste le
  plus rapide en requêtes de zone dans les amas (1.9 µs contre 2.75 µs).
- Le **quadtree** se subdivise aussi plus finement dans les amas et sa mémoire
  diminue (1 101 Ko contre 1 613 Ko) car les zones vides ne sont pas
  découpées.

### Taille des objets

Les tailles très variables (rayon de 1 à 32) pénalisent :
- la **grille et le hash**, dont la cellule est dimensionnée sur le rayon
  moyen. Un gros objet est inscrit dans des dizaines de cellules et rend les
  cellules voisines très chargées. Le temps des paires double (1.9 → 4.2 ms) ;
- le **Sweep and Prune** : les requêtes doivent remonter de 2 × r_max sur
  l'axe trié, et les gros intervalles chevauchent beaucoup d'autres ;
- le **quadtree** : les gros objets restent bloqués près de la racine et sont
  testés par presque toutes les requêtes (5.6 µs contre 3.6 µs).

Le **kd-tree**, qui partitionne les centres et englobe les objets avec des
boîtes (comme une BVH), est le moins affecté : 1.17 → 2.58 ms pour les paires,
un ratio qui suit simplement le nombre de paires (×8).

### Scène statique ou dynamique

- Le **quadtree** a la mise à jour la moins chère (0.5 ms pour 50 000 objets,
  3 fois moins qu'une reconstruction de grille). Il ne déplace que les objets
  qui changent de nœud. En dynamique, c'est lui qui a le meilleur coût par image
  dans les 4 scénarios à 50 000 objets.
- Le **Sweep and Prune** profite aussi de la cohérence temporelle : son tri par
  insertion sur une liste presque triée coûte 0.6 ms, 10 fois moins que le tri
  initial (5.7 ms). Mais ses paires sont lentes à cette échelle.
- La **grille** et le **hash** se reconstruisent à chaque image. C'est simple et
  le coût est prévisible (linéaire, ~1.7 ms à 50 000), sans dégradation au fil
  du temps.
- Le **kd-tree** fait un refit O(n), mais ses boîtes grossissent quand les
  objets bougent. Les feuilles se chevauchent et les paires ralentissent
  (1.2 ms en statique, 1.8 ms en moyenne en dynamique). Sans reconstruction, la
  dégradation était forte : 9.7 ms par image en amas, contre environ 6 ms
  avec reconstruction. Nous
  reconstruisons donc automatiquement quand l'aire cumulée des feuilles a
  doublé. La construction a aussi été accélérée (26 ms → 8.8 ms) en ne
  calculant les boîtes qu'une fois, par un refit final.

### Mémoire

- Le **Sweep and Prune** est le plus compact : 8 octets par objet.
- Le **kd-tree** et le **quadtree** sont en O(n). Pour le quadtree, la mémoire
  s'adapte à la distribution.
- La **grille** dépend de la surface du monde : (nombre de cellules) + (n × c).
  Ici elle est bornée à 4 cellules par objet, mais dans un grand monde
  peu peuplé elle exploserait. Le **hash** résout ce problème : sa mémoire ne
  dépend que de n, au prix de collisions de hachage. Le monde compte environ
  3 cellules par seau, donc une requête teste aussi des objets d'autres
  cellules, et chaque cellule demande un accès mémoire aléatoire. Les requêtes
  sont donc plus lentes que sur la grille (4.8 µs contre 0.9 µs).

## Conclusion : quelle structure pour quel jeu ?

| Type de jeu / scène | Structure conseillée | Pourquoi |
|---|---|---|
| Shoot'em up, bullet hell, particules (beaucoup d'objets de même taille, tout bouge) | **Grille uniforme** | requêtes O(1), reconstruction linéaire triviale, pas de dégradation ; la meilleure en uniforme/homogène |
| Monde ouvert très grand, ou non borné (MMO, exploration, sandbox) | **Spatial hash** | mémoire en O(n) indépendante de la taille du monde, même code que la grille |
| RTS, foules, IA « ennemis à portée » (unités groupées, qui bougent toutes un peu) | **Quadtree** (idéalement *loose*) | mise à jour incrémentale très peu chère, s'adapte aux amas ; meilleur coût par image en dynamique |
| Décor statique (collisions contre le niveau, rendu / frustum culling, requêtes de visibilité) | **kd-tree / BVH** | construit une fois ; requêtes de zone et k-NN les plus rapides, robuste aux tailles très variables |
| Objets de tailles très différentes (vaisseaux + astéroïdes + projectiles) | **kd-tree / BVH** | les boîtes englobantes absorbent les gros objets ; les grilles et le quadtree s'effondrent |
| Petites scènes (< 1 000 objets) avec forte cohérence temporelle, physique 3D classique | **Sweep and Prune** | mise à jour quasi gratuite, mémoire minimale ; à éviter sur de grandes scènes denses (O(n√n)) |
| Moins de quelques centaines d'objets | **Force brute** | quelques dixièmes de ms : la simplicité l'emporte |

En pratique, les moteurs combinent souvent deux structures : une BVH statique
pour le décor et une grille (ou un hash) reconstruite à chaque image pour les
objets dynamiques. Les petits objets rapides vont dans la grille, les rares
objets géants dans une liste testée à part.

## Limites et pistes

- Quadtree : passer à un *loose quadtree* pour supprimer le coût en O(√n) des
  objets bloqués près de la racine, et fusionner les nœuds devenus vides.
- Grille / hash : choisir la taille de cellule automatiquement. On pourrait
  aussi utiliser une grille hiérarchique (plusieurs niveaux de cellules) pour
  les tailles très variables.
- SAP : choisir l'axe de plus grande variance, ou faire un SAP sur deux axes.
- Parallélisation : la détection des paires sur la grille et le kd-tree se
  parallélise naturellement par objet. La construction parallèle de BVH ou de
  kd-tree via les codes de Morton est décrite par Karras (2012).
- Mesures sur un seul cœur et une seule machine ; les écarts de moins de 20 %
  ne sont pas significatifs.

## Références

- J. L. Bentley (1975), *Multidimensional binary search trees used for associative searching*.
- R. A. Finkel, J. L. Bentley (1974), *Quad trees: a data structure for retrieval on composite keys*.
- J. D. Cohen, M. C. Lin, D. Manocha, M. Ponamgi (1995), *I-COLLIDE: an interactive and exact collision detection system for large-scale environments*.
- M. Teschner et al. (2003), *Optimized Spatial Hashing for Collision Detection of Deformable Objects*.
- T. Karras (2012), *Maximizing Parallelism in the Construction of BVHs, Octrees, and k-d Trees*.
