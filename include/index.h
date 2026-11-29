/*
 * index.h - interface commune à toutes les structures de partitionnement.
 *
 * Chaque structure fournit une table de fonctions (vtable). Le monde est
 * passé à chaque appel : les structures ne stockent que des indices
 * d'objets, jamais de copie des positions.
 */
#ifndef INDEX_H
#define INDEX_H

#include <stdio.h>
#include "common.h"

typedef struct {
    const char *name;
    void *(*create)(const World *w);
    void (*destroy)(void *self);
    /* construction complète à partir des positions courantes */
    void (*build)(void *self, const World *w);
    /* mise à jour après déplacement des objets */
    void (*update)(void *self, const World *w);
    /* objets intersectant un rectangle / un disque */
    void (*query_rect)(void *self, const World *w, AABB rect, IdList *out);
    void (*query_circle)(void *self, const World *w, float cx, float cy,
                         float rad, IdList *out);
    /* k plus proches voisins (distance au centre), triés ; retourne le nombre */
    int (*knn)(void *self, const World *w, float px, float py, int k, int *out);
    /* toutes les paires d'objets en collision */
    void (*pairs)(void *self, const World *w, PairList *out);
    /* mémoire occupée par la structure (octets) */
    size_t (*memory)(const void *self);
    /* dessin optionnel de la structure en SVG (peut être NULL) */
    void (*draw_svg)(const void *self, const World *w, FILE *f, float scale);
} IndexVTable;

extern const IndexVTable NAIVE_INDEX;
extern const IndexVTable GRID_INDEX;
extern const IndexVTable HASH_INDEX;
extern const IndexVTable QUADTREE_INDEX;
extern const IndexVTable KDTREE_INDEX;
extern const IndexVTable SAP_INDEX;

extern const IndexVTable *const ALL_INDICES[];
extern const int NUM_INDICES;

const IndexVTable *index_by_name(const char *name);

#endif
