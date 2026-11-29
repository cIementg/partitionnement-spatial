/*
 * common.h - types et utilitaires partagés par toutes les structures.
 *
 * Les objets sont des disques (centre + rayon). Deux objets sont en
 * collision si la distance entre leurs centres est strictement inférieure
 * à la somme des rayons.
 */
#ifndef COMMON_H
#define COMMON_H

#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef struct {
    float minx, miny, maxx, maxy;
} AABB;

typedef struct {
    float x, y;   /* centre */
    float vx, vy; /* vitesse (unités / s) */
    float r;      /* rayon */
} Object;

typedef struct {
    Object *obj;
    int n;
    float width, height;
    float rmax;  /* plus grand rayon */
    float rmean; /* rayon moyen */
} World;

typedef struct {
    int a, b; /* toujours a < b */
} Pair;

/* ---------- tableaux dynamiques ---------- */

typedef struct {
    int *data;
    int n, cap;
} IdList;

typedef struct {
    Pair *data;
    size_t n, cap;
} PairList;

void *xmalloc(size_t size);
void *xcalloc(size_t count, size_t size);
void *xrealloc(void *p, size_t size);

static inline void idlist_clear(IdList *l) { l->n = 0; }
static inline void idlist_push(IdList *l, int id)
{
    if (l->n == l->cap) {
        l->cap = l->cap ? l->cap * 2 : 64;
        l->data = (int *)xrealloc(l->data, (size_t)l->cap * sizeof(int));
    }
    l->data[l->n++] = id;
}
static inline void idlist_free(IdList *l)
{
    free(l->data);
    l->data = NULL;
    l->n = l->cap = 0;
}

static inline void pairlist_clear(PairList *l) { l->n = 0; }
static inline void pairlist_push(PairList *l, int a, int b)
{
    if (l->n == l->cap) {
        l->cap = l->cap ? l->cap * 2 : 256;
        l->data = (Pair *)xrealloc(l->data, l->cap * sizeof(Pair));
    }
    if (a > b) { int t = a; a = b; b = t; }
    l->data[l->n].a = a;
    l->data[l->n].b = b;
    l->n++;
}
static inline void pairlist_free(PairList *l)
{
    free(l->data);
    l->data = NULL;
    l->n = l->cap = 0;
}

/* ---------- géométrie ---------- */

static inline AABB obj_aabb(const Object *o)
{
    AABB b = { o->x - o->r, o->y - o->r, o->x + o->r, o->y + o->r };
    return b;
}

/* test large (<=) : sert à l'élagage, doit être conservatif */
static inline int aabb_overlap(AABB a, AABB b)
{
    return a.minx <= b.maxx && b.minx <= a.maxx &&
           a.miny <= b.maxy && b.miny <= a.maxy;
}

static inline int aabb_contains(AABB outer, AABB inner)
{
    return inner.minx >= outer.minx && inner.maxx <= outer.maxx &&
           inner.miny >= outer.miny && inner.maxy <= outer.maxy;
}

static inline AABB aabb_union(AABB a, AABB b)
{
    AABB r = { fminf(a.minx, b.minx), fminf(a.miny, b.miny),
               fmaxf(a.maxx, b.maxx), fmaxf(a.maxy, b.maxy) };
    return r;
}

static inline AABB aabb_empty(void)
{
    AABB r = { INFINITY, INFINITY, -INFINITY, -INFINITY };
    return r;
}

/* distance au carré entre un point et un rectangle (0 si dedans) */
static inline float dist2_point_aabb(float px, float py, AABB b)
{
    float dx = 0.0f, dy = 0.0f;
    if (px < b.minx) dx = b.minx - px; else if (px > b.maxx) dx = px - b.maxx;
    if (py < b.miny) dy = b.miny - py; else if (py > b.maxy) dy = py - b.maxy;
    return dx * dx + dy * dy;
}

static inline float dist2_points(float ax, float ay, float bx, float by)
{
    float dx = ax - bx, dy = ay - by;
    return dx * dx + dy * dy;
}

/* tests exacts (stricts) - utilisés par toutes les structures */
static inline int obj_collide(const Object *a, const Object *b)
{
    float rs = a->r + b->r;
    return dist2_points(a->x, a->y, b->x, b->y) < rs * rs;
}

static inline int obj_in_rect(const Object *o, AABB rect)
{
    return dist2_point_aabb(o->x, o->y, rect) < o->r * o->r ||
           (o->x >= rect.minx && o->x <= rect.maxx &&
            o->y >= rect.miny && o->y <= rect.maxy);
}

static inline int obj_in_circle(const Object *o, float cx, float cy, float rad)
{
    float rs = rad + o->r;
    return dist2_points(o->x, o->y, cx, cy) < rs * rs;
}

/* ---------- k plus proches voisins (tas max de taille k) ---------- */
/* La distance utilisée est celle entre le point et le centre de l'objet.
 * En cas d'égalité, l'identifiant le plus petit l'emporte, ce qui rend le
 * résultat déterministe et comparable entre structures. */

typedef struct {
    float d2;
    int id;
} KnnEntry;

typedef struct {
    KnnEntry *e;
    int n, k;
} KnnHeap;

static inline int knn_worse(KnnEntry a, KnnEntry b) /* a "plus loin" que b */
{
    return a.d2 > b.d2 || (a.d2 == b.d2 && a.id > b.id);
}

static inline void knn_init(KnnHeap *h, KnnEntry *buf, int k)
{
    h->e = buf;
    h->n = 0;
    h->k = k;
}

static inline float knn_worst(const KnnHeap *h)
{
    return h->n < h->k ? INFINITY : h->e[0].d2;
}

void knn_push(KnnHeap *h, float d2, int id);
/* écrit les ids triés du plus proche au plus lointain, retourne leur nombre */
int knn_finish(KnnHeap *h, int *out);

#endif
