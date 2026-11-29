/*
 * naive.c - force brute, sert de référence.
 *
 *   construction : O(1)      requête zone : O(n)     k-NN : O(n log k)
 *   paires       : O(n^2)    mise à jour  : O(1)     mémoire : O(1)
 */
#include "index.h"

typedef struct {
    KnnEntry *heap;
    int heap_cap;
} Naive;

static void *naive_create(const World *w)
{
    return xcalloc(1, sizeof(Naive));
}

static void naive_destroy(void *self)
{
    Naive *nv = (Naive *)self;
    free(nv->heap);
    free(nv);
}

static void naive_build(void *self, const World *w) {}
static void naive_update(void *self, const World *w) {}

static void naive_query_rect(void *self, const World *w, AABB rect, IdList *out)
{
    int i;
    for (i = 0; i < w->n; i++)
        if (obj_in_rect(&w->obj[i], rect)) idlist_push(out, i);
}

static void naive_query_circle(void *self, const World *w, float cx, float cy,
                               float rad, IdList *out)
{
    int i;
    for (i = 0; i < w->n; i++)
        if (obj_in_circle(&w->obj[i], cx, cy, rad)) idlist_push(out, i);
}

static int naive_knn(void *self, const World *w, float px, float py, int k, int *out)
{
    Naive *nv = (Naive *)self;
    KnnHeap h;
    int i;
    if (k > nv->heap_cap) {
        nv->heap_cap = k;
        nv->heap = (KnnEntry *)xrealloc(nv->heap, (size_t)k * sizeof(KnnEntry));
    }
    knn_init(&h, nv->heap, k);
    for (i = 0; i < w->n; i++)
        knn_push(&h, dist2_points(px, py, w->obj[i].x, w->obj[i].y), i);
    return knn_finish(&h, out);
}

static void naive_pairs(void *self, const World *w, PairList *out)
{
    int i, j;
    for (i = 0; i < w->n; i++)
        for (j = i + 1; j < w->n; j++)
            if (obj_collide(&w->obj[i], &w->obj[j])) pairlist_push(out, i, j);
}

static size_t naive_memory(const void *self)
{
    const Naive *nv = (const Naive *)self;
    return sizeof(Naive) + (size_t)nv->heap_cap * sizeof(KnnEntry);
}

const IndexVTable NAIVE_INDEX = {
    "naive", naive_create, naive_destroy, naive_build, naive_update,
    naive_query_rect, naive_query_circle, naive_knn, naive_pairs,
    naive_memory, NULL
};
