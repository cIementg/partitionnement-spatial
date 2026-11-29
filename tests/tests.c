/*
 * tests.c - vérifie que chaque structure renvoie exactement les mêmes
 * résultats que la force brute, en statique puis après des déplacements.
 */
#include <stdio.h>
#include "index.h"
#include "world.h"

static int failures = 0;

static int cmp_int(const void *a, const void *b)
{
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

static int cmp_pair(const void *a, const void *b)
{
    const Pair *p = (const Pair *)a, *q = (const Pair *)b;
    if (p->a != q->a) return (p->a > q->a) - (p->a < q->a);
    return (p->b > q->b) - (p->b < q->b);
}

static int same_ids(IdList *a, IdList *b)
{
    qsort(a->data, (size_t)a->n, sizeof(int), cmp_int);
    qsort(b->data, (size_t)b->n, sizeof(int), cmp_int);
    return a->n == b->n && (a->n == 0 || memcmp(a->data, b->data, (size_t)a->n * sizeof(int)) == 0);
}

static int same_pairs(PairList *a, PairList *b)
{
    qsort(a->data, a->n, sizeof(Pair), cmp_pair);
    qsort(b->data, b->n, sizeof(Pair), cmp_pair);
    return a->n == b->n && (a->n == 0 || memcmp(a->data, b->data, a->n * sizeof(Pair)) == 0);
}

static void fail(const char *idx, const char *what, const WorldParams *p, int frame)
{
    failures++;
    if (failures <= 20)
        fprintf(stderr, "  ECHEC %-13s %-7s n=%d %s/%s frame=%d\n", idx, what, p->n,
                dist_name(p->dist), size_name(p->size), frame);
}

static void check_queries(const IndexVTable *vt, void *s, void *ref, const World *w,
                          const WorldParams *p, int frame, uint64_t *rng)
{
    IdList a = { 0 }, b = { 0 };
    PairList pa = { 0 }, pb = { 0 };
    int q, ka[64], kb[64], ks[] = { 1, 8, 50 }, t;

    for (q = 0; q < 40; q++) {
        float x = rng_range(rng, -50.0f, w->width + 50.0f);
        float y = rng_range(rng, -50.0f, w->height + 50.0f);
        float hw = rng_range(rng, 1.0f, w->width * 0.1f);
        float hh = rng_range(rng, 1.0f, w->height * 0.1f);
        AABB r = { x - hw, y - hh, x + hw, y + hh };
        idlist_clear(&a); idlist_clear(&b);
        vt->query_rect(s, w, r, &a);
        NAIVE_INDEX.query_rect(ref, w, r, &b);
        if (!same_ids(&a, &b)) { fail(vt->name, "rect", p, frame); break; }
    }
    for (q = 0; q < 40; q++) {
        float x = rng_range(rng, 0.0f, w->width), y = rng_range(rng, 0.0f, w->height);
        float rad = rng_range(rng, 0.5f, w->width * 0.1f);
        idlist_clear(&a); idlist_clear(&b);
        vt->query_circle(s, w, x, y, rad, &a);
        NAIVE_INDEX.query_circle(ref, w, x, y, rad, &b);
        if (!same_ids(&a, &b)) { fail(vt->name, "circle", p, frame); break; }
    }
    for (q = 0; q < 40; q++) {
        float x = rng_range(rng, -20.0f, w->width + 20.0f), y = rng_range(rng, -20.0f, w->height + 20.0f);
        int k = ks[q % 3], na, nb;
        na = vt->knn(s, w, x, y, k, ka);
        nb = NAIVE_INDEX.knn(ref, w, x, y, k, kb);
        if (na != nb || memcmp(ka, kb, (size_t)na * sizeof(int)) != 0) {
            fail(vt->name, "knn", p, frame);
            break;
        }
    }
    vt->pairs(s, w, &pa);
    NAIVE_INDEX.pairs(ref, w, &pb);
    if (!same_pairs(&pa, &pb)) fail(vt->name, "pairs", p, frame);
    for (t = 1; t < (int)pa.n; t++)
        if (pa.data[t].a == pa.data[t - 1].a && pa.data[t].b == pa.data[t - 1].b) {
            fail(vt->name, "doublon", p, frame);
            break;
        }

    idlist_free(&a); idlist_free(&b);
    pairlist_free(&pa); pairlist_free(&pb);
}

int main(void)
{
    int sizes[] = { 1, 7, 300, 2500 };
    int ni, d, sz, i, frame;
    uint64_t rng = 12345;

    for (i = 0; i < NUM_INDICES; i++) {
        const IndexVTable *vt = ALL_INDICES[i];
        int before = failures;
        if (vt == &NAIVE_INDEX) continue;
        for (ni = 0; ni < 4; ni++)
            for (d = 0; d < 2; d++)
                for (sz = 0; sz < 2; sz++) {
                    WorldParams p = { sizes[ni], (Distribution)d, (SizeMode)sz, 300.0f, 1000u + ni * 7 + d * 3 + sz };
                    World w;
                    void *s, *ref;
                    world_generate(&w, &p);
                    s = vt->create(&w);
                    ref = NAIVE_INDEX.create(&w);
                    vt->build(s, &w);
                    check_queries(vt, s, ref, &w, &p, 0, &rng);
                    /* scène dynamique : 40 pas de simulation avec mises à jour */
                    for (frame = 1; frame <= 40; frame++) {
                        world_step(&w, 1.0f / 30.0f);
                        vt->update(s, &w);
                        if (frame % 10 == 0) check_queries(vt, s, ref, &w, &p, frame, &rng);
                    }
                    vt->destroy(s);
                    NAIVE_INDEX.destroy(ref);
                    world_free(&w);
                }
        printf("%-13s %s\n", vt->name, failures == before ? "OK" : "ECHEC");
    }
    if (failures) {
        printf("%d echec(s)\n", failures);
        return 1;
    }
    printf("Tous les tests passent.\n");
    return 0;
}
