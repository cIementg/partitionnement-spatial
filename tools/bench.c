/*
 * bench.c - mesures de performance de toutes les structures.
 *
 *   bench [--quick] [--out fichier.csv] [--frames F] [--only nom]
 *
 * Pour chaque scénario (n, répartition, taille) et chaque structure :
 *   build_ms      temps de construction (min de plusieurs essais)
 *   mem_kb        mémoire occupée après construction
 *   rect_us       temps moyen d'une requête rectangle (80 x 80)
 *   circle_us     temps moyen d'une requête disque (rayon 45)
 *   knn_us        temps moyen d'une requête des 8 plus proches voisins
 *   pairs_ms      détection de toutes les paires (scène statique)
 *   npairs        nombre de paires trouvées
 *   update_ms     coût moyen d'une mise à jour par image (scène dynamique)
 *   dyn_pairs_ms  détection des paires par image (scène dynamique)
 *   frame_ms      update + paires : coût total par image
 *   rect_after_us requête rectangle après F images (dégradation éventuelle)
 */
#include <stdio.h>
#include <string.h>
#include "index.h"
#include "timer.h"
#include "world.h"

#define NQUERIES 2000
#define RECT_HALF 40.0f
#define CIRCLE_R 45.0f
#define KNN_K 8
#define SPEED 60.0f
#define DT (1.0f / 60.0f)

static volatile long long sink = 0;

typedef struct {
    float x[NQUERIES], y[NQUERIES];
} Queries;

/* requêtes centrées près d'objets (comme une IA cherchant autour d'elle) */
static void make_queries(const World *w, Queries *q, uint64_t seed)
{
    int i;
    for (i = 0; i < NQUERIES; i++) {
        const Object *o = &w->obj[rng_next(&seed) % (uint64_t)w->n];
        q->x[i] = o->x + rng_range(&seed, -20.0f, 20.0f);
        q->y[i] = o->y + rng_range(&seed, -20.0f, 20.0f);
    }
}

static double time_rect(const IndexVTable *vt, void *s, const World *w, const Queries *q)
{
    IdList out = { 0 };
    double t0 = now_sec();
    int i;
    for (i = 0; i < NQUERIES; i++) {
        AABB r = { q->x[i] - RECT_HALF, q->y[i] - RECT_HALF, q->x[i] + RECT_HALF, q->y[i] + RECT_HALF };
        idlist_clear(&out);
        vt->query_rect(s, w, r, &out);
        sink += out.n;
    }
    t0 = now_sec() - t0;
    idlist_free(&out);
    return t0 * 1e6 / NQUERIES;
}

static double time_circle(const IndexVTable *vt, void *s, const World *w, const Queries *q)
{
    IdList out = { 0 };
    double t0 = now_sec();
    int i;
    for (i = 0; i < NQUERIES; i++) {
        idlist_clear(&out);
        vt->query_circle(s, w, q->x[i], q->y[i], CIRCLE_R, &out);
        sink += out.n;
    }
    t0 = now_sec() - t0;
    idlist_free(&out);
    return t0 * 1e6 / NQUERIES;
}

static double time_knn(const IndexVTable *vt, void *s, const World *w, const Queries *q)
{
    int ids[KNN_K], i;
    double t0 = now_sec();
    for (i = 0; i < NQUERIES; i++) sink += vt->knn(s, w, q->x[i], q->y[i], KNN_K, ids);
    return (now_sec() - t0) * 1e6 / NQUERIES;
}

static void run_scenario(FILE *csv, int n, Distribution d, SizeMode sz, int frames,
                         const char *only)
{
    WorldParams p = { n, d, sz, SPEED, 0xC0FFEEu + (uint64_t)n * 31u + d * 7u + sz };
    World w;
    Queries *q = (Queries *)xmalloc(sizeof(Queries));
    int ii;

    world_generate(&w, &p);
    make_queries(&w, q, 99);

    for (ii = 0; ii < NUM_INDICES; ii++) {
        const IndexVTable *vt = ALL_INDICES[ii];
        int is_naive = (vt == &NAIVE_INDEX), rep, f;
        int build_reps = n <= 5000 ? 10 : 3;
        double build_ms = 1e30, pairs_ms = 1e30, update_ms = -1, dyn_pairs_ms = -1;
        double rect_us, circle_us, knn_us, rect_after = -1;
        size_t mem, npairs = 0;
        PairList pl = { 0 };
        World wd;
        void *s;

        if (only && strcmp(only, vt->name) != 0 && !is_naive) continue;
        if (only && is_naive && strcmp(only, "naive") != 0) continue;

        s = vt->create(&w);
        for (rep = 0; rep < build_reps; rep++) {
            double t0 = now_sec();
            vt->build(s, &w);
            t0 = (now_sec() - t0) * 1e3;
            if (t0 < build_ms) build_ms = t0;
        }
        mem = vt->memory(s);
        rect_us = time_rect(vt, s, &w, q);
        circle_us = time_circle(vt, s, &w, q);
        knn_us = time_knn(vt, s, &w, q);
        mem = vt->memory(s) > mem ? vt->memory(s) : mem;
        for (rep = 0; rep < ((is_naive && n > 10000) ? 1 : 3); rep++) {
            double t0;
            pairlist_clear(&pl);
            t0 = now_sec();
            vt->pairs(s, &w, &pl);
            t0 = (now_sec() - t0) * 1e3;
            if (t0 < pairs_ms) pairs_ms = t0;
        }
        npairs = pl.n;
        vt->destroy(s);

        /* scène dynamique : on repart de la même scène */
        if (!(is_naive && n > 10000)) {
            double tu = 0, tp = 0;
            world_generate(&wd, &p);
            s = vt->create(&wd);
            vt->build(s, &wd);
            for (f = 0; f < frames; f++) {
                double t0;
                world_step(&wd, DT);
                t0 = now_sec();
                vt->update(s, &wd);
                tu += now_sec() - t0;
                pairlist_clear(&pl);
                t0 = now_sec();
                vt->pairs(s, &wd, &pl);
                tp += now_sec() - t0;
            }
            update_ms = tu * 1e3 / frames;
            dyn_pairs_ms = tp * 1e3 / frames;
            {
                Queries *q2 = (Queries *)xmalloc(sizeof(Queries));
                make_queries(&wd, q2, 99);
                rect_after = time_rect(vt, s, &wd, q2);
                free(q2);
            }
            vt->destroy(s);
            world_free(&wd);
        }
        pairlist_free(&pl);

        fprintf(csv, "%s,%d,%s,%s,%.4f,%.1f,%.3f,%.3f,%.3f,%.4f,%zu,%.4f,%.4f,%.4f,%.3f\n",
                vt->name, n, dist_name(d), size_name(sz), build_ms, mem / 1024.0, rect_us,
                circle_us, knn_us, pairs_ms, npairs, update_ms, dyn_pairs_ms,
                update_ms < 0 ? -1.0 : update_ms + dyn_pairs_ms, rect_after);
        fflush(csv);
        fprintf(stderr, "  %-13s n=%-6d %-9s %-11s build=%8.3fms rect=%7.2fus knn=%7.2fus pairs=%9.3fms frame=%8.3fms\n",
                vt->name, n, dist_name(d), size_name(sz), build_ms, rect_us, knn_us, pairs_ms,
                update_ms < 0 ? -1.0 : update_ms + dyn_pairs_ms);
    }
    free(q);
    world_free(&w);
}

int main(int argc, char **argv)
{
    int full_ns[] = { 500, 1000, 2000, 5000, 10000, 20000, 50000 };
    int quick_ns[] = { 500, 2000, 10000 };
    int *ns = full_ns, nn = 7, frames = 60, i, d, sz;
    const char *outname = "results.csv", *only = NULL;
    FILE *csv;

    for (i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--quick") == 0) { ns = quick_ns; nn = 3; frames = 20; }
        else if (strcmp(argv[i], "--out") == 0 && i + 1 < argc) outname = argv[++i];
        else if (strcmp(argv[i], "--frames") == 0 && i + 1 < argc) frames = atoi(argv[++i]);
        else if (strcmp(argv[i], "--only") == 0 && i + 1 < argc) only = argv[++i];
        else {
            fprintf(stderr, "usage: %s [--quick] [--out f.csv] [--frames F] [--only nom]\n", argv[0]);
            return 1;
        }
    }
    csv = fopen(outname, "w");
    if (!csv) { perror(outname); return 1; }
    fprintf(csv, "index,n,dist,size,build_ms,mem_kb,rect_us,circle_us,knn_us,pairs_ms,npairs,"
                 "update_ms,dyn_pairs_ms,frame_ms,rect_after_us\n");
    for (d = 0; d < 2; d++)
        for (sz = 0; sz < 2; sz++)
            for (i = 0; i < nn; i++)
                run_scenario(csv, ns[i], (Distribution)d, (SizeMode)sz, frames, only);
    fclose(csv);
    fprintf(stderr, "resultats ecrits dans %s (sink=%lld)\n", outname, (long long)sink);
    return 0;
}
