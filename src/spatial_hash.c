/*
 * spatial_hash.c - hachage spatial (Teschner et al. 2003).
 *
 * Grille virtuelle infinie : la cellule (i, j) est envoyée dans une table de
 * taille fixe P (premier ~ 2n) par h = (i * 73856093 xor j * 19349663) mod P.
 * La mémoire ne dépend plus de la taille du monde mais seulement de n.
 * Plusieurs cellules peuvent partager un seau (collision de hachage) : les
 * tests exacts éliminent les faux candidats.
 *
 *   construction : O(n c + P)     requête zone : O(cellules couvertes * m)
 *   paires       : O(n c m)       mémoire      : O(n c + P)
 */
#include "index.h"

typedef struct {
    float cell, inv;
    uint32_t P;          /* nombre de seaux */
    int *bucket_start;   /* P + 1 */
    int *fill;           /* P */
    int *items;
    int nitems, items_cap;
    uint32_t *stamp;
    uint32_t gen;
    int n;
    float wx, wy;        /* étendue du monde pour borner le k-NN */
    KnnEntry *heap;
    int heap_cap;
} SpatialHash;

static int is_prime(uint32_t v)
{
    uint32_t d;
    if (v < 2) return 0;
    if (v % 2 == 0) return v == 2;
    for (d = 3; d * d <= v; d += 2)
        if (v % d == 0) return 0;
    return 1;
}

static inline int cell_coord(const SpatialHash *h, float v)
{
    return (int)floorf(v * h->inv);
}

static inline uint32_t hash_cell(const SpatialHash *h, int i, int j)
{
    uint32_t a = (uint32_t)i * 73856093u, b = (uint32_t)j * 19349663u;
    return (a ^ b) % h->P;
}

static inline uint32_t next_gen(SpatialHash *h)
{
    if (++h->gen == 0) {
        memset(h->stamp, 0, (size_t)h->n * sizeof(uint32_t));
        h->gen = 1;
    }
    return h->gen;
}

static void *hash_create(const World *w)
{
    SpatialHash *h = (SpatialHash *)xcalloc(1, sizeof(SpatialHash));
    uint32_t P = (uint32_t)(2 * (w->n > 16 ? w->n : 16)) + 1;
    while (!is_prime(P)) P++;
    h->P = P;
    h->cell = 4.0f * w->rmean;
    h->inv = 1.0f / h->cell;
    h->n = w->n;
    h->wx = w->width;
    h->wy = w->height;
    h->bucket_start = (int *)xcalloc((size_t)P + 1, sizeof(int));
    h->fill = (int *)xcalloc(P, sizeof(int));
    h->stamp = (uint32_t *)xcalloc((size_t)(w->n > 0 ? w->n : 1), sizeof(uint32_t));
    return h;
}

static void hash_destroy(void *self)
{
    SpatialHash *h = (SpatialHash *)self;
    free(h->bucket_start);
    free(h->fill);
    free(h->items);
    free(h->stamp);
    free(h->heap);
    free(h);
}

static void hash_build(void *self, const World *w)
{
    SpatialHash *h = (SpatialHash *)self;
    int i, x, y, total = 0;
    uint32_t b;

    memset(h->fill, 0, (size_t)h->P * sizeof(int));
    for (i = 0; i < w->n; i++) {
        AABB bb = obj_aabb(&w->obj[i]);
        int x0 = cell_coord(h, bb.minx), x1 = cell_coord(h, bb.maxx);
        int y0 = cell_coord(h, bb.miny), y1 = cell_coord(h, bb.maxy);
        for (y = y0; y <= y1; y++)
            for (x = x0; x <= x1; x++) h->fill[hash_cell(h, x, y)]++;
    }
    for (b = 0; b < h->P; b++) {
        h->bucket_start[b] = total;
        total += h->fill[b];
        h->fill[b] = h->bucket_start[b];
    }
    h->bucket_start[h->P] = total;
    if (total > h->items_cap) {
        h->items_cap = total + total / 4;
        h->items = (int *)xrealloc(h->items, (size_t)h->items_cap * sizeof(int));
    }
    h->nitems = total;
    for (i = 0; i < w->n; i++) {
        AABB bb = obj_aabb(&w->obj[i]);
        int x0 = cell_coord(h, bb.minx), x1 = cell_coord(h, bb.maxx);
        int y0 = cell_coord(h, bb.miny), y1 = cell_coord(h, bb.maxy);
        for (y = y0; y <= y1; y++)
            for (x = x0; x <= x1; x++) h->items[h->fill[hash_cell(h, x, y)]++] = i;
    }
}

static void hash_update(void *self, const World *w)
{
    hash_build(self, w);
}

static void hash_query_rect(void *self, const World *w, AABB rect, IdList *out)
{
    SpatialHash *h = (SpatialHash *)self;
    int x0 = cell_coord(h, rect.minx), x1 = cell_coord(h, rect.maxx);
    int y0 = cell_coord(h, rect.miny), y1 = cell_coord(h, rect.maxy);
    uint32_t gen = next_gen(h);
    int x, y, k;
    for (y = y0; y <= y1; y++)
        for (x = x0; x <= x1; x++) {
            uint32_t b = hash_cell(h, x, y);
            for (k = h->bucket_start[b]; k < h->bucket_start[b + 1]; k++) {
                int id = h->items[k];
                if (h->stamp[id] == gen) continue;
                h->stamp[id] = gen;
                if (obj_in_rect(&w->obj[id], rect)) idlist_push(out, id);
            }
        }
}

static void hash_query_circle(void *self, const World *w, float cx, float cy,
                              float rad, IdList *out)
{
    SpatialHash *h = (SpatialHash *)self;
    int x0 = cell_coord(h, cx - rad), x1 = cell_coord(h, cx + rad);
    int y0 = cell_coord(h, cy - rad), y1 = cell_coord(h, cy + rad);
    uint32_t gen = next_gen(h);
    int x, y, k;
    for (y = y0; y <= y1; y++)
        for (x = x0; x <= x1; x++) {
            AABB cb = { x * h->cell, y * h->cell, (x + 1) * h->cell, (y + 1) * h->cell };
            uint32_t b;
            if (dist2_point_aabb(cx, cy, cb) > rad * rad) continue;
            b = hash_cell(h, x, y);
            for (k = h->bucket_start[b]; k < h->bucket_start[b + 1]; k++) {
                int id = h->items[k];
                if (h->stamp[id] == gen) continue;
                h->stamp[id] = gen;
                if (obj_in_circle(&w->obj[id], cx, cy, rad)) idlist_push(out, id);
            }
        }
}

static void scan_cell(SpatialHash *h, const World *w, int x, int y, float px,
                      float py, uint32_t gen, KnnHeap *heap)
{
    uint32_t b = hash_cell(h, x, y);
    int k;
    for (k = h->bucket_start[b]; k < h->bucket_start[b + 1]; k++) {
        int id = h->items[k];
        if (h->stamp[id] == gen) continue;
        h->stamp[id] = gen;
        knn_push(heap, dist2_points(px, py, w->obj[id].x, w->obj[id].y), id);
    }
}

static int hash_knn(void *self, const World *w, float px, float py, int k, int *out)
{
    SpatialHash *h = (SpatialHash *)self;
    KnnHeap heap;
    int cx = cell_coord(h, px), cy = cell_coord(h, py), r, x, y;
    /* les centres sont dans [0, W] x [0, H] : au-delà, plus rien à trouver */
    int gx0 = 0, gx1 = cell_coord(h, h->wx), gy0 = 0, gy1 = cell_coord(h, h->wy);
    int rmax_ring;
    uint32_t gen = next_gen(h);

    rmax_ring = cx - gx0;
    if (gx1 - cx > rmax_ring) rmax_ring = gx1 - cx;
    if (cy - gy0 > rmax_ring) rmax_ring = cy - gy0;
    if (gy1 - cy > rmax_ring) rmax_ring = gy1 - cy;

    if (k > h->heap_cap) {
        h->heap_cap = k;
        h->heap = (KnnEntry *)xrealloc(h->heap, (size_t)k * sizeof(KnnEntry));
    }
    knn_init(&heap, h->heap, k);

    for (r = 0; r <= rmax_ring; r++) {
        int x0 = cx - r, x1 = cx + r, y0 = cy - r, y1 = cy + r;
        for (x = x0; x <= x1; x++) {
            if (x < gx0 || x > gx1) continue;
            if (y0 >= gy0) scan_cell(h, w, x, y0, px, py, gen, &heap);
            if (y1 != y0 && y1 <= gy1) scan_cell(h, w, x, y1, px, py, gen, &heap);
        }
        for (y = y0 + 1; y <= y1 - 1; y++) {
            if (y < gy0 || y > gy1) continue;
            if (x0 >= gx0) scan_cell(h, w, x0, y, px, py, gen, &heap);
            if (x1 != x0 && x1 <= gx1) scan_cell(h, w, x1, y, px, py, gen, &heap);
        }
        {
            float bound = r * h->cell;
            if (heap.n == k && knn_worst(&heap) < bound * bound) break;
        }
    }
    return knn_finish(&heap, out);
}

static void hash_pairs(void *self, const World *w, PairList *out)
{
    SpatialHash *h = (SpatialHash *)self;
    int i, x, y, k;
    for (i = 0; i < w->n; i++) {
        const Object *a = &w->obj[i];
        AABB bb = obj_aabb(a);
        int x0 = cell_coord(h, bb.minx), x1 = cell_coord(h, bb.maxx);
        int y0 = cell_coord(h, bb.miny), y1 = cell_coord(h, bb.maxy);
        uint32_t gen = next_gen(h);
        for (y = y0; y <= y1; y++)
            for (x = x0; x <= x1; x++) {
                uint32_t b = hash_cell(h, x, y);
                for (k = h->bucket_start[b]; k < h->bucket_start[b + 1]; k++) {
                    int j = h->items[k];
                    /* le stamp évite aussi les doublons dus à deux cellules
                     * de l'objet tombant dans le même seau */
                    if (j <= i || h->stamp[j] == gen) continue;
                    h->stamp[j] = gen;
                    if (obj_collide(a, &w->obj[j])) pairlist_push(out, i, j);
                }
            }
    }
}

static size_t hash_memory(const void *self)
{
    const SpatialHash *h = (const SpatialHash *)self;
    return sizeof(SpatialHash) + ((size_t)h->P + 1) * sizeof(int) +
           (size_t)h->P * sizeof(int) + (size_t)h->items_cap * sizeof(int) +
           (size_t)h->n * sizeof(uint32_t) + (size_t)h->heap_cap * sizeof(KnnEntry);
}

static void hash_draw_svg(const void *self, const World *w, FILE *f, float s)
{
    const SpatialHash *h = (const SpatialHash *)self;
    int nx = cell_coord(h, w->width) + 1, ny = cell_coord(h, w->height) + 1, x, y;
    /* couleur de cellule = seau : deux cellules de même couleur partagent
     * potentiellement un seau */
    for (y = 0; y < ny; y++)
        for (x = 0; x < nx; x++) {
            uint32_t b = hash_cell(h, x, y);
            int cnt = h->bucket_start[b + 1] - h->bucket_start[b];
            if (cnt == 0) continue;
            fprintf(f, "<rect x='%.2f' y='%.2f' width='%.2f' height='%.2f' "
                       "fill='hsl(%u,70%%,60%%)' fill-opacity='0.35' stroke='#9aa5b1' stroke-width='0.3'/>\n",
                    x * h->cell * s, y * h->cell * s, h->cell * s, h->cell * s,
                    (unsigned)((b * 137u) % 360u));
        }
}

const IndexVTable HASH_INDEX = {
    "spatial_hash", hash_create, hash_destroy, hash_build, hash_update,
    hash_query_rect, hash_query_circle, hash_knn, hash_pairs,
    hash_memory, hash_draw_svg
};
