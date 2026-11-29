/*
 * grid.c - grille uniforme bornée au monde.
 *
 * Chaque objet est inséré dans toutes les cellules que recouvre son AABB.
 * Le stockage est compact (format CSR) : un tableau de débuts de cellules
 * et un tableau d'indices, rempli par tri par comptage. La mise à jour est
 * une reconstruction complète, linéaire en n + nombre de cellules.
 *
 * Avec c = nombre moyen de cellules couvertes par objet, m = objets / cellule :
 *   construction : O(n c + C)      requête zone : O(cellules couvertes * m)
 *   k-NN         : O(anneaux * m)  paires       : O(n c m)
 *   mémoire      : O(n c + C)      (C = nombre de cellules)
 */
#include "index.h"

#define GRID_MAX_CELLS_PER_OBJECT 4 /* limite C <= 4n */

typedef struct {
    float cell, inv;
    int nx, ny;
    int *cell_start; /* nx*ny + 1 */
    int *fill;       /* curseurs de remplissage (nx*ny) */
    int *items;
    int nitems, items_cap;
    uint32_t *stamp; /* anti-doublons pour les objets multi-cellules */
    uint32_t gen;
    int n;
    KnnEntry *heap;
    int heap_cap;
} Grid;

static inline int clampi(int v, int lo, int hi)
{
    return v < lo ? lo : (v > hi ? hi : v);
}

static inline int cell_x(const Grid *g, float x) { return clampi((int)floorf(x * g->inv), 0, g->nx - 1); }
static inline int cell_y(const Grid *g, float y) { return clampi((int)floorf(y * g->inv), 0, g->ny - 1); }

static inline uint32_t next_gen(Grid *g)
{
    if (++g->gen == 0) {
        memset(g->stamp, 0, (size_t)g->n * sizeof(uint32_t));
        g->gen = 1;
    }
    return g->gen;
}

static void *grid_create(const World *w)
{
    Grid *g = (Grid *)xcalloc(1, sizeof(Grid));
    double cells;
    /* taille de cellule ~ deux diamètres moyens (Teschner et al.) */
    g->cell = 4.0f * w->rmean;
    cells = ceil(w->width / g->cell) * ceil(w->height / g->cell);
    if (cells > (double)GRID_MAX_CELLS_PER_OBJECT * (w->n > 16 ? w->n : 16)) {
        double target = (double)GRID_MAX_CELLS_PER_OBJECT * (w->n > 16 ? w->n : 16);
        g->cell = (float)sqrt((double)w->width * w->height / target);
    }
    g->inv = 1.0f / g->cell;
    g->nx = (int)ceilf(w->width * g->inv);
    g->ny = (int)ceilf(w->height * g->inv);
    if (g->nx < 1) g->nx = 1;
    if (g->ny < 1) g->ny = 1;
    g->n = w->n;
    g->cell_start = (int *)xcalloc((size_t)g->nx * g->ny + 1, sizeof(int));
    g->fill = (int *)xcalloc((size_t)g->nx * g->ny, sizeof(int));
    g->stamp = (uint32_t *)xcalloc((size_t)(w->n > 0 ? w->n : 1), sizeof(uint32_t));
    return g;
}

static void grid_destroy(void *self)
{
    Grid *g = (Grid *)self;
    free(g->cell_start);
    free(g->fill);
    free(g->items);
    free(g->stamp);
    free(g->heap);
    free(g);
}

static void grid_build(void *self, const World *w)
{
    Grid *g = (Grid *)self;
    int ncells = g->nx * g->ny, i, x, y, total = 0;

    /* 1) comptage */
    memset(g->fill, 0, (size_t)ncells * sizeof(int));
    for (i = 0; i < w->n; i++) {
        AABB b = obj_aabb(&w->obj[i]);
        int x0 = cell_x(g, b.minx), x1 = cell_x(g, b.maxx);
        int y0 = cell_y(g, b.miny), y1 = cell_y(g, b.maxy);
        for (y = y0; y <= y1; y++)
            for (x = x0; x <= x1; x++) g->fill[y * g->nx + x]++;
    }
    /* 2) préfixe */
    for (i = 0; i < ncells; i++) {
        g->cell_start[i] = total;
        total += g->fill[i];
        g->fill[i] = g->cell_start[i];
    }
    g->cell_start[ncells] = total;
    if (total > g->items_cap) {
        g->items_cap = total + total / 4;
        g->items = (int *)xrealloc(g->items, (size_t)g->items_cap * sizeof(int));
    }
    g->nitems = total;
    /* 3) remplissage */
    for (i = 0; i < w->n; i++) {
        AABB b = obj_aabb(&w->obj[i]);
        int x0 = cell_x(g, b.minx), x1 = cell_x(g, b.maxx);
        int y0 = cell_y(g, b.miny), y1 = cell_y(g, b.maxy);
        for (y = y0; y <= y1; y++)
            for (x = x0; x <= x1; x++) g->items[g->fill[y * g->nx + x]++] = i;
    }
}

static void grid_update(void *self, const World *w)
{
    grid_build(self, w);
}

static void grid_query_rect(void *self, const World *w, AABB rect, IdList *out)
{
    Grid *g = (Grid *)self;
    int x0 = cell_x(g, rect.minx), x1 = cell_x(g, rect.maxx);
    int y0 = cell_y(g, rect.miny), y1 = cell_y(g, rect.maxy);
    uint32_t gen = next_gen(g);
    int x, y, k;
    for (y = y0; y <= y1; y++)
        for (x = x0; x <= x1; x++) {
            int c = y * g->nx + x;
            for (k = g->cell_start[c]; k < g->cell_start[c + 1]; k++) {
                int id = g->items[k];
                if (g->stamp[id] == gen) continue;
                g->stamp[id] = gen;
                if (obj_in_rect(&w->obj[id], rect)) idlist_push(out, id);
            }
        }
}

static void grid_query_circle(void *self, const World *w, float cx, float cy,
                              float rad, IdList *out)
{
    Grid *g = (Grid *)self;
    int x0 = cell_x(g, cx - rad), x1 = cell_x(g, cx + rad);
    int y0 = cell_y(g, cy - rad), y1 = cell_y(g, cy + rad);
    uint32_t gen = next_gen(g);
    int x, y, k;
    for (y = y0; y <= y1; y++)
        for (x = x0; x <= x1; x++) {
            int c = y * g->nx + x;
            AABB cb = { x * g->cell, y * g->cell, (x + 1) * g->cell, (y + 1) * g->cell };
            /* Cellule entièrement hors du disque : un objet qui y est inscrit
             * et qui touche le disque est aussi inscrit dans une cellule plus
             * proche, on peut l'ignorer. Les cellules du bord sont gardées car
             * elles reçoivent aussi les parties d'objets qui dépassent du monde. */
            if (x > 0 && y > 0 && x < g->nx - 1 && y < g->ny - 1 &&
                dist2_point_aabb(cx, cy, cb) > rad * rad)
                continue;
            for (k = g->cell_start[c]; k < g->cell_start[c + 1]; k++) {
                int id = g->items[k];
                if (g->stamp[id] == gen) continue;
                g->stamp[id] = gen;
                if (obj_in_circle(&w->obj[id], cx, cy, rad)) idlist_push(out, id);
            }
        }
}

static void scan_cell(Grid *g, const World *w, int x, int y, float px, float py,
                      uint32_t gen, KnnHeap *h)
{
    int c = y * g->nx + x, k;
    for (k = g->cell_start[c]; k < g->cell_start[c + 1]; k++) {
        int id = g->items[k];
        if (g->stamp[id] == gen) continue;
        g->stamp[id] = gen;
        knn_push(h, dist2_points(px, py, w->obj[id].x, w->obj[id].y), id);
    }
}

static int grid_knn(void *self, const World *w, float px, float py, int k, int *out)
{
    Grid *g = (Grid *)self;
    KnnHeap h;
    int cx = cell_x(g, px), cy = cell_y(g, py), r, x, y;
    int rmax_ring = (g->nx > g->ny ? g->nx : g->ny);
    uint32_t gen = next_gen(g);

    if (k > g->heap_cap) {
        g->heap_cap = k;
        g->heap = (KnnEntry *)xrealloc(g->heap, (size_t)k * sizeof(KnnEntry));
    }
    knn_init(&h, g->heap, k);

    /* parcours en anneaux concentriques autour de la cellule du point.
     * Après l'anneau r, tout objet non vu a son centre à une distance
     * >= r * cell : on peut s'arrêter dès que le k-ième est plus proche. */
    for (r = 0; r <= rmax_ring; r++) {
        int x0 = cx - r, x1 = cx + r, y0 = cy - r, y1 = cy + r;
        for (x = x0; x <= x1; x++) {
            if (x < 0 || x >= g->nx) continue;
            if (y0 >= 0) scan_cell(g, w, x, y0, px, py, gen, &h);
            if (y1 != y0 && y1 < g->ny) scan_cell(g, w, x, y1, px, py, gen, &h);
        }
        for (y = y0 + 1; y <= y1 - 1; y++) {
            if (y < 0 || y >= g->ny) continue;
            if (x0 >= 0) scan_cell(g, w, x0, y, px, py, gen, &h);
            if (x1 != x0 && x1 < g->nx) scan_cell(g, w, x1, y, px, py, gen, &h);
        }
        {
            float bound = r * g->cell;
            if (h.n == k && knn_worst(&h) < bound * bound) break;
        }
    }
    return knn_finish(&h, out);
}

static void grid_pairs(void *self, const World *w, PairList *out)
{
    Grid *g = (Grid *)self;
    int i, x, y, k;
    for (i = 0; i < w->n; i++) {
        const Object *a = &w->obj[i];
        AABB b = obj_aabb(a);
        int x0 = cell_x(g, b.minx), x1 = cell_x(g, b.maxx);
        int y0 = cell_y(g, b.miny), y1 = cell_y(g, b.maxy);
        int multi = (x0 != x1 || y0 != y1);
        uint32_t gen = multi ? next_gen(g) : 0;
        for (y = y0; y <= y1; y++)
            for (x = x0; x <= x1; x++) {
                int c = y * g->nx + x;
                for (k = g->cell_start[c]; k < g->cell_start[c + 1]; k++) {
                    int j = g->items[k];
                    if (j <= i) continue;
                    if (multi) {
                        if (g->stamp[j] == gen) continue;
                        g->stamp[j] = gen;
                    }
                    if (obj_collide(a, &w->obj[j])) pairlist_push(out, i, j);
                }
            }
    }
}

static size_t grid_memory(const void *self)
{
    const Grid *g = (const Grid *)self;
    size_t ncells = (size_t)g->nx * g->ny;
    return sizeof(Grid) + (ncells + 1) * sizeof(int) + ncells * sizeof(int) +
           (size_t)g->items_cap * sizeof(int) + (size_t)g->n * sizeof(uint32_t) +
           (size_t)g->heap_cap * sizeof(KnnEntry);
}

static void grid_draw_svg(const void *self, const World *w, FILE *f, float s)
{
    const Grid *g = (const Grid *)self;
    int x, y;
    fprintf(f, "<g stroke='#9aa5b1' stroke-width='0.5' fill='none'>\n");
    for (x = 0; x <= g->nx; x++)
        fprintf(f, "<line x1='%.2f' y1='0' x2='%.2f' y2='%.2f'/>\n",
                x * g->cell * s, x * g->cell * s, w->height * s);
    for (y = 0; y <= g->ny; y++)
        fprintf(f, "<line x1='0' y1='%.2f' x2='%.2f' y2='%.2f'/>\n",
                y * g->cell * s, w->width * s, y * g->cell * s);
    fprintf(f, "</g>\n");
    /* cellules occupées teintées selon leur remplissage */
    fprintf(f, "<g fill='#3b82f6' stroke='none'>\n");
    for (y = 0; y < g->ny; y++)
        for (x = 0; x < g->nx; x++) {
            int c = y * g->nx + x, cnt = g->cell_start[c + 1] - g->cell_start[c];
            if (cnt > 0)
                fprintf(f, "<rect x='%.2f' y='%.2f' width='%.2f' height='%.2f' fill-opacity='%.2f'/>\n",
                        x * g->cell * s, y * g->cell * s, g->cell * s, g->cell * s,
                        fminf(0.06f * cnt, 0.45f));
        }
    fprintf(f, "</g>\n");
}

const IndexVTable GRID_INDEX = {
    "grid", grid_create, grid_destroy, grid_build, grid_update,
    grid_query_rect, grid_query_circle, grid_knn, grid_pairs,
    grid_memory, grid_draw_svg
};
