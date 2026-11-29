/*
 * quadtree.c - quadtree région (Finkel & Bentley 1974) pour objets étendus.
 *
 * Un objet est stocké dans le nœud le plus profond qui contient entièrement
 * son AABB (variante "MX-CIF") : les objets à cheval sur une ligne de
 * découpe restent dans un nœud plus haut. Une feuille est découpée en 4
 * quand elle dépasse QT_CAPACITY objets.
 *
 * Les objets d'un nœud sont chaînés (listes doublement chaînées indexées
 * par l'identifiant d'objet), ce qui rend le retrait en O(1). La mise à jour
 * est incrémentale : seuls les objets qui sortent de leur nœud (ou qui
 * pourraient descendre plus bas) sont réinsérés depuis la racine.
 *
 *   construction : O(n log n)   requête zone : O(log n + k)
 *   k-NN         : O(log n + k) en pratique (parcours meilleur d'abord)
 *   paires       : O(n log n + k)
 *   mise à jour  : O(m log n) pour m objets ayant changé de nœud
 *   mémoire      : O(n)
 */
#include "index.h"

#define QT_CAPACITY 8
#define QT_MAX_DEPTH 14

typedef struct {
    AABB b;
    int child;  /* indice du premier des 4 enfants, -1 si feuille */
    int first;  /* premier objet de la liste */
    int count;
    int depth;
} QNode;

typedef struct {
    float lb;
    int node;
} QHeapItem;

typedef struct {
    QNode *nodes;
    int nnodes, nodes_cap;
    int *next, *prev, *node_of;
    int n;
    AABB root;
    int *stack;
    int stack_cap;
    QHeapItem *nheap;
    int nheap_cap;
    KnnEntry *heap;
    int heap_cap;
} Quadtree;

static void *qt_create(const World *w)
{
    Quadtree *q = (Quadtree *)xcalloc(1, sizeof(Quadtree));
    int n = w->n > 0 ? w->n : 1;
    q->n = w->n;
    q->next = (int *)xmalloc((size_t)n * sizeof(int));
    q->prev = (int *)xmalloc((size_t)n * sizeof(int));
    q->node_of = (int *)xmalloc((size_t)n * sizeof(int));
    q->root.minx = 0.0f;
    q->root.miny = 0.0f;
    q->root.maxx = w->width;
    q->root.maxy = w->height;
    q->nodes_cap = 64;
    q->nodes = (QNode *)xmalloc((size_t)q->nodes_cap * sizeof(QNode));
    q->stack_cap = 256;
    q->stack = (int *)xmalloc((size_t)q->stack_cap * sizeof(int));
    return q;
}

static void qt_destroy(void *self)
{
    Quadtree *q = (Quadtree *)self;
    free(q->nodes);
    free(q->next);
    free(q->prev);
    free(q->node_of);
    free(q->stack);
    free(q->nheap);
    free(q->heap);
    free(q);
}

static inline void stack_push(Quadtree *q, int *sp, int v)
{
    if (*sp == q->stack_cap) {
        q->stack_cap *= 2;
        q->stack = (int *)xrealloc(q->stack, (size_t)q->stack_cap * sizeof(int));
    }
    q->stack[(*sp)++] = v;
}

static void link_obj(Quadtree *q, int node, int i)
{
    QNode *nd = &q->nodes[node];
    q->prev[i] = -1;
    q->next[i] = nd->first;
    if (nd->first >= 0) q->prev[nd->first] = i;
    nd->first = i;
    nd->count++;
    q->node_of[i] = node;
}

static void unlink_obj(Quadtree *q, int i)
{
    QNode *nd = &q->nodes[q->node_of[i]];
    if (q->prev[i] >= 0) q->next[q->prev[i]] = q->next[i];
    else nd->first = q->next[i];
    if (q->next[i] >= 0) q->prev[q->next[i]] = q->prev[i];
    nd->count--;
}

/* enfant (0..3) qui contient entièrement b, ou -1 */
static inline int child_for(const QNode *nd, AABB b)
{
    float mx = 0.5f * (nd->b.minx + nd->b.maxx), my = 0.5f * (nd->b.miny + nd->b.maxy);
    int cx, cy;
    /* un objet qui déborde du nœud (possible à la racine) reste dans le nœud */
    if (!aabb_contains(nd->b, b)) return -1;
    if (b.maxx <= mx) cx = 0; else if (b.minx >= mx) cx = 1; else return -1;
    if (b.maxy <= my) cy = 0; else if (b.miny >= my) cy = 1; else return -1;
    return cy * 2 + cx;
}

static void split(Quadtree *q, int node)
{
    int c, base;
    AABB b;
    float mx, my;
    if (q->nnodes + 4 > q->nodes_cap) {
        q->nodes_cap *= 2;
        q->nodes = (QNode *)xrealloc(q->nodes, (size_t)q->nodes_cap * sizeof(QNode));
    }
    base = q->nnodes;
    q->nnodes += 4;
    b = q->nodes[node].b;
    mx = 0.5f * (b.minx + b.maxx);
    my = 0.5f * (b.miny + b.maxy);
    for (c = 0; c < 4; c++) {
        QNode *ch = &q->nodes[base + c];
        ch->b.minx = (c & 1) ? mx : b.minx;
        ch->b.maxx = (c & 1) ? b.maxx : mx;
        ch->b.miny = (c & 2) ? my : b.miny;
        ch->b.maxy = (c & 2) ? b.maxy : my;
        ch->child = -1;
        ch->first = -1;
        ch->count = 0;
        ch->depth = q->nodes[node].depth + 1;
    }
    q->nodes[node].child = base;
}

/* descend dans les enfants les objets du nœud qui y tiennent entièrement */
static void redistribute(Quadtree *q, const World *w, int node)
{
    int i = q->nodes[node].first, nxt, c, base = q->nodes[node].child;
    while (i >= 0) {
        nxt = q->next[i];
        c = child_for(&q->nodes[node], obj_aabb(&w->obj[i]));
        if (c >= 0) {
            unlink_obj(q, i);
            link_obj(q, base + c, i);
        }
        i = nxt;
    }
    for (c = 0; c < 4; c++) {
        int ch = base + c;
        if (q->nodes[ch].count > QT_CAPACITY && q->nodes[ch].depth < QT_MAX_DEPTH) {
            split(q, ch);
            redistribute(q, w, ch);
        }
    }
}

static void qt_insert_from(Quadtree *q, const World *w, int node, int i)
{
    AABB b = obj_aabb(&w->obj[i]);
    for (;;) {
        QNode *nd = &q->nodes[node];
        int c;
        if (nd->child < 0) {
            link_obj(q, node, i);
            if (q->nodes[node].count > QT_CAPACITY && q->nodes[node].depth < QT_MAX_DEPTH) {
                split(q, node);
                redistribute(q, w, node);
            }
            return;
        }
        c = child_for(nd, b);
        if (c < 0) {
            link_obj(q, node, i);
            return;
        }
        node = nd->child + c;
    }
}

static void qt_build(void *self, const World *w)
{
    Quadtree *q = (Quadtree *)self;
    int i;
    q->nnodes = 1;
    q->nodes[0].b = q->root;
    q->nodes[0].child = -1;
    q->nodes[0].first = -1;
    q->nodes[0].count = 0;
    q->nodes[0].depth = 0;
    for (i = 0; i < w->n; i++) qt_insert_from(q, w, 0, i);
}

static void qt_update(void *self, const World *w)
{
    Quadtree *q = (Quadtree *)self;
    int i;
    for (i = 0; i < w->n; i++) {
        int node = q->node_of[i];
        const QNode *nd = &q->nodes[node];
        AABB b = obj_aabb(&w->obj[i]);
        int fits = (node == 0) || aabb_contains(nd->b, b);
        int could_descend = nd->child >= 0 && child_for(nd, b) >= 0;
        if (fits && !could_descend) continue;
        unlink_obj(q, i);
        qt_insert_from(q, w, 0, i);
    }
}

/* parcours générique : visite les nœuds dont la boîte touche 'region' */
static void qt_query_rect(void *self, const World *w, AABB rect, IdList *out)
{
    Quadtree *q = (Quadtree *)self;
    int sp = 0;
    stack_push(q, &sp, 0);
    while (sp > 0) {
        int node = q->stack[--sp], i, c;
        const QNode *nd = &q->nodes[node];
        for (i = nd->first; i >= 0; i = q->next[i])
            if (obj_in_rect(&w->obj[i], rect)) idlist_push(out, i);
        if (nd->child >= 0)
            for (c = 0; c < 4; c++)
                if (aabb_overlap(q->nodes[nd->child + c].b, rect))
                    stack_push(q, &sp, nd->child + c);
    }
}

static void qt_query_circle(void *self, const World *w, float cx, float cy,
                            float rad, IdList *out)
{
    Quadtree *q = (Quadtree *)self;
    int sp = 0;
    stack_push(q, &sp, 0);
    while (sp > 0) {
        int node = q->stack[--sp], i, c;
        const QNode *nd = &q->nodes[node];
        for (i = nd->first; i >= 0; i = q->next[i])
            if (obj_in_circle(&w->obj[i], cx, cy, rad)) idlist_push(out, i);
        if (nd->child >= 0)
            for (c = 0; c < 4; c++)
                if (dist2_point_aabb(cx, cy, q->nodes[nd->child + c].b) <= rad * rad)
                    stack_push(q, &sp, nd->child + c);
    }
}

/* tas min de nœuds pour le parcours meilleur d'abord */
static void nheap_push(Quadtree *q, int *n, float lb, int node)
{
    int i;
    if (*n == q->nheap_cap) {
        q->nheap_cap = q->nheap_cap ? q->nheap_cap * 2 : 256;
        q->nheap = (QHeapItem *)xrealloc(q->nheap, (size_t)q->nheap_cap * sizeof(QHeapItem));
    }
    i = (*n)++;
    while (i > 0) {
        int p = (i - 1) / 2;
        if (q->nheap[p].lb <= lb) break;
        q->nheap[i] = q->nheap[p];
        i = p;
    }
    q->nheap[i].lb = lb;
    q->nheap[i].node = node;
}

static QHeapItem nheap_pop(Quadtree *q, int *n)
{
    QHeapItem top = q->nheap[0], last = q->nheap[--(*n)];
    int i = 0;
    for (;;) {
        int l = 2 * i + 1, r = l + 1, m = i;
        float best = last.lb;
        if (l < *n && q->nheap[l].lb < best) { m = l; best = q->nheap[l].lb; }
        if (r < *n && q->nheap[r].lb < best) { m = r; }
        if (m == i) break;
        q->nheap[i] = q->nheap[m];
        i = m;
    }
    if (*n > 0) q->nheap[i] = last;
    return top;
}

static int qt_knn(void *self, const World *w, float px, float py, int k, int *out)
{
    Quadtree *q = (Quadtree *)self;
    KnnHeap h;
    int hn = 0;
    if (k > q->heap_cap) {
        q->heap_cap = k;
        q->heap = (KnnEntry *)xrealloc(q->heap, (size_t)k * sizeof(KnnEntry));
    }
    knn_init(&h, q->heap, k);
    nheap_push(q, &hn, 0.0f, 0);
    while (hn > 0) {
        QHeapItem it = nheap_pop(q, &hn);
        const QNode *nd;
        int i, c;
        /* les centres d'un nœud (hors racine) sont dans sa boîte */
        if (it.lb > knn_worst(&h)) break;
        nd = &q->nodes[it.node];
        for (i = nd->first; i >= 0; i = q->next[i])
            knn_push(&h, dist2_points(px, py, w->obj[i].x, w->obj[i].y), i);
        if (nd->child >= 0)
            for (c = 0; c < 4; c++) {
                int ch = nd->child + c;
                float lb;
                if (q->nodes[ch].count == 0 && q->nodes[ch].child < 0) continue;
                lb = dist2_point_aabb(px, py, q->nodes[ch].b);
                if (lb <= knn_worst(&h)) nheap_push(q, &hn, lb, ch);
            }
    }
    return knn_finish(&h, out);
}

/*
 * Deux objets qui se chevauchent sont forcément dans le même nœud ou dans
 * un couple ancêtre / descendant (les boîtes de nœuds frères sont disjointes).
 * Pour chaque objet a d'un nœud N, on teste donc les objets suivants de N
 * puis ceux du sous-arbre de N qui touchent l'AABB de a : chaque paire est
 * testée une seule fois.
 */
static void qt_pairs(void *self, const World *w, PairList *out)
{
    Quadtree *q = (Quadtree *)self;
    int node;
    for (node = 0; node < q->nnodes; node++) {
        const QNode *nd = &q->nodes[node];
        int a;
        for (a = nd->first; a >= 0; a = q->next[a]) {
            const Object *oa = &w->obj[a];
            AABB ba = obj_aabb(oa);
            int b, sp = 0, c;
            for (b = q->next[a]; b >= 0; b = q->next[b])
                if (obj_collide(oa, &w->obj[b])) pairlist_push(out, a, b);
            if (nd->child < 0) continue;
            for (c = 0; c < 4; c++)
                if (aabb_overlap(q->nodes[nd->child + c].b, ba))
                    stack_push(q, &sp, nd->child + c);
            while (sp > 0) {
                const QNode *sub = &q->nodes[q->stack[--sp]];
                for (b = sub->first; b >= 0; b = q->next[b])
                    if (obj_collide(oa, &w->obj[b])) pairlist_push(out, a, b);
                if (sub->child >= 0)
                    for (c = 0; c < 4; c++)
                        if (aabb_overlap(q->nodes[sub->child + c].b, ba))
                            stack_push(q, &sp, sub->child + c);
            }
        }
    }
}

static size_t qt_memory(const void *self)
{
    const Quadtree *q = (const Quadtree *)self;
    return sizeof(Quadtree) + (size_t)q->nodes_cap * sizeof(QNode) +
           3 * (size_t)q->n * sizeof(int) + (size_t)q->stack_cap * sizeof(int) +
           (size_t)q->nheap_cap * sizeof(QHeapItem) + (size_t)q->heap_cap * sizeof(KnnEntry);
}

static void qt_draw_svg(const void *self, const World *w, FILE *f, float s)
{
    const Quadtree *q = (const Quadtree *)self;
    int i;
    fprintf(f, "<g fill='none' stroke='#2563eb'>\n");
    for (i = 0; i < q->nnodes; i++) {
        const QNode *nd = &q->nodes[i];
        fprintf(f, "<rect x='%.2f' y='%.2f' width='%.2f' height='%.2f' stroke-width='%.2f' stroke-opacity='0.6'/>\n",
                nd->b.minx * s, nd->b.miny * s, (nd->b.maxx - nd->b.minx) * s,
                (nd->b.maxy - nd->b.miny) * s, fmaxf(0.3f, 1.6f - 0.2f * nd->depth));
    }
    fprintf(f, "</g>\n");
}

const IndexVTable QUADTREE_INDEX = {
    "quadtree", qt_create, qt_destroy, qt_build, qt_update,
    qt_query_rect, qt_query_circle, qt_knn, qt_pairs,
    qt_memory, qt_draw_svg
};
