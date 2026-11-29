#include "common.h"
#include <stdio.h>

void *xmalloc(size_t size)
{
    void *p = malloc(size ? size : 1);
    if (!p) { fprintf(stderr, "memoire insuffisante (%zu octets)\n", size); exit(1); }
    return p;
}

void *xcalloc(size_t count, size_t size)
{
    void *p = calloc(count ? count : 1, size ? size : 1);
    if (!p) { fprintf(stderr, "memoire insuffisante\n"); exit(1); }
    return p;
}

void *xrealloc(void *p, size_t size)
{
    void *q = realloc(p, size ? size : 1);
    if (!q) { fprintf(stderr, "memoire insuffisante (%zu octets)\n", size); exit(1); }
    return q;
}

void knn_push(KnnHeap *h, float d2, int id)
{
    KnnEntry x = { d2, id };
    if (h->k <= 0) return;
    if (h->n < h->k) {
        /* insertion + remontée */
        int i = h->n++;
        while (i > 0) {
            int p = (i - 1) / 2;
            if (!knn_worse(x, h->e[p])) break;
            h->e[i] = h->e[p];
            i = p;
        }
        h->e[i] = x;
        return;
    }
    if (!knn_worse(h->e[0], x)) return; /* pas meilleur que le pire */
    /* remplace la racine + descente */
    {
        int i = 0, n = h->n;
        for (;;) {
            int l = 2 * i + 1, r = l + 1, m = i;
            KnnEntry cur = (m == i) ? x : h->e[m];
            if (l < n && knn_worse(h->e[l], cur)) { m = l; cur = h->e[l]; }
            if (r < n && knn_worse(h->e[r], cur)) { m = r; }
            if (m == i) break;
            h->e[i] = h->e[m];
            i = m;
        }
        h->e[i] = x;
    }
}

int knn_finish(KnnHeap *h, int *out)
{
    /* tri par extraction successive du max */
    int n = h->n, total = h->n;
    while (n > 0) {
        KnnEntry top = h->e[0], last = h->e[n - 1];
        int i = 0;
        n--;
        for (;;) {
            int l = 2 * i + 1, r = l + 1, m = i;
            KnnEntry cur = last;
            if (l < n && knn_worse(h->e[l], cur)) { m = l; cur = h->e[l]; }
            if (r < n && knn_worse(h->e[r], cur)) { m = r; }
            if (m == i) break;
            h->e[i] = h->e[m];
            i = m;
        }
        if (n > 0) h->e[i] = last;
        out[n] = top.id;
    }
    h->n = 0;
    return total;
}
