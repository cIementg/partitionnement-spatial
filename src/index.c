#include <string.h>
#include "index.h"

const IndexVTable *const ALL_INDICES[] = {
    &NAIVE_INDEX,
    &GRID_INDEX,
    &HASH_INDEX,
    &QUADTREE_INDEX,
    &KDTREE_INDEX,
    &SAP_INDEX,
};
const int NUM_INDICES = (int)(sizeof(ALL_INDICES) / sizeof(ALL_INDICES[0]));

const IndexVTable *index_by_name(const char *name)
{
    int i;
    for (i = 0; i < NUM_INDICES; i++)
        if (strcmp(ALL_INDICES[i]->name, name) == 0) return ALL_INDICES[i];
    return NULL;
}
