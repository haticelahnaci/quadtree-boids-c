/* quadtree.c -- Quadtree spatial partitioning implementation.
 *
 * The top half of this file contains provided helper and printing utilities.
 * The bottom half implements Tasks 1-4, Task 6, and Task 7.
 */
#include <stdlib.h>
#include "quadtree.h"

/* =====================================================================
 *  PROVIDED HELPERS
 * ===================================================================== */

/* A node is a leaf exactly when it has no children. */
int isLeaf(const QuadNode *node)
{
    return node->child[0] == NULL;
}

/* Does this box OWN the point?  The left and top edges belong to the box,
 * the right and bottom edges do not. That way a point that sits exactly on
 * a line between two boxes belongs to exactly one of them. */
int boxOwnsPoint(Box box, float x, float y)
{
    return x >= box.x && x < box.x + box.w &&
           y >= box.y && y < box.y + box.h;
}

/* Is the point inside the search square?  Here all four edges count. */
int squareContainsPoint(Box square, float x, float y)
{
    return x >= square.x && x <= square.x + square.w &&
           y >= square.y && y <= square.y + square.h;
}

/* Do two boxes touch at all?  They do NOT touch only if one is completely
 * to the left of, right of, above or below the other. */
int boxesOverlap(Box a, Box b)
{
    if (b.x > a.x + a.w) return 0;   /* b is to the right of a */
    if (b.x + b.w < a.x) return 0;   /* b is to the left of a  */
    if (b.y > a.y + a.h) return 0;   /* b is below a           */
    if (b.y + b.h < a.y) return 0;   /* b is above a           */
    return 1;
}

/* Which of the node's four children owns the point (x, y)?
 * (x >= middleX) is 0 for the left half and 1 for the right half.
 * (y >= middleY) is 0 for the top half and 1 for the bottom half.
 * So the sum below is 0 = NW, 1 = NE, 2 = SW or 3 = SE. */
int childIndexFor(const QuadNode *node, float x, float y)
{
    float middleX = node->box.x + node->box.w / 2;
    float middleY = node->box.y + node->box.h / 2;
    return (x >= middleX) + 2 * (y >= middleY);
}

/* Squared distance from (x, y) to the closest point of the box: 0 when the
 * point is inside the box. No boid inside the box can be closer to (x, y)
 * than this, which is what makes skipping boxes in qtNearest safe. */
float boxDistanceSq(Box box, float x, float y)
{
    float dx = 0, dy = 0;
    if (x < box.x)              dx = box.x - x;
    else if (x > box.x + box.w) dx = x - (box.x + box.w);
    if (y < box.y)              dy = box.y - y;
    else if (y > box.y + box.h) dy = y - (box.y + box.h);
    return dx * dx + dy * dy;
}

static int compareInts(const void *a, const void *b)
{
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

/* Prints the tree on one line. A leaf prints as L[...] with its boid indices
 * in increasing order; an internal node prints as I(...) with its children in
 * the order NW NE SW SE. Example: I(L[0 1 3] L[2] L[] L[4]) */
static void printNode(const QuadNode *node, FILE *out)
{
    if (isLeaf(node)) {
        int n = node->boids.size;
        int *sorted = malloc((n > 0 ? n : 1) * sizeof(int));
        for (int i = 0; i < n; i++) sorted[i] = node->boids.data[i];
        qsort(sorted, n, sizeof(int), compareInts);
        fputs("L[", out);
        for (int i = 0; i < n; i++) fprintf(out, i == 0 ? "%d" : " %d", sorted[i]);
        fputs("]", out);
        free(sorted);
    } else {
        fputs("I(", out);
        for (int k = 0; k < 4; k++) {
            if (k > 0) fputs(" ", out);
            printNode(node->child[k], out);
        }
        fputs(")", out);
    }
}

void qtPrint(const QuadNode *node, FILE *out)
{
    if (node == NULL) { fputs("(null)\n", out); return; }
    printNode(node, out);
    fputs("\n", out);
}

/* =====================================================================
 *  IMPLEMENTATION (Tasks 1-4)
 * ===================================================================== */

/* ---------------------------------------------------------------------
 * Task 1 -- qtCreate
 * Make a new, empty LEAF that covers `box` at the given depth.
 *   - all four child pointers are NULL
 *   - the boids list is an empty DynamicArray (use initArray)
 * Return NULL if malloc fails.
 * --------------------------------------------------------------------- */
QuadNode *qtCreate(Box box, int depth)
{
    QuadNode *node = malloc(sizeof(QuadNode));
    if (node == NULL) {
        return NULL;
    }

    node->box = box;
    node->depth = depth;
    node->child[0] = NULL;
    node->child[1] = NULL;
    node->child[2] = NULL;
    node->child[3] = NULL;
    initArray(&node->boids);
    return node;
}

/* ---------------------------------------------------------------------
 * Task 1 -- qtFree
 * Free the node and everything below it, including every DynamicArray.
 * Free the children BEFORE the node itself. qtFree(NULL) does nothing.
 * --------------------------------------------------------------------- */
void qtFree(QuadNode *node)
{
    if (node == NULL) return;

    if (isLeaf(node)) {
        freeArray(&node->boids);
    }
    for (int i = 0; i < 4; i++) {
        qtFree(node->child[i]);
    }
    free(node);
}

/* ---------------------------------------------------------------------
 * Task 2 -- split (helper for qtInsert)
 * Turn a full leaf into an internal node:
 *   1. create four children, each a quarter of the box, one level deeper
 *   2. move every boid the leaf was holding down into the right child
 *   3. free the internal node's own boid list
 * Return 1 on success, 0 if memory ran out.
 * --------------------------------------------------------------------- */
static int split(QuadNode *node, const Boid flock[])
{
    float x = node->box.x;
    float y = node->box.y;
    float hw = node->box.w / 2;
    float hh = node->box.h / 2;
    int nextDepth = node->depth + 1;

    /* Create four quadrant children covering each quarter of node->box. */
    node->child[0] = qtCreate((Box){x, y, hw, hh}, nextDepth);           /* NW */
    node->child[1] = qtCreate((Box){x + hw, y, hw, hh}, nextDepth);      /* NE */
    node->child[2] = qtCreate((Box){x, y + hh, hw, hh}, nextDepth);      /* SW */
    node->child[3] = qtCreate((Box){x + hw, y + hh, hw, hh}, nextDepth); /* SE */

    /* If allocation fails for any child, clean up and return 0. */
    if (!node->child[0] || !node->child[1] || !node->child[2] || !node->child[3]) {
        for (int i = 0; i < 4; i++) {
            qtFree(node->child[i]);
            node->child[i] = NULL;
        }
        return 0;
    }

    /* Redistribute the leaf's existing boids into the new children. */
    for (int i = 0; i < node->boids.size; i++) {
        int id = node->boids.data[i];
        qtInsert(node, flock, id);
    }

    /* Internal nodes no longer store boids directly. */
    freeArray(&node->boids);
    return 1;
}

/* ---------------------------------------------------------------------
 * Task 2 -- qtInsert
 * Put boid number `id` into the tree below `node`.
 * Return 1 on success, 0 if the point is outside node->box or split fails.
 * --------------------------------------------------------------------- */
int qtInsert(QuadNode *node, const Boid flock[], int id)
{
    if (!boxOwnsPoint(node->box, flock[id].x, flock[id].y)) return 0;

    if (!isLeaf(node)) {
        int idx = childIndexFor(node, flock[id].x, flock[id].y);
        return qtInsert(node->child[idx], flock, id);
    }

    /* Append if the leaf has room or has reached MAX_DEPTH. */
    if (node->boids.size < LEAF_CAPACITY || node->depth >= MAX_DEPTH) {
        append(&node->boids, id);
        return 1;
    }

    /* Otherwise split the leaf first, then insert into the new children. */
    if (!split(node, flock)) return 0;
    return qtInsert(node, flock, id);
}

/* ---------------------------------------------------------------------
 * Task 3 -- qtQuery
 * Append to `found` the index of every boid below `node` that lies inside
 * `square`. Skips any subtree whose box does not overlap `square`.
 * --------------------------------------------------------------------- */
void qtQuery(const QuadNode *node, const Boid flock[], Box square, DynamicArray *found)
{
    if (node == NULL || !boxesOverlap(node->box, square)) return;

    if (isLeaf(node)) {
        for (int i = 0; i < node->boids.size; i++) {
            int id = node->boids.data[i];
            if (squareContainsPoint(square, flock[id].x, flock[id].y)) {
                append(found, id);
            }
        }
    } else {
        for (int i = 0; i < 4; i++) {
            qtQuery(node->child[i], flock, square, found);
        }
    }
}

/* ---------------------------------------------------------------------
 * Task 4 -- qtHeight
 * The number of edges on the longest path from this node down to a leaf.
 * A single leaf has height 0; a NULL node returns -1.
 * --------------------------------------------------------------------- */
int qtHeight(const QuadNode *node)
{
    if (node == NULL) return -1;
    if (isLeaf(node)) return 0;

    /* Internal node: compute the height of each child. */
    int maxH = -1;
    for (int i = 0; i < 4; i++) {
        int h = qtHeight(node->child[i]);
        if (h > maxH) maxH = h;
    }

    /* This node is one level above its tallest child. */
    return maxH + 1;
}

/* ---------------------------------------------------------------------
 * Task 4 -- qtCountNodes
 * Total number of nodes (leaves and internal nodes) in the subtree.
 * --------------------------------------------------------------------- */
int qtCountNodes(const QuadNode *node)
{
    if (node == NULL) return 0;

    int count = 1;
    for (int i = 0; i < 4; i++) {
        count += qtCountNodes(node->child[i]);
    }
    return count;
}

/* =====================================================================
 *  TASK 6 -- remove, merge, update in place
 * ===================================================================== */

/* ---------------------------------------------------------------------
 * Task 6 -- qtFindLeaf
 * Return the leaf below `node` that owns (x, y), or NULL if outside.
 * --------------------------------------------------------------------- */
QuadNode *qtFindLeaf(QuadNode *node, float x, float y)
{
    /* Used during incremental updates to check whether a boid stayed in its leaf. */
    if (node == NULL || !boxOwnsPoint(node->box, x, y)) return NULL;

    while (!isLeaf(node)) {
        int idx = childIndexFor(node, x, y);
        node = node->child[idx];
    }
    return node;
}

/* ---------------------------------------------------------------------
 * Task 6 -- merge (helper for qtRemove)
 * Collapse an internal node whose four leaf children hold at most
 * LEAF_CAPACITY boids together back into a single leaf.
 * --------------------------------------------------------------------- */
static void merge(QuadNode *node)
{
    /* 1. Reinitialize the node's own boid list. */
    initArray(&node->boids);

    /* 2. Copy all boid indices from the four child leaves back into node. */
    for (int i = 0; i < 4; i++) {
        for (int j = 0; j < node->child[i]->boids.size; j++) {
            append(&node->boids, node->child[i]->boids.data[j]);
        }
        /* 3. Free the child leaf and clear its pointer. */
        qtFree(node->child[i]);
        node->child[i] = NULL;
    }
}

/* ---------------------------------------------------------------------
 * Task 6 -- qtRemove
 * Remove boid `id`, which was inserted at (x, y). Uses O(1) swap-with-last
 * removal in leaves and merges four sibling leaves on the way back up
 * when their combined size is at most LEAF_CAPACITY.
 * --------------------------------------------------------------------- */
int qtRemove(QuadNode *node, float x, float y, int id)
{
    if (node == NULL || !boxOwnsPoint(node->box, x, y)) return 0;

    if (isLeaf(node)) {
        /* Leaf node: search for the boid index directly. */
        for (int i = 0; i < node->boids.size; i++) {
            if (node->boids.data[i] == id) {
                /* O(1) swap-with-last removal (order does not matter). */
                node->boids.data[i] = node->boids.data[node->boids.size - 1];
                node->boids.size--;
                return 1;
            }
        }
        return 0;
    }

    /* Internal node: recurse into the child that owns (x, y). */
    int idx = childIndexFor(node, x, y);
    if (!qtRemove(node->child[idx], x, y, id)) return 0;

    /* Merge if all four children are leaves holding at most LEAF_CAPACITY boids total. */
    if (isLeaf(node->child[0]) && isLeaf(node->child[1]) &&
        isLeaf(node->child[2]) && isLeaf(node->child[3])) {
        int totalSize = node->child[0]->boids.size +
                        node->child[1]->boids.size +
                        node->child[2]->boids.size +
                        node->child[3]->boids.size;
        if (totalSize <= LEAF_CAPACITY) {
            merge(node);
        }
    }
    return 1;
}

/* =====================================================================
 *  TASK 7 -- nearest neighbor
 * ===================================================================== */

/* ---------------------------------------------------------------------
 * Task 7 -- qtNearest
 * Return the index of the boid closest to (x, y), ignoring `skip` (-1 to
 * ignore none). Visits the owning child first to shrink *bestDistSq early
 * and prunes subtrees using boxDistanceSq.
 * --------------------------------------------------------------------- */
int qtNearest(const QuadNode *node, const Boid flock[], float x, float y,
              int skip, float *bestDistSq)
{
    if (node == NULL || boxDistanceSq(node->box, x, y) >= *bestDistSq) return -1;

    int bestId = -1;
    if (isLeaf(node)) {
        for (int i = 0; i < node->boids.size; i++) {
            int id = node->boids.data[i];
            /* Skip the excluded boid (e.g., the querying boid itself). */
            if (id == skip) continue;

            float dx = flock[id].x - x;
            float dy = flock[id].y - y;
            float distSq = dx * dx + dy * dy;

            /* Update the best match if this boid is closer. */
            if (distSq < *bestDistSq) {
                *bestDistSq = distSq;
                bestId = id;
            }
        }
        return bestId;
    }

    /* Internal node: search the owning child first for tighter early pruning. */
    int first = childIndexFor(node, x, y);
    for (int k = 0; k < 4; k++) {
        int idx = (first + k) % 4;
        int foundId = qtNearest(node->child[idx], flock, x, y, skip, bestDistSq);
        if (foundId != -1) {
            bestId = foundId;
        }
    }
    return bestId;
}
