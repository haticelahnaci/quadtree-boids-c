# quadtree-boids-c
Spatial partitioning with a Quadtree for 2D boid flocking and nearest-neighbor benchmarks in C
# Quadtree vs. Brute Force for 2D Boid Flocking (C)

A C data structures implementation and benchmark comparing **brute-force** scanning, **per-frame quadtree rebuild**, and **incremental quadtree update** for 2D boid flocking simulation and nearest-neighbor queries.

Developed as Project #1 for the Data Structures course at Marmara University. The simulation harness and basic geometry helpers were provided as course boilerplate; the quadtree operations, flocking tree integration, incremental updater, nearest-neighbor pruning, and benchmark analysis are my implementation.

## What I Implemented

- **`quadtree.c`**
  - Core lifecycle & diagnostics: `qtCreate`, `qtFree`, `qtHeight`, `qtCountNodes`
  - Insertion & subdivision: `split`, `qtInsert` (capped at `MAX_DEPTH` to prevent infinite recursion on coincident points)
  - Spatial range query: `qtQuery` with bounding-box overlap pruning
  - Dynamic removal & compaction: `qtFindLeaf`, `merge`, `qtRemove` using **O(1) swap-with-last** removal and bottom-up merging when four leaf siblings hold at most `LEAF_CAPACITY` boids
  - Nearest-neighbor search: `qtNearest`, visiting the **owning child first** to tighten `bestDistSq` early and prune distant quadrants with `boxDistanceSq`
- **`boids.c`**
  - Tree construction & neighbor lookup: `buildTree`, `findNeighborsQuadtree` (queries a `2R × 2R` bounding square and filters candidates with squared distance to avoid `sqrt`)
  - Incremental maintenance: two-pass `updateTree` (Pass 1 removes out-of-leaf boids; Pass 2 reinserts them at their new positions)

## Benchmark Results

All measurements were produced with `./bench` compiled with **`-O2`** (200 timed frames after a 20-frame warm-up, seed `42`, random uniform start, single run each) on a `1000 × 700` world with `NEIGHBOR_RADIUS = 50`. Values are **milliseconds per frame**; *Upkeep* is the time spent building/freeing (`quadtree`) or incrementally updating (`update`) the tree.

| Boids | Brute Force | Quadtree | Update | Quadtree Upkeep | Update Upkeep |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 0.011 | 0.021 | 0.013 | 0.010 | 0.002 |
| 500 | 0.275 | 0.260 | 0.217 | 0.058 | 0.015 |
| 1,000 | 1.063 | 0.875 | 0.757 | 0.144 | 0.033 |
| 2,000 | 4.005 | 2.649 | 2.427 | 0.298 | 0.065 |
| 5,000 | 24.737 | 12.405 | 12.235 | 0.762 | 0.180 |
| 10,000 | 96.197 | 35.124 | 37.215 | 1.188 | 0.328 |

### Additional Measurements

- **Nearest-neighbor search** (5,000 queries on 10,000 boids): **1.38 ms** with the quadtree vs. **52.59 ms** brute force (**~38× faster**, ~0.28 µs vs. ~10.5 µs per query).
- **Degenerate cluster case** (1,000 boids at the exact same point): height **10** (`MAX_DEPTH`), **41 nodes** ($1 + 4 \times 10$), demonstrating why a depth cap is required (analogous to an unbalanced BST degenerating to $O(N)$).
- **Typical tree shape (random start):**
  - 1,000 boids: height 6, 709 nodes initially (901 at end)
  - 10,000 boids: height 8, 6,925 nodes initially (height 7, 5,469 at end)
- **Leaf transitions:** only **~15.3 out of 1,000 boids (~1.5%)** cross a leaf boundary per frame.

## Key Engineering Takeaways

1. **Break-even point lies between 100 and 500 boids.** At 100 boids, brute force beats the quadtree (0.011 vs. 0.021 ms) because fixed allocation, recursion, and pointer-chasing overhead dominate. From 1,000 boids onward, the quadtree wins clearly — cutting total frame time by **18% at 1,000**, **34% at 2,000**, **50% at 5,000**, and **64% (~2.7× faster) at 10,000** boids.
2. **Incremental updates cut tree upkeep by 72–80%, but not always total frame time.** Reusing the tree dropped upkeep from 1.188 ms to 0.328 ms at 10,000 boids, yet total frame time was **~6% slower** (37.215 vs. 35.124 ms). Since this was a single run, the cause wasn't isolated—plausible suspects are single-run noise or reduced memory locality / fragmentation across long-lived nodes compared to sequentially allocated nodes in a fresh rebuild.
3. **Why `updateTree` requires two passes.** Mixing removals and insertions in a single loop leaves the tree in an inconsistent state where a `split` triggered by an insert redistributes unprocessed boids using their *new* positions while future `qtFindLeaf`/`qtRemove` calls still search for them under their *old* positions. Separating Pass 1 (all removes) and Pass 2 (all inserts) keeps the tree valid throughout.
4. **Why nearest-neighbor speeds up much more than neighbor search (38× vs. 2.7×).** `qtNearest` needs only one point and tightens `bestDistSq` immediately, pruning almost the entire tree. A radius-50 neighbor query across 10,000 boids in a `1000 × 700` world returns roughly 110 neighbors per boid—work that both methods must still process every frame.
5. **Quadtree vs. uniform grid.** For uniform distributions and a fixed query radius, a flat uniform grid avoids allocation and pointer chasing ($O(1)$ cell indexing). A quadtree wins when densities are uneven or query radii vary (as in nearest-neighbor search).

## Notes on Running

This repository contains the core implementation files (`quadtree.c`, `boids.c`) showcasing my solution. Course-provided headers and the benchmark driver (`quadtree.h`, `boids.h`, `timer.h`, `bench.c`, `Makefile`) are intentionally omitted; to reproduce the timings, compile them together with `-O2` and `-lm`.
