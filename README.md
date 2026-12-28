# h3-blood

Which H3 cells does a polygon touch? This library answers that exactly and quickly. It is written in
[Blood](https://github.com/anomalyco/blood), has a C interface, and comes with a small Python wrapper.

```python
import h3cover
from shapely.geometry import Polygon

cells = h3cover.cover(Polygon([(12, 55), (13, 55), (12.5, 56)]), 5)   # 31 cells, ascending, as uint64
```

`cover` gives the sorted, unique cells of one resolution (0 to 15) that share at least one point with a
polygon or multipolygon. Boundaries count on both sides, so a cell that is only touched at a corner is
included. Sides are straight lines in longitude and latitude, as in Shapely and PostGIS geometry. Holes,
several components, the date line and the poles are handled.

This is an independent project. It is not affiliated with or endorsed by Uber or the authors of h3o, and it
covers only a small part of H3: coverage, and what is needed to check it (cells at points, centres,
boundaries, parents and disks).

## Download

[Releases](https://github.com/karlaugustnybo/h3-blood/releases) have the built library for macOS arm64, Linux x86-64 and Linux
arm64, with the C header and the Python wrapper, which finds the library by itself. macOS blocks libraries that a browser
downloaded; `xattr -dr com.apple.quarantine <folder>` lets this one through.

## Build and test

You need Blood 0.0.25 and, for the Python side, [uv](https://docs.astral.sh/uv/). The library itself has no
dependencies, not even the system's mathematics library.

```sh
blood check && blood test && blood lint

# macOS; on Linux, name it bin/libh3cover.so
blood build h3cover --emit cdylib --lto full --emit-header include/h3cover.h -o bin/libh3cover.dylib

uv run --no-project --with-requirements python/requirements.txt python python/check.py
uv run --no-project --with-requirements python/requirements.txt python python/bench.py --references --threads 4
```

The wrapper is the one file `python/h3cover.py`, and needs NumPy and Shapely. It loads the library for the
platform from `bin/`, or the one that `H3COVER_LIBRARY` names.

## Platforms

| platform | status |
|---|---|
| macOS, Apple silicon | all tests and checks run |
| Linux, arm64 | all tests and checks run |
| Linux, x86-64 | all tests and checks run |
| Windows, Macs with Intel | not supported |

The same input gives the same bits on all three. `check.py` holds a checksum of cells, centres, corners,
coverages and refusals to prove it. The workflow in `.github/workflows` runs everything on real machines of
all three kinds on every push.

**Docker on a Mac:** x86-64 containers there may run under Apple's Rosetta, which translates part of this
library wrongly: in one place, 1 - 0 comes out as 0. Valid shapes with level or upright edges are then refused
as invalid. The same file gives the right answers under QEMU. `check.py digest` fails where this happens. Use
the arm64 library in an arm64 container instead.

## Use from C

```c
#include "h3cover.h"

double points[] = {12.0, 55.0, 13.0, 55.0, 12.5, 56.0, 12.0, 55.0};  /* longitude, latitude */
uint64_t rings[] = {0, 4}, components[] = {0, 1};                    /* offsets */
uint64_t cells[1000], count = 0;
uint32_t problem = h3cover_cover(points, 8, rings, 2, components, 2, 5, cells, 1000, &count, 1);
if (problem != 0 || blood_last_trap_code() != 0) { /* refused */ }
```

`h3cover_cover_wkb` takes well-known binary instead. The caller owns all memory. `count` becomes the number of
cells even if they do not all fit, so a second call can bring enough room. Read `blood_last_trap_code()` after
every call: a call that broke a rule of the interface, such as an array of the wrong size, also returns 0.

Calls share nothing, so threads can cover shapes side by side. One call uses one thread.

## What is refused

Nothing is repaired or guessed. A shape that is refused gives an error by name:

| number | name | meaning |
|---|---|---|
| 1 to 4 | bad cell, bad point, bad resolution, bad radius | |
| 5 | bad layout | offsets that do not fit the arrays |
| 6 | empty | |
| 7 | too large | more than 16,777,216 points |
| 8 | bad coordinate | not finite, latitude beyond 90 or longitude beyond 540 degrees |
| 9 | open ring | the last point is not the first |
| 10 | too few points | |
| 11 | invalid | edges cross or overlap, a ring touches itself, a hole is outside, components overlap |
| 12 | bad unwrap | invalid once it is continuous over the date line, or then beyond 900 degrees |
| 13 | too complex | more than 1,073,741,824 pairs of edges to compare |
| 14, 15 | damaged bytes, not a polygon | |

A step of more than 180 degrees between two points is taken as a step over the date line. The shape has to be
valid both as it is given and once it is continuous, and a ring that jumps from 179 to -179 often is not valid
as given. Longitudes beyond 180 avoid that: write 181 rather than -179.

Three rare kinds of invalid shape are accepted: rings that cross each other exactly at a corner, holes
that together cut the inside in two by touching, and rings that have all their points on other rings.

## How exact

Whether a shape touches a cell is decided exactly for the corners of the cell in double precision, with
Shewchuk-style predicates (except for nonzero coordinates below about 1e-146).

The corners themselves are rounded, as in every implementation of H3. This library computes them with its own
arithmetic, so that every platform agrees. They therefore differ from those of h3o and H3 in the last bits, by
less than 1e-12 + 5e-14 / cos(latitude) degrees. That is about a ten-millionth of a metre. `check.py` tests this
bound, and the largest difference it finds is about a quarter of it.

So for a shape that comes closer than that to a corner or side of a cell without clearly crossing it, this
library and h3o can disagree. No other difference was found.

## What the checks compare

`check.py` needs no data. It makes its shapes up, and compares with public libraries:

- the grid with H3 and h3o: cells at points, centres, corners, parents and disks;
- coverages with GEOS, through Shapely, cell by cell with everything around them, including shapes built to touch
  corners and sides;
- the exact predicates with slow ones in fractions;
- validity with GEOS;
- well-known binary in all its forms, and damaged;
- calls from several threads;
- the checksum that all platforms share.

## Speed

**About 117x faster than both h3o and Uber's H3 on average**, over nine shapes on one thread (geometric mean; the medians are 67x
and 54x).

| Shape to cover | Cells | H3 | h3o | h3-blood | Speedup over the quicker |
|---|---:|---:|---:|---:|---:|
| Large coast, 100,000 corners | 273,648 | 97.2 s | 5.97 s | 3.7 ms | **1,599x** |
| Medium coast, 20,000 corners | 17,387 | 907 ms | 275 ms | 0.67 ms | **412x** |
| Small coast, 5,000 corners | 351 | 8.6 ms | 10.5 ms | 0.16 ms | **53x** |
| 400 islands, 20,000 corners | 49,251 | 186 ms | 20.3 s | 6.3 ms | **30x** |
| Tiny, 12 corners | 6 | 0.16 ms | 0.049 ms | 0.0084 ms | **5.9x** |

From a Shapely polygon to a sorted array of resolution 7 cells, on an Apple M1. All three gave the same cells.

[BENCHMARKS.md](BENCHMARKS.md) has every shape, how it was measured, and threads.

## Licences

| files | licence |
|---|---|
| `h3cover/cell.blood`, `h3cover/tables.blood` | derived from H3 (Apache-2.0) and h3o (BSD-3-Clause), modified |
| the table `FACES` in `python/fit_maths.py` | from H3 (Apache-2.0) |
| everything else | 0BSD, see `LICENSE` |

`NOTICE` has the full text of both licences. A built library contains the derived parts, so pass `NOTICE` on
with it.
