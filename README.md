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

## Build and test

You need Blood 0.0.23 and, for the Python side, [uv](https://docs.astral.sh/uv/). The library itself has no
dependencies, not even the system's mathematics library.

```sh
blood check && blood test && blood lint

# macOS; on Linux, name it bin/libh3cover.so
blood build h3cover --emit cdylib --lto thin --emit-header include/h3cover.h -o bin/libh3cover.dylib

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
library and h3o can disagree. No other difference was found. An earlier version of this library copied the arithmetic
of h3o bit for bit. Against it:

- 0 of 1,180,470 cells changed for the shapes of the benchmark, random shapes and large shapes.
- For shapes built to touch cells exactly at corners, 2,214 of about 8,706 cells changed when they were built on
  the corners of h3o, and 2,505 of about 10,518 on the corners of this library. Every changed cell lies within
  1.1e-10 degrees of merely touching.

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

From a Shapely polygon to a sorted NumPy array at resolution 7, validation included. One thread, best time, measured on
26 December 2026 on an 8 GB M1 in ordinary desktop use. The three libraries took turns, and gave the same cells for
every shape.

| shape | cells | h3cover, ms | h3o (h3ronpy 0.22), ms | H3 4.5 (h3-py), ms | times as fast as h3o | as H3 |
|---|---|---|---|---|---|---|
| tiny, 12 corners | 6 | 0.0084 | 0.049 | 0.16 | 5.9 | 19 |
| small, 40 corners | 391 | 0.035 | 1.70 | 0.92 | 49 | 27 |
| small coast, 5,000 corners | 351 | 0.16 | 10.5 | 8.59 | 65 | 53 |
| small spikes, 2,000 corners | 657 | 1.38 | 18.7 | 9.58 | 14 | 6.9 |
| medium, 300 corners | 17,127 | 1.34 | 90.1 | 76.6 | 67 | 57 |
| medium coast, 20,000 corners | 17,387 | 0.67 | 275 | 907 | 412 | 1,359 |
| 400 islands, 20,000 corners | 49,251 | 6.25 | 20,331 | 186 | 3,251 | 30 |
| large, 12 corners | 286,498 | 0.79 | 88.7 | 304 | 112 | 383 |
| large coast, 100,000 corners | 273,648 | 3.74 | 5,974 | 97,191 | 1,599 | 26,021 |

These are the nearest functions the other two offer: `geometry_to_cells` with `ContainmentMode.Covers`, and
`h3shape_to_cells_experimental` with `contain="overlap"`. They do not refuse the same shapes. H3 gets the shape
already converted to its own form. The three times above 5 seconds are from a single run.

Against the first version of this library, measured the same way in a run of its own:

| shape | first version, ms | now, ms | times as fast |
|---|---|---|---|
| tiny, 12 corners | 0.104 | 0.0092 | 11.3 |
| small, 40 corners | 0.501 | 0.037 | 13.6 |
| small coast, 5,000 corners | 2.7 | 0.16 | 16.5 |
| small spikes, 2,000 corners | 7.8 | 1.6 | 5.0 |
| medium, 300 corners | 15.8 | 1.5 | 10.8 |
| medium coast, 20,000 corners | 13.6 | 0.67 | 20.2 |
| 400 islands, 20,000 corners | 63.5 | 6.2 | 10.3 |
| large, 12 corners | 8.6 | 0.81 | 10.6 |
| large coast, 100,000 corners | 74 | 3.8 | 19.5 |

No row got slower. The spikes gained least. Their long thin edges give some 50,000 to 62,000 pairs of edges whose
boxes really overlap, and comparing these pairs one by one to see that the shape is valid takes about 70% of the
time. A sweep over all edges could bring an estimated 8 times instead of 5, for much more code.

One call uses one thread. Covering 400 coasts of 5,000 corners took 139 ms from one thread and 56 ms from four, 2.5
times as fast. An earlier run, under load, gave 1.7 times.

## Licences

| files | licence |
|---|---|
| `h3cover/cell.blood`, `h3cover/tables.blood` | derived from H3 (Apache-2.0) and h3o (BSD-3-Clause), modified |
| the table `FACES` in `python/fit_maths.py` | from H3 (Apache-2.0) |
| everything else | 0BSD, see `LICENSE` |

`NOTICE` has the full text of both licences. A built library contains the derived parts, so pass `NOTICE` on
with it.
