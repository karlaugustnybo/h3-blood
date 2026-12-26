"""Compare the library with H3 (h3), h3o (h3ronpy) and GEOS (Shapely), and with slow exact arithmetic.

All shapes are made up from a seed. Name parts to run only those, for example in two processes at once.
Any difference that is not explained fails. DIGEST pins every bit, so all platforms must agree.
"""

from __future__ import annotations

import argparse
import hashlib
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction

import h3.api.numpy_int as h3n
import numpy as np
import shapely
from h3ronpy import ContainmentMode
from h3ronpy.vector import cells_to_wkb_polygons, geometry_to_cells
from shapely.affinity import translate
from shapely.geometry import MultiPolygon, Polygon, box

import h3cover
import shapes

# What run_digest gives on every supported platform.
DIGEST = "b838dd3ed831193f2eff6f7d49c682ea96084cd9d873e94d4d03949732aa10d2"
# Results up to this size are tested cell by cell with everything around them, larger ones by sample.
CELLS_TESTED_MAX = 3000


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--points", type=int, default=3000, help="random points per resolution")
    parser.add_argument("--shapes", type=int, default=3000, help="random shapes, and cells to touch")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("parts", nargs="*", help=", ".join(PARTS))
    arguments = parser.parse_args()
    for part in arguments.parts or PARTS:
        # Each part has its own numbers, so it gives the same cases alone.
        started = time.perf_counter()
        PARTS[part](np.random.default_rng([arguments.seed, list(PARTS).index(part)]), arguments)
        print(f"PASS {part} in {time.perf_counter() - started:.1f} s", flush=True)


# The grid.


def angles(left: np.ndarray, right: np.ndarray) -> np.ndarray:
    """The angle in degrees between points given as longitude and latitude."""
    a, b = np.radians(left), np.radians(right)
    east = np.sin((a[..., 0] - b[..., 0]) / 2) ** 2 * np.cos(a[..., 1]) * np.cos(b[..., 1])
    return np.degrees(2 * np.arcsin(np.sqrt(np.sin((a[..., 1] - b[..., 1]) / 2) ** 2 + east)))


def share_of_tolerance(left: np.ndarray, right: np.ndarray) -> float:
    """The largest angle between points as a share of the tolerance, 1e-12 + 5e-14 / cos(latitude) degrees.

    The references take the arcsine of the latitude's sine, whose rounding error grows that way towards
    the poles. 1e-12 degrees is a tenth of a micrometre, some 35 units in the last place of a longitude."""
    tolerance = 1e-12 + 5e-14 / np.maximum(np.cos(np.radians(right[..., 1])), 1e-9)
    return float((angles(left, right) / tolerance).max())


def some_cells(random: np.random.Generator, resolution: int, count: int) -> np.ndarray:
    """Every cell of a coarse resolution, otherwise random ones and the surroundings of the pentagons."""
    if resolution < 4:
        return np.array(sorted(h3n.uncompact_cells(h3n.get_res0_cells(), resolution)), np.uint64)
    at_points = np.array([h3n.latlng_to_cell(y, x, resolution) for x, y in shapes.grid_points(random, count)], np.uint64)
    around = [h3n.grid_disk(int(cell), 3).astype(np.uint64) for cell in h3n.get_pentagons(resolution)]
    return np.unique(np.concatenate([at_points, *around]))


def run_grid(random: np.random.Generator, arguments: argparse.Namespace) -> None:
    errors, totals = {"H3": 0.0, "h3o": 0.0}, Counter()
    for resolution in range(16):
        points = shapes.grid_points(random, arguments.points)
        expected = np.array([h3n.latlng_to_cell(y, x, resolution) for x, y in points], np.uint64)
        actual = h3cover.cells_at(points, resolution)
        assert np.array_equal(actual, expected), (resolution, points[actual != expected][:3])
        cells = some_cells(random, resolution, arguments.points)
        centres = h3cover.centres(cells)
        errors["H3"] = max(errors["H3"], share_of_tolerance(centres, np.array([h3n.cell_to_latlng(int(cell))[::-1] for cell in cells])))
        assert np.array_equal(h3cover.cells_at(centres, resolution), cells)
        compare_corners(cells, errors)
        for above in range(resolution + 1):
            assert np.array_equal(h3cover.parents(cells, above), [h3n.cell_to_parent(int(cell), above) for cell in cells])
        for radius, chosen in ((1, cells[:: max(1, len(cells) // 2000)]), (4, cells[:: max(1, len(cells) // 200)])):
            for cell, disk in zip(chosen, h3cover.disks(chosen, radius), strict=True):
                assert np.array_equal(disk, np.unique(h3n.grid_disk(int(cell), radius)).astype(np.uint64)), hex(cell)
            totals["disks"] += len(chosen)
        totals.update(points=len(points), cells=len(cells))
    assert max(errors.values()) < 1.0, errors
    print("grid, resolutions 0 to 15:", ", ".join(f"{value} {name}" for name, value in totals.items()), "without a difference")
    print("  corners and centres, at most:", ", ".join(f"{error:.2f} of the tolerance from {name}" for name, error in errors.items()))


def compare_corners(cells: np.ndarray, errors: dict[str, float]) -> None:
    corners, counts = h3cover.boundaries(cells)
    native = shapely.from_wkb(np.asarray(cells_to_wkb_polygons(cells)))
    for cell, ring, count, polygon in zip(cells, corners, counts, native, strict=True):
        for name, reference in (("H3", np.array(h3n.cell_to_boundary(int(cell)))[:, ::-1]), ("h3o", shapely.get_coordinates(polygon)[:-1])):
            assert len(reference) == count, hex(cell)
            errors[name] = max(errors[name], share_of_tolerance(ring[:count], reference))


def run_sides(random: np.random.Generator, arguments: argparse.Namespace) -> None:
    """Neighbours must give their common side bit for bit, or a shape could slip in between them."""
    for resolution in range(4):
        corners, counts = h3cover.boundaries(some_cells(random, resolution, 0))
        corners[..., 0][corners[..., 0] == -180] = 180
        sides = Counter()
        for ring, count in zip(corners, counts, strict=True):
            places = list(map(tuple, ring[:count]))
            sides.update(zip(places, places[1:] + places[:1], strict=True))
        assert all(count == 1 and sides[after, before] == 1 for (before, after), count in list(sides.items()))
        print(f"sides: all {len(sides)} of resolution {resolution} are the same from either cell")


def run_heights(random: np.random.Generator, arguments: argparse.Namespace) -> None:
    """fill.blood looks for untouched cells only in shapes higher than 10 / sqrt(7)^resolution degrees."""
    lowest = np.inf
    for resolution in range(16):
        bounds = shapely.bounds(cell_polygons(some_cells(random, resolution, arguments.points)))
        lowest = min(lowest, (bounds[:, 3] - bounds[:, 1]).min() * 7 ** (resolution / 2) / 10)
    assert lowest > 1.2
    print(f"heights: cells are at least {lowest:.2f} times as high as the search assumes")


def run_refusals(random: np.random.Generator, arguments: argparse.Namespace) -> None:
    cell = np.array([0x870B9332AFFFFFF], np.uint64)
    for expected, function, given in (
        ("bad cell", h3cover.centres, (np.zeros(1, np.uint64),)),
        ("bad cell", h3cover.centres, (cell | np.uint64(1 << 63),)),
        ("bad point", h3cover.cells_at, (np.array([0.0, 90.1]), 7)),
        ("bad point", h3cover.cells_at, (np.array([np.nan, 0.0]), 7)),
        ("bad resolution", h3cover.cells_at, (np.zeros(2), 16)),
        ("bad resolution", h3cover.parents, (cell, 8)),
        ("bad resolution", h3cover.cover, (box(0, 0, 1, 1), 16)),
        ("bad coordinate", h3cover.cover, (box(0, 0, 1, 90.1), 7)),
        ("bad coordinate", h3cover.cover, (box(0, 0, 540.1, 1), 7)),
        ("not a polygon", h3cover.cover, (shapely.Point(1, 2), 7)),
        ("not a polygon", h3cover.cover, (shapely.LineString(np.random.default_rng(1).random((3000, 2))), 7)),
        ("empty", h3cover.cover, (Polygon(), 7)),
        ("empty", h3cover.cover, (MultiPolygon(), 7)),
    ):
        assert refusal(function, *given) == expected, (function.__name__, given, refusal(function, *given))
    bits = random.integers(0, 2**63, 20000, dtype=np.uint64)
    near = cell ^ (np.uint64(1) << random.integers(0, 64, 20000, dtype=np.uint64))
    accepted = 0
    for value in np.concatenate([bits, near]):
        valid = refusal(h3cover.centres, np.array([value])) is None
        assert valid == h3n.is_valid_cell(int(value)), hex(value)
        accepted += valid
    print(f"refusals: each by its name, and {accepted} of 40000 random numbers are cells, as in H3")


def refusal(function, *given) -> str | None:
    try:
        function(*given)
    except h3cover.Refused as error:
        return str(error)
    return None


# Coverage.


def continuous(ring: np.ndarray) -> np.ndarray:
    """A closed ring whose longitudes never jump by more than half a turn."""
    steps = np.diff(ring[:, 0])
    turns = np.cumsum(np.where(steps > 180, -360, np.where(steps < -180, 360, 0)))
    result = ring.copy()
    result[1:, 0] += turns
    return result if turns[-1] == 0 else np.vstack([result, result[:1]])


def unwrapped(geometry):
    """The shape made continuous over the date line. A ring that this would break has its long edge along
    a latitude on purpose, and stays. The library has refused everything that fits neither."""
    parts = [(polygon, moved(polygon)) for polygon in shapely.get_parts(geometry)]
    chosen = [other if Polygon(other.exterior).is_valid else polygon for polygon, other in parts]
    return chosen[0] if len(chosen) == 1 else MultiPolygon(chosen)


def moved(polygon: Polygon) -> Polygon:
    rings = [continuous(shapely.get_coordinates(ring)) for ring in (polygon.exterior, *polygon.interiors)]
    return Polygon(rings[0], rings[1:])


def cell_polygons(cells: np.ndarray) -> np.ndarray:
    """The library's boundaries as polygons in the plane, continuous and closed along a pole inside."""
    corners, counts = h3cover.boundaries(cells)
    polygons = np.empty(len(cells), object)
    for count in np.unique(counts):
        chosen = np.flatnonzero(counts == count)
        polygons[chosen] = shapely.polygons(corners[chosen, :count])
    bounds = shapely.bounds(polygons)
    for at in np.flatnonzero(bounds[:, 2] - bounds[:, 0] > 180):
        ring = continuous(shapely.get_coordinates(polygons[at]))
        if abs(ring[-2, 0] - ring[0, 0]) > 180:
            pole = np.copysign(90, ring[:, 1].mean())
            ring = np.vstack([ring[:-1], [(ring[-2, 0], pole), (ring[0, 0], pole)]])
        polygons[at] = Polygon(ring)
    return polygons


def copies(shape):
    """The unwrapped shape in every copy of the world where a cell can be."""
    for turn in range(-3, 4):
        copy = translate(shape, 360 * turn) if turn else shape
        if copy.bounds[0] <= 540 and copy.bounds[2] >= -540:
            yield copy


def touching(shape, cells: np.ndarray) -> np.ndarray:
    """Which cells GEOS says an unwrapped shape touches."""
    polygons, hits = cell_polygons(cells), np.zeros(len(cells), bool)
    for copy in copies(shape):
        shapely.prepare(copy)
        hits |= shapely.intersects(copy, polygons)
    return hits


def candidates(shape, resolution: int) -> np.ndarray:
    """What h3o finds for an unwrapped shape, and the cell that H3 finds for every corner."""
    found = [np.array([h3n.latlng_to_cell(y, x, resolution) for x, y in shapely.get_coordinates(shape)], np.uint64)]
    for copy in copies(shape):
        for part in shapely.get_parts(shapely.intersection(copy, box(-180, -90, 180, 90))):
            if part.geom_type == "Polygon" and part.area > 0:
                cells = geometry_to_cells(part, resolution, containment_mode=ContainmentMode.Covers)
                found.append(np.asarray(cells).astype(np.uint64))
    return np.unique(np.concatenate(found))


def halo(cells: np.ndarray, resolution: int) -> np.ndarray:
    """The cells and two rings around them, or all cells of a coarse resolution."""
    if resolution <= 3:
        return np.array(sorted(h3n.uncompact_cells(h3n.get_res0_cells(), resolution)), np.uint64)
    return np.unique(np.concatenate([h3n.grid_disk(int(cell), 2) for cell in cells])).astype(np.uint64)


def compare_cover(random: np.random.Generator, cases) -> None:
    """The cells must be exactly those that GEOS says touch, among all that anyone names and their
    surroundings. Shapes that GEOS calls invalid must be refused."""
    totals, cells, tested = Counter(), 0, 0
    for name, geometry, resolution in cases:
        problem = refusal(h3cover.cover, geometry, resolution)
        beyond = abs(shapely.get_coordinates(geometry)[:, 1]).max() > 90
        if beyond or not geometry.is_valid:
            assert problem == "bad coordinate" if beyond else problem is not None, (name, problem, geometry.wkt)
            totals[f"{name} (refused)"] += 1
            continue
        if problem is not None:
            # Valid as given, so it must be invalid or too far around the world once it is continuous.
            shape = MultiPolygon([moved(polygon) for polygon in shapely.get_parts(geometry)])
            assert problem == "bad unwrap", (name, problem, geometry.wkt)
            assert not shape.is_valid or max(-shape.bounds[0], shape.bounds[2]) > 900, (name, geometry.wkt)
            totals[f"{name} (refused)"] += 1
            continue
        actual, shape = h3cover.cover(geometry, resolution), unwrapped(geometry)
        assert (np.diff(actual.astype(np.int64)) > 0).all()
        named = candidates(shape, resolution)
        around = np.setxor1d(actual, named)
        sample = np.union1d(actual, named)
        if len(sample) > CELLS_TESTED_MAX:
            sample = random.choice(sample, CELLS_TESTED_MAX // 10, replace=False)
        around = np.union1d(around, halo(sample, resolution))
        hits = touching(shape, around)
        wrong = around[hits != np.isin(around, actual)]
        assert len(wrong) == 0, (name, resolution, [hex(cell) for cell in wrong[:5]], shapely.to_wkt(geometry, rounding_precision=-1)[:400])
        totals[name] += 1
        cells, tested = cells + len(actual), tested + len(around)
    print(f"cover: {cells} cells, {tested} tested with GEOS;", ", ".join(f"{count} {name}" for name, count in totals.items()))


def run_exact(random: np.random.Generator, arguments: argparse.Namespace) -> None:
    """Small shapes in contact with cells, decided in fractions without H3 or GEOS."""
    tested = 0
    for name, geometry, resolution in shapes.contact_shapes(random, arguments.shapes // 20, cell_polygons):
        if refusal(h3cover.cover, geometry, resolution) is not None or len(geometry.interiors) or geometry.bounds[2] - geometry.bounds[0] > 90:
            continue
        actual = h3cover.cover(geometry, resolution)
        cells = np.unique(np.concatenate(h3cover.disks(actual, 1)))
        # The library moves a shape to another copy of the world in doubles too, before it compares exactly.
        rings = [(copy.bounds, fractions_of(copy)) for copy in copies(geometry)]
        for cell, polygon in zip(cells, cell_polygons(cells), strict=True):
            other = fractions_of(polygon)
            west, _, east, _ = polygon.bounds
            hit = any(meet(other, ring) for bounds, ring in rings if bounds[0] <= east and bounds[2] >= west)
            assert hit == (cell in actual), (name, hex(cell), geometry.wkt)
            tested += 1
    print(f"exact: {tested} pairs of a shape and a cell decided in fractions, without a difference")


def fractions_of(polygon: Polygon) -> list[tuple[Fraction, Fraction]]:
    return [(Fraction(x), Fraction(y)) for x, y in polygon.exterior.coords]


def meet(first: list, second: list) -> bool:
    """Whether two closed rings with their insides share a point."""
    if any(segments_meet(*a, *b) for a in zip(first, first[1:]) for b in zip(second, second[1:])):
        return True
    return holds(first, second[0]) or holds(second, first[0])


def turn(a, b, c) -> Fraction:
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def segments_meet(a, b, c, d) -> bool:
    for axis in (0, 1):
        if max(a[axis], b[axis]) < min(c[axis], d[axis]) or max(c[axis], d[axis]) < min(a[axis], b[axis]):
            return False
    return turn(a, b, c) * turn(a, b, d) <= 0 and turn(c, d, a) * turn(c, d, b) <= 0


def holds(ring: list, point) -> bool:
    crossings = [(a, b) for a, b in zip(ring, ring[1:]) if (a[1] > point[1]) != (b[1] > point[1])]
    return sum((turn(a, b, point) > 0) == (b[1] > a[1]) for a, b in crossings) % 2 == 1


# Validity and layouts.


def grid_ring_shapes(random: np.random.Generator, count: int):
    """Rings between random points of a small grid, where touching, folding and crossing are common."""
    for number in range(count):
        rings = [random.integers(0, 7, (random.integers(3, 7), 2)).astype(float) for _ in range(1 + number % 3)]
        if number % 4 == 1:
            yield Polygon(8 * np.array([(-1, -1), (2, -1), (2, 2), (-1, 2)]), rings)
        elif number % 4 == 3:
            yield Polygon(rings[0], rings[1:])
        else:
            yield MultiPolygon([Polygon(ring) for ring in rings])


def run_validity(random: np.random.Generator, arguments: argparse.Namespace) -> None:
    """The library must accept all that GEOS calls valid. What it accepts beyond that must be of the kinds
    that shape.blood says it does not detect."""
    totals = Counter()
    for shape in grid_ring_shapes(random, 10 * arguments.shapes):
        problem = refusal(h3cover.cover, shape, 0)
        assert problem in (None, "invalid", "too few points"), problem
        if shape.is_valid:
            assert problem is None, (problem, shape.wkt)
            totals["valid"] += 1
        elif problem is not None:
            totals["refused"] += 1
        else:
            totals[undetected_kind(shape)] += 1
    print("validity:", ", ".join(f"{number} {kind}" for kind, number in totals.most_common()))


def undetected_kind(shape) -> str:
    reason = shapely.is_valid_reason(shape)
    corners = [set(map(tuple, ring.coords)) for polygon in shapely.get_parts(shape) for ring in (polygon.exterior, *polygon.interiors)]
    if reason.startswith("Interior is disconnected"):
        assert any(a & b for at, a in enumerate(corners) for b in corners[:at]) or len(corners) > 2, shape.wkt
    else:
        # The rings meet only at a corner of one of them.
        place = tuple(map(float, reason.split("[")[1].rstrip("]").split()))
        assert any(place in ring for ring in corners), (reason, shape.wkt)
    return f"undetected: {reason.split('[')[0]}"


def run_bytes(random: np.random.Generator, arguments: argparse.Namespace) -> None:
    """All forms of well-known binary, and damaged ones, which must never stop the library."""
    compared = 0
    for _, shape, resolution in shapes.random_shapes(random, arguments.shapes // 10):
        high = shapely.force_3d(shape, 5.0)
        forms = [shapely.to_wkb(shape, byte_order=order) for order in (0, 1)]
        forms += [shapely.to_wkb(high, byte_order=order, flavor=flavor) for order in (0, 1) for flavor in ("iso", "extended")]
        forms.append(shapely.to_wkb(shapely.set_srid(high, 4326), include_srid=True))
        answers = {answer(form, resolution) for form in forms} | {answer_from_arrays(shape, resolution)}
        assert len(answers) == 1, shape.wkt
        compared += len(forms)
    whole = shapely.to_wkb(MultiPolygon([box(0, 0, 1, 1), Polygon(box(2, 2, 5, 5).exterior, [box(3, 3, 4, 4).exterior])]))
    for damaged in (whole + b"\0", *(whole[:size] for size in range(len(whole)))):
        assert refusal(h3cover.cover, damaged, 3) == "damaged bytes", len(damaged)
    outcomes = Counter()
    for _ in range(4 * arguments.shapes):
        changed = bytearray(whole)
        changed[random.integers(len(whole))] ^= 1 << random.integers(8)
        outcomes[refusal(h3cover.cover, bytes(changed), 3) or "accepted"] += 1
    print(f"bytes: {compared} forms equal to the arrays; with one bit changed:", ", ".join(f"{number} {kind}" for kind, number in outcomes.most_common()))


def answer(shape, resolution: int) -> bytes | str:
    return refusal(h3cover.cover, shape, resolution) or h3cover.cover(shape, resolution).tobytes()


def answer_from_arrays(shape, resolution: int) -> bytes | str:
    before, h3cover.WKB_CORNERS_MAX = h3cover.WKB_CORNERS_MAX, -1
    try:
        return answer(shape, resolution)
    finally:
        h3cover.WKB_CORNERS_MAX = before


def run_threads(random: np.random.Generator, arguments: argparse.Namespace) -> None:
    """Calls from several threads at once give what they give alone."""
    cases = [(shape, resolution) for _, shape, resolution in shapes.random_shapes(random, arguments.shapes)]
    alone = [answer(*case) for case in cases]
    with ThreadPoolExecutor(4) as pool:
        assert list(pool.map(lambda case: answer(*case), cases)) == alone
    print(f"threads: {len(cases)} shapes from 4 threads as from one")


def run_digest(random: np.random.Generator, arguments: argparse.Namespace) -> None:
    """A checksum of cells, centres, corners, coverages and refusals. Its inputs do not depend on the platform's
    own sine and cosine, which differ in the last bit: they are random numbers, or rounded to six decimals."""
    random, digest = np.random.default_rng(1), hashlib.sha256()
    for resolution in range(16):
        points = random.uniform((-180, -90), (180, 90), (20000, 2))
        cells = h3cover.cells_at(points, resolution)
        corners, counts = h3cover.boundaries(cells)
        for array in (cells, h3cover.centres(cells), corners, counts):
            digest.update(array.tobytes())
    for _, geometry in shapes.bench_shapes(random):
        digest.update(h3cover.cover(shapely.transform(geometry, lambda points: np.round(points, 6)), 7).tobytes())
    for _ in range(5000):
        corner = random.uniform((-180, -89), (180, 89))
        digest.update(h3cover.cover(Polygon(corner + random.uniform(-0.1, 0.1, (3, 2))), 7).tobytes())
    for shape in grid_ring_shapes(random, 10000):
        found = answer(shape, 0)
        digest.update(found if isinstance(found, bytes) else found.encode())
    print("digest:", digest.hexdigest())
    assert digest.hexdigest() == DIGEST


PARTS = {
    "grid": run_grid,
    "sides": run_sides,
    "heights": run_heights,
    "refusals": run_refusals,
    "large": lambda random, arguments: compare_cover(random, shapes.large_shapes(random)),
    "contact": lambda random, arguments: compare_cover(random, shapes.contact_shapes(random, arguments.shapes // 15, cell_polygons)),
    "random": lambda random, arguments: compare_cover(random, shapes.random_shapes(random, arguments.shapes)),
    "exact": run_exact,
    "validity": run_validity,
    "bytes": run_bytes,
    "threads": run_threads,
    "digest": run_digest,
}


if __name__ == "__main__":
    main()
