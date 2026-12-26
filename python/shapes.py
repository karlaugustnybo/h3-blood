"""The made-up shapes of check.py and bench.py. The same seed gives the same shapes."""

from __future__ import annotations

import h3.api.numpy_int as h3n
import numpy as np
import shapely
from shapely.affinity import translate
from shapely.geometry import MultiPolygon, Polygon, box

import h3cover


def star(random: np.random.Generator, centre, size: float, corners: int, stretch: float = 1.0) -> np.ndarray:
    """A ring around a centre that does not cross itself."""
    # No gap reaches half a turn, so the centre is inside.
    angles = (np.arange(corners) + random.uniform(0, 0.45, corners)) * 2 * np.pi / corners
    radii = size * random.uniform(0.35, 1, corners)
    ring = np.column_stack([centre[0] + stretch * radii * np.cos(angles), centre[1] + radii * np.sin(angles)])
    ring[:, 1] = np.clip(ring[:, 1], -90, 90)
    return ring


def coast(random: np.random.Generator, centre, size: float, corners: int) -> np.ndarray:
    """A ring with bays of every size, whose corners follow each other closely as on a real coast."""
    turn = np.linspace(0, 2 * np.pi, corners, endpoint=False)
    waves = 2 ** np.arange(1, int(np.log2(corners)) - 1)
    phases = random.uniform(0, 2 * np.pi, len(waves))
    radii = size * np.exp(0.35 * np.sum([np.sin(wave * turn + phase) / wave**0.9 for wave, phase in zip(waves, phases)], axis=0))
    return np.column_stack([centre[0] + radii * np.cos(turn), centre[1] + radii * np.sin(turn)])


def bench_shapes(random: np.random.Generator):
    yield "tiny, 12 corners", Polygon(star(random, (20, 10), 0.02, 12))
    yield "small, 40 corners", Polygon(star(random, (20, 10), 0.3, 40))
    yield "small coast, 5,000 corners", Polygon(coast(random, (20, 10), 0.2, 5000))
    yield "small spikes, 2,000 corners", Polygon(star(random, (20, 10), 0.3, 2000))
    yield "medium, 300 corners", Polygon(star(random, (20, 10), 2, 300))
    yield "medium coast, 20,000 corners", Polygon(coast(random, (20, 10), 1.5, 20000))
    islands = [Polygon(coast(random, (20 + 0.5 * (at % 20), 10 + 0.5 * (at // 20)), 0.12, 50)) for at in range(400)]
    yield "400 islands, 20,000 corners", MultiPolygon(islands)
    yield "large, 12 corners", Polygon(star(random, (20, 10), 10, 12))
    yield "large coast, 100,000 corners", Polygon(coast(random, (20, 10), 6, 100000))


def grid_points(random: np.random.Generator, count: int) -> np.ndarray:
    """Points over the whole sphere, with many close to the poles and the date line."""
    longitudes = random.uniform(-180, 180, count)
    latitudes = np.degrees(np.arcsin(random.uniform(-1, 1, count)))
    tenth = count // 10
    longitudes[:tenth] = np.copysign(180 - 10 ** random.uniform(-9, 0, tenth), random.uniform(-1, 1, tenth))
    latitudes[tenth : 2 * tenth] = np.copysign(90 - 10 ** random.uniform(-9, 0, tenth), random.uniform(-1, 1, tenth))
    exact = [(x, y) for x in (-180, -90, 0, 90, 180) for y in (-90, -45, 0, 45, 90)]
    return np.vstack([np.column_stack([longitudes, latitudes]), np.array(exact, float)])


def wrap(geometry):
    """Longitudes brought to -180..180, so that rings over the date line jump as in source files."""
    return shapely.transform(geometry, lambda points: np.column_stack([(points[:, 0] + 180) % 360 - 180, points[:, 1]]))


def random_shapes(random: np.random.Generator, count: int):
    """Stars with holes and several components, everywhere but mostly in the hard places."""
    for number in range(count):
        size = 10 ** random.uniform(-3.5, 0.3)
        latitude = [np.degrees(np.arcsin(random.uniform(-1, 1))), random.choice([-1, 1]) * (90 - size * random.uniform(0, 3))][number % 4 == 0]
        longitude = [random.uniform(-180, 180), random.choice([-180, 180]) + size * random.uniform(-1, 1)][number % 3 == 0]
        stretch = min(1 / max(np.cos(np.radians(latitude)), 0.05), 5)
        parts = []
        for part in range(random.integers(1, 4)):
            middle = (longitude + 2.5 * part * size * stretch, latitude)
            holes = [star(random, middle, 0.15 * size, random.integers(3, 12), stretch)] if random.random() < 0.4 else []
            parts.append(Polygon(star(random, middle, size, random.integers(3, 40), stretch), holes))
        shape = parts[0] if len(parts) == 1 else MultiPolygon(parts)
        # Very large shapes only cost time in the reference, so coarser cells stand in for them.
        resolution = 7 if size < 0.5 else 5
        yield "random", shape, resolution
        if longitude < -179 or longitude > 179:
            yield "random, wrapped", wrap(shape), resolution


def contact_shapes(random: np.random.Generator, count: int, cell_polygons):
    """Shapes that share corners and sides with cells exactly, or miss them by the last bit."""
    chosen = list(h3cover.cells_at(grid_points(random, count)[:count], 7))
    chosen += [cell for pentagon in h3n.get_pentagons(7) for cell in h3n.grid_disk(int(pentagon), 1)]
    for latitude, longitude in ((90, 0), (-90, 0), (55, 90), (84, 179.999), (-84, -179.999), (0, 179.999)):
        for resolution in (3, 7):
            chosen += list(h3n.grid_disk(h3n.latlng_to_cell(latitude, longitude, resolution), 1))
    for cell in chosen:
        polygon = cell_polygons(np.array([cell], np.uint64))[0]
        for name, shape in contacts(random, polygon):
            yield name, shape, h3n.get_resolution(int(cell))


def contacts(random: np.random.Generator, polygon: Polygon):
    yield "a cell", polygon
    ring = shapely.get_coordinates(polygon)[:-1]
    centre = ring.mean(axis=0)
    at = random.integers(len(ring))
    corner, after = ring[at], ring[(at + 1) % len(ring)]
    side = after - corner
    inner = 0.5 * centre + 0.5 * corner
    aside = inner + 0.2 * side
    yield "a corner", Polygon([corner, inner, aside])
    for direction in (-np.inf, np.inf):
        yield "a corner missed by a bit", Polygon([np.nextafter(corner, direction), inner, aside])
    yield "a side", Polygon([corner, after, centre])
    outward = np.clip(corner + 0.4 * (corner - centre), [-540, -90], [540, 90])
    yield "a corner from outside", Polygon([corner, outward, outward + 0.3 * side])
    yield "along a side", Polygon([corner + 0.5 * side, corner + 1.5 * side, centre])
    frame = 1.8 * (ring - centre) + centre
    if abs(frame[:, 1]).max() < 90 and np.ptp(ring[:, 0]) < 90:
        yield "a hole that is a cell", Polygon(frame, [ring])


def large_shapes(random: np.random.Generator):
    # The sides have points in between, as an edge longer than half a turn is taken to cross the date line.
    def wide(low, high):
        return shapely.segmentize(box(-180, low, 180, high), 90)

    yield "world", wide(-90, 90), 3
    yield "world as one box, two long edges", box(-180, -90, 180, 90), 3
    yield "half", wide(0, 90), 4
    yield "band", wide(10, 11), 5
    yield "world with a hole", Polygon(wide(-90, 90).exterior, [star(random, (170, -40), 9, 12)]), 3
    for latitude in (89.999, 89.9, 85, -60, -89.99):
        resolution = 6 if abs(latitude) > 89 else 4
        pole = 90 if latitude > 0 else -90
        yield "cap", wide(min(latitude, pole), max(latitude, pole)), resolution
        depth = 0.3 * abs(latitude - pole)
        waves = [(x, latitude - np.sign(latitude) * depth * np.sin(x / 9) ** 2) for x in np.linspace(-180, 180, 73)]
        yield "wavy cap", Polygon([*waves, (180, pole), (-180, pole)]), resolution
        lower = [(x, y - np.sign(latitude) * 0.1 * depth) for x, y in waves]
        yield "one long edge on a latitude", Polygon([(-180, latitude), *lower, (180, latitude)]), resolution
    yield "next world", box(179, -1, 181, 1), 3
    yield "next world", translate(box(-2, 40, 3, 45), 360), 5
    yield "date line", Polygon([(179.99, -0.01), (-179.99, -0.01), (-179.99, 0.01), (179.99, 0.01)]), 7
    over = Polygon([(170, 0), (-170, 0.5), (-172, 3), (175, 2)])
    yield "date line", over, 5
    yield "date line in both forms", MultiPolygon([over, box(175, 20, 185, 25)]), 5
    yield "date line with a hole", Polygon(box(170, 0, 190, 9).exterior, [star(random, (180, 5), 2, 9)]), 5
    yield "detailed", Polygon(star(random, (20, 10), 10, 3000)), 5
    yield "detailed", Polygon(star(random, (20, 10), 40, 6000)), 4
