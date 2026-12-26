"""Time the coverage of nine made-up shapes at resolution 7, from a polygon to an ascending array of cells."""

from __future__ import annotations

import argparse
import time
from collections.abc import Callable
from concurrent.futures import ThreadPoolExecutor

import h3.api.numpy_int as h3n
import h3cover
import numpy as np
import shapes
from h3ronpy import ContainmentMode
from h3ronpy.vector import geometry_to_cells

RESOLUTION = 7


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seconds", type=float, default=1.0, help="time per shape and library")
    parser.add_argument("--references", action="store_true", help="also time h3o and H3, and compare their cells")
    parser.add_argument("--threads", type=int, default=0, help="also cover 400 shapes from this many threads")
    arguments = parser.parse_args()
    names = ("h3cover", "h3o", "H3") if arguments.references else ("h3cover",)
    print("| shape | cells |", " | ".join(f"{name}, ms" for name in names), "|\n|---|---|" + "---|" * len(names))
    for name, geometry in shapes.bench_shapes(np.random.default_rng(1)):
        functions = [lambda: h3cover.cover(geometry, RESOLUTION)]
        if arguments.references:
            functions += references(geometry)
        times, answers = best_times(functions, arguments.seconds)
        # These shapes keep clear of the corners of cells, so rounding makes no difference.
        assert all(np.array_equal(answer, answers[0]) for answer in answers), name
        print(f"| {name} | {len(answers[0]):,} |", " | ".join(milliseconds(best) for best in times), "|", flush=True)
    if arguments.threads:
        bench_threads(arguments.threads, arguments.seconds)


def milliseconds(seconds: float) -> str:
    return f"{1000 * seconds:,.{0 if seconds > 0.1 else 1 if seconds > 0.01 else 4}f}"


def references(geometry) -> list[Callable]:
    """The nearest that h3o and H3 offer, though they do not refuse the same shapes. H3 gets the shape in its own
    form, because converting it takes Python long. Both answers are sorted, which takes little of the time."""
    shape = h3n.geo_to_h3shape(geometry)
    return [
        lambda: np.sort(np.asarray(geometry_to_cells(geometry, RESOLUTION, containment_mode=ContainmentMode.Covers)).astype(np.uint64)),
        lambda: np.sort(np.asarray(h3n.h3shape_to_cells_experimental(shape, RESOLUTION, contain="overlap")).astype(np.uint64)),
    ]


def best_times(functions: list[Callable], seconds_max: float) -> tuple[list[float], list]:
    """The best time of each function and its answer. They take turns, so a busy machine slows all of them
    alike, until each has had its time. One that takes longer than that runs once."""
    best, spent, answers = [np.inf] * len(functions), [0.0] * len(functions), [None] * len(functions)
    while min(spent) < seconds_max:
        for at, function in enumerate(functions):
            if spent[at] < seconds_max:
                started = time.perf_counter()
                answers[at] = function()
                seconds = time.perf_counter() - started
                best[at] = min(best[at], seconds)
                spent[at] += seconds
    return best, answers


def bench_threads(threads: int, seconds_max: float) -> None:
    """The library uses one thread per call. This is what a caller gains by covering shapes side by side."""
    random = np.random.default_rng(2)
    many = [shapes.Polygon(shapes.coast(random, (20, 10), 1.5, 5000)) for _ in range(400)]
    with ThreadPoolExecutor(threads) as pool:
        (alone, together), _ = best_times([
            lambda: [h3cover.cover(shape, RESOLUTION) for shape in many],
            lambda: list(pool.map(lambda shape: h3cover.cover(shape, RESOLUTION), many)),
        ], 3 * seconds_max)
    print(f"\n400 coasts of 5,000 corners: {1000 * alone:.1f} ms from one thread, {1000 * together:.1f} ms from {threads}, {alone / together:.1f} times as fast")


if __name__ == "__main__":
    main()
