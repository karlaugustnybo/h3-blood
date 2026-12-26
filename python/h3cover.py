"""The H3 cells that a polygon touches, from the Blood library in bin/.

    import h3cover
    cells = h3cover.cover(shapely_polygon, 7)

Longitude comes first everywhere. Calls release Python's global lock, so threads can cover shapes side by side.
"""

from __future__ import annotations

import ctypes
import os
import platform
import sys
import threading
from pathlib import Path

import numpy as np
import shapely

PROBLEMS = (
    "ok", "bad cell", "bad point", "bad resolution", "bad radius", "bad layout", "empty", "too large",
    "bad coordinate", "open ring", "too few points", "invalid", "bad unwrap", "too complex",
    "damaged bytes", "not a polygon",
)
SUPPORTED = {("darwin", "arm64"): "libh3cover.dylib", ("linux", "x86_64"): "libh3cover.so", ("linux", "aarch64"): "libh3cover.so"}
# Room for the cells of nearly every shape. The system gives an array memory only where it is written to.
ROOM_CELLS_MAX = 1 << 24
# Up to this many cells are copied out of the room. More than that, and the room itself becomes the answer.
COPIED_CELLS_MAX = 1 << 16
# Below this many corners Shapely is faster at writing one string of bytes than three arrays.
WKB_CORNERS_MAX = 2000


class Refused(ValueError):
    """The input was refused. The message is one of PROBLEMS."""


def load_library() -> ctypes.CDLL:
    """The library for this platform, or the one that H3COVER_LIBRARY names."""
    path = os.environ.get("H3COVER_LIBRARY")
    if path is None:
        name = SUPPORTED.get((sys.platform, platform.machine()))
        if name is None:
            raise ImportError(f"h3cover does not support {sys.platform} on {platform.machine()}")
        path = str(Path(__file__).resolve().parents[1] / "bin" / name)
    library = ctypes.CDLL(path)
    data, size, number = ctypes.c_void_p, ctypes.c_size_t, ctypes.c_uint64
    for name, arguments in {
        "h3cover_cells": (data, size, number, data, size),
        "h3cover_centres": (data, size, data, size),
        "h3cover_boundaries": (data, size, data, size, data, size),
        "h3cover_parents": (data, size, number, data, size),
        "h3cover_disks": (data, size, number, data, size, data, size),
        "h3cover_cover": (data, size, data, size, data, size, number, data, size, data, size),
        "h3cover_cover_wkb": (ctypes.c_char_p, size, number, data, size, data, size),
    }.items():
        function = getattr(library, name)
        function.argtypes, function.restype = arguments, ctypes.c_uint32
    library.blood_last_trap_code.argtypes, library.blood_last_trap_code.restype = (), ctypes.c_int32
    library.blood_last_trap_msg.argtypes, library.blood_last_trap_msg.restype = (), ctypes.c_char_p
    return library


library = load_library()


class Room(threading.local):
    """Each thread's array for the cells of the next shape, with its address, which is slow to ask for."""

    def __init__(self) -> None:
        self.count = np.zeros(1, np.uint64)
        self.count_address = self.count.ctypes.data
        self.renew(0)

    def renew(self, size: int) -> None:
        self.cells = np.empty(size, np.uint64)
        self.address = self.cells.ctypes.data


room = Room()


def check(problem: int) -> None:
    # A call that Blood stopped for a broken rule also answers 0.
    if code := library.blood_last_trap_code():
        raise RuntimeError(f"h3cover trapped ({code}): {library.blood_last_trap_msg().decode()}")
    if problem:
        raise Refused(PROBLEMS[problem])


def cover(shape: shapely.Geometry | bytes, resolution: int) -> np.ndarray:
    """The cells of a resolution that share at least a point with a polygon or multipolygon, ascending.

    The shape is Shapely's, or well-known binary."""
    if not 0 <= resolution <= 15:
        raise Refused("bad resolution")
    if isinstance(shape, bytes):
        function, arguments = library.h3cover_cover_wkb, (shape, len(shape))
    elif shapely.get_num_coordinates(shape) <= WKB_CORNERS_MAX:
        data = shapely.to_wkb(shape)
        function, arguments = library.h3cover_cover_wkb, (data, len(data))
    else:
        if shape.geom_type not in ("Polygon", "MultiPolygon"):
            raise Refused("not a polygon")
        _, points, (rings, components) = shapely.to_ragged_array(shapely.get_parts(shape), include_z=False)
        arrays = (np.ascontiguousarray(points), rings.astype(np.uint64), components.astype(np.uint64))
        function, arguments = library.h3cover_cover, tuple(part for array in arrays for part in (array.ctypes.data, array.size))
    return cover_with(function, arguments, resolution)


def cover_with(function, arguments: tuple, resolution: int) -> np.ndarray:
    size_needed = min(2 + 120 * 7**resolution, ROOM_CELLS_MAX)
    if room.cells.size < size_needed:
        room.renew(size_needed)
    check(function(*arguments, resolution, room.address, room.cells.size, room.count_address, 1))
    count = int(room.count[0])
    if count > room.cells.size:
        # Now the number is known, and the second search fills all of it.
        room.renew(count)
        check(function(*arguments, resolution, room.address, count, room.count_address, 1))
    cells = room.cells[:count]
    if count <= COPIED_CELLS_MAX:
        return cells.copy()
    room.renew(0)
    return cells


def cells_at(points: np.ndarray, resolution: int) -> np.ndarray:
    """The cell that holds each point."""
    points = np.ascontiguousarray(points, np.float64).reshape(-1, 2)
    cells = np.empty(len(points), np.uint64)
    check(library.h3cover_cells(points.ctypes.data, points.size, resolution, cells.ctypes.data, cells.size))
    return cells


def centres(cells: np.ndarray) -> np.ndarray:
    cells = np.ascontiguousarray(cells, np.uint64)
    points = np.empty((len(cells), 2))
    check(library.h3cover_centres(cells.ctypes.data, cells.size, points.ctypes.data, points.size))
    return points


def boundaries(cells: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Room for ten corners per cell, and how many of them each cell has."""
    cells = np.ascontiguousarray(cells, np.uint64)
    points, counts = np.zeros((len(cells), 10, 2)), np.empty(len(cells), np.uint64)
    check(library.h3cover_boundaries(cells.ctypes.data, cells.size, points.ctypes.data, points.size, counts.ctypes.data, counts.size))
    return points, counts.astype(np.int64)


def parents(cells: np.ndarray, resolution: int) -> np.ndarray:
    cells = np.ascontiguousarray(cells, np.uint64)
    above = np.empty_like(cells)
    check(library.h3cover_parents(cells.ctypes.data, cells.size, resolution, above.ctypes.data, above.size))
    return above


def disks(cells: np.ndarray, radius: int) -> list[np.ndarray]:
    """The cells within a number of steps of each cell, ascending."""
    cells = np.ascontiguousarray(cells, np.uint64)
    found = np.empty((len(cells), 3 * radius * (radius + 1) + 1), np.uint64)
    counts = np.empty(len(cells), np.uint64)
    check(library.h3cover_disks(cells.ctypes.data, cells.size, radius, found.ctypes.data, found.size, counts.ctypes.data, counts.size))
    return [row[:count] for row, count in zip(found, counts.astype(np.int64), strict=True)]
