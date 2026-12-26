"""Compute the constants of maths.blood and the face frames of tables.blood, and compare them with those there.

FACES is taken from H3 4.5.0 and falls under its licence, see NOTICE. The rest is this project's own.
"""

import re
from pathlib import Path

from mpmath import atan, cos, lu_solve, matrix, mp, mpf, pi, sin, sqrt, tan

mp.dps = 50
SOURCES = Path(__file__).resolve().parents[1] / "h3cover"
RADIAN = 180 / pi
DEGREE = pi / 180
# For each face of the icosahedron: the latitude and longitude of its centre, and the azimuth there of the
# i axis, in radians.
FACES = (
    (0.80358264971899, 1.2483974196173961, 5.6199582685239395),
    (1.3077478834556382, 2.5369450098779214, 5.7603390817141875),
    (1.054751253523952, -1.3475173589003966, 0.78021365439343),
    (0.6001915955381868, -0.45060390946975576, 0.4304693639799999),
    (0.49171542819877384, 0.40198820291130694, 6.130269123335111),
    (0.1727453274156187, 1.6781468852804338, 2.692877706530643),
    (0.6059293215713507, 2.9539233298124117, 2.982963003477244),
    (0.42737051832897965, -1.8888762003362853, 3.532912002790141),
    (-0.07906611854921283, -0.7334295133808677, 3.494305004259568),
    (-0.23096164445538364, 0.506495587332349, 3.0032141694995382),
    (0.07906611854921283, 2.4081631402089254, 5.930472956509812),
    (0.23096164445538364, -2.635097066257444, 0.13837848409025486),
    (-0.1727453274156187, -1.4634457683093596, 0.4487149470591504),
    (-0.6059293215713507, -0.18766932377738163, 0.15862965011254937),
    (-0.42737051832897965, 1.2527164532535078, 5.891865957979238),
    (-0.6001915955381868, 2.6909887441200375, 2.711123289609793),
    (-0.49171542819877384, -2.7396044506784865, 3.294508837434268),
    (-0.80358264971899, -1.8931952339723972, 3.80481969224544),
    (-1.3077478834556382, -0.6046476437118721, 3.6644388790551923),
    (-1.054751253523952, 1.7940752946893965, 2.361378999196363),
)


def main() -> None:
    # Each function is f(x) = x * (a + x^2 * p(x^2)), or 1 + x^2 * p(x^2) for the cosine, with p fitted.
    # The ranges are a little wider than those in use: up to 22.5 degrees for the arctangent, whose
    # argument is a ratio, and 45 for the others.
    high = tan(pi / 8) ** 2 * mpf("1.0001")
    fit("ARCTANGENT", lambda z: (atan(sqrt(z)) / sqrt(z) - 1) / z * RADIAN, RADIAN, high, 11)
    high = mpf("45.001") ** 2
    fit("SINE", lambda z: (sin(sqrt(z) * DEGREE) / sqrt(z) - DEGREE) / z, DEGREE, high, 7)
    fit("COSINE", lambda z: (cos(sqrt(z) * DEGREE) - 1) / z, mpf(1), high, 8)
    compare("tables.blood", "FACE_FRAMES", [value for face in FACES for value in frame(*map(mpf, map(repr, face)))])


def fit(name: str, function, first, high, terms: int) -> None:
    """The polynomial through the values at Chebyshev's points, which keeps the largest error near the least."""
    nodes = [high * (1 + cos(pi * (2 * at + 1) / (2 * terms))) / 2 for at in range(terms)]
    powers = matrix(terms, terms)
    for row, node in enumerate(nodes):
        for power in range(terms):
            powers[row, power] = node**power
    found = [float(value) for value in lu_solve(powers, matrix([function(node) for node in nodes]))]
    error = 0
    for step in range(1, 1001):
        square = high * step / 1000
        exact = first + square * function(square)
        error = max(error, abs((first + square * sum(mpf(value) * square**power for power, value in enumerate(found))) / exact - 1))
    # Half a unit in the last place is 1.1e-16.
    assert error < 5e-17
    print(f"{name}: relative error at most {float(error):.1e} before rounding")
    compare("maths.blood", name, found)


def frame(latitude, longitude, azimuth) -> list[float]:
    """The unit vectors to a face's centre, along its i axis, and a quarter turn counterclockwise from that."""
    centre = (cos(latitude) * cos(longitude), cos(latitude) * sin(longitude), sin(latitude))
    north = (-sin(latitude) * cos(longitude), -sin(latitude) * sin(longitude), cos(latitude))
    east = (-sin(longitude), cos(longitude), mpf(0))
    along = [n * cos(azimuth) + e * sin(azimuth) for n, e in zip(north, east)]
    across = [n * sin(azimuth) - e * cos(azimuth) for n, e in zip(north, east)]
    return [float(value) for value in (*centre, *along, *across)]


def compare(file: str, name: str, values: list[float]) -> None:
    text = re.search(name + r": \[f64; \d+\] = \[(.*?)\]", (SOURCES / file).read_text(), re.DOTALL)[1]
    there = [float(value) for value in re.findall(r"-?\d[\d.e-]*", text)]
    assert there == values, f"{name} in {file} should be\n" + ", ".join(map(repr, values))
    print(f"{name}: {len(values)} constants as in {file}")


if __name__ == "__main__":
    main()
