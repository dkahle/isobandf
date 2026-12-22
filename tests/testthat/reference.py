"""Contour random surfaces with contourpy and matplotlib.

python_edges() in helper-reference.R runs this with an input and an output
file. Each input line has the dimensions of z, two levels and z itself. Each
surface gives four output lines: the edges x1 y1 x2 y2 of the lower level and
of the region between the levels, on squares and then on triangles.
"""

import sys

import contourpy
import numpy as np
from matplotlib import _tri
from matplotlib.tri import Triangulation


def edges(paths):
    """Flatten pairs of points and matplotlib path codes into edges."""
    out = []
    for points, codes in paths:
        for point, code in zip(points.tolist(), codes):
            if code == 1:  # start a path
                start = point
            else:
                if code == 79:  # return to its start
                    point = start
                out += last + point
            last = point
    return out


def triangulation(z):
    """Split complete cells along the alternating diagonals of isobandf."""
    ny, nx = z.shape
    triangles = []
    for j in range(ny - 1):
        for i in range(nx - 1):
            a = j * nx + i
            b, c, d = a + 1, a + nx + 1, a + nx
            if np.isfinite(z[j : j + 2, i : i + 2]).all():
                even = (i + j) % 2 == 0
                triangles += [(a, b, c), (c, d, a)] if even else [(b, c, d), (d, a, b)]
    y, x = np.indices(z.shape)
    return Triangulation(x.ravel(), y.ravel(), triangles) if triangles else None


with open(sys.argv[1]) as surfaces, open(sys.argv[2], "w") as output:
    for line in surfaces:
        nx, ny, low, high, *z = map(float, line.split())
        z = np.reshape(z, (int(ny), int(nx)))

        # isobandf counts a height equal to the level as high and contourpy as
        # low, so turn the surface upside down.
        squares = contourpy.contour_generator(
            z=-np.ma.masked_invalid(z),
            corner_mask=False,
            line_type="SeparateCode",
            fill_type="OuterCode",
        )
        results = [squares.lines(-low), squares.filled(-high, -low)]

        # Use the code behind tricontour() directly because tricontour() does
        # not draw a level equal to the highest value.
        mesh = triangulation(z)
        if mesh is None:
            results += [([], []), ([], [])]
        else:
            triangles = _tri.TriContourGenerator(mesh.get_cpp_triangulation(), z.ravel())
            results += [
                triangles.create_contour(low),
                triangles.create_filled_contour(low, high),
            ]
        for points, codes in results:
            print(*edges(zip(points, codes)), file=output)
