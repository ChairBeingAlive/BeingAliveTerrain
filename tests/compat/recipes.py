"""Recipes for sample files of the install test.

`python3 core/tools/gsp_install_test.py save --recipe NAME --file NAME.gh` runs one recipe
with the installed plugin and writes the document to this folder. A recipe gets a builder.
`builder.source(values)` makes a parameter that keeps its values in the file.
`builder.component(class_name, inputs)` makes a component. An input is None, a value, a list
of values, a source parameter, or `builder.output(component, index)`.
"""

import math

import Rhino
import rhino_harness as gsp

G = Rhino.Geometry


def finish(mesh):
    mesh.Normals.ComputeNormals()
    mesh.Compact()
    return mesh


def terrain_mesh(n=20, size=100.0):
    """A terrain: a triangle mesh of size by size units with hills."""
    step = size / n
    vertices = []
    for j in range(n + 1):
        for i in range(n + 1):
            x, y = i * step, j * step
            vertices.append(
                (x, y, 8.0 * math.sin(x / 15.0) * math.cos(y / 20.0) + 0.05 * x)
            )
    faces = []
    for j in range(n):
        for i in range(n):
            a = j * (n + 1) + i
            b, c, d = a + 1, a + n + 2, a + n + 1
            faces.append((a, b, c))
            faces.append((a, c, d))
    return finish(gsp.make_mesh(vertices, faces))


def wired(b):
    """BeingAliveTerrain: five components on one terrain mesh."""
    mesh = b.source(terrain_mesh())
    b.component("SlopeAnalysis", [mesh, 10.0, G.Interval(0.0, 90.0)])
    b.component("Watershed", [mesh, None, 0.0, 1.5])
    b.component(
        "RainSim", [mesh, [G.Point3d(20, 20, 50), G.Point3d(70, 60, 50)], 100, 1.0]
    )
    b.component("PointEdit", [mesh, [G.Point3d(50, 50, 0)], 20.0, 10.0])
    line = G.LineCurve(G.Point3d(10, 50, 0), G.Point3d(90, 50, 0))
    b.component("CrossSection", [mesh, line, 5, 10.0])
