"""!
@file test_immersed_bodies.py
@brief Tests of `immersed_bodies` in case.yml: reading STL surfaces, joining, closing and placing
       them, staging PICSURF files, and what is refused.
"""

import copy
import importlib.machinery
import importlib.util
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
CORNERS = np.array([[i & 1, (i >> 1) & 1, (i >> 2) & 1] for i in range(8)], dtype=float)
#: The unit cube's faces, normals outward.
FACES = [(0, 2, 1), (1, 2, 3), (4, 5, 6), (5, 7, 6), (0, 1, 4), (1, 5, 4),
         (2, 6, 3), (3, 6, 7), (0, 4, 2), (2, 4, 6), (1, 3, 5), (3, 7, 5)]


def load_core():
    """!
    @brief Load the conductor core as a module.
    @return Loaded module.
    """
    loader = importlib.machinery.SourceFileLoader("picurv_core_immersed_tests", str(ROOT / "picurv_cli" / "core.py"))
    module = importlib.util.module_from_spec(importlib.util.spec_from_loader(loader.name, loader))
    loader.exec_module(module)
    return module


CORE = load_core()


def write_ascii(path, triangles):
    """!
    @brief Write triangles as ASCII STL.
    @param[in] path Destination.
    @param[in] triangles Corner coordinates, (n, 3, 3).
    @return The path.
    """
    lines = ["solid test"]
    for triangle in triangles:
        lines += ["facet normal 0 0 0", " outer loop"]
        lines += ["  vertex " + " ".join(repr(float(v)) for v in corner) for corner in triangle]
        lines += [" endloop", "endfacet"]
    path.write_text("\n".join(lines + ["endsolid test"]) + "\n", encoding="utf-8")
    return path


def cube(scale=1.0, faces=FACES):
    """!
    @brief Triangles of a cube with one corner at the origin.
    @param[in] scale Edge length.
    @param[in] faces Faces to include.
    @return Corner coordinates, (n, 3, 3).
    """
    return scale * CORNERS[np.array(faces)]


def make_case(path, **body):
    """!
    @brief A case on a grid spanning 0 to 4 m with one body.
    @param[in] path Surface path or list of paths.
    @param[in] body Extra body keys; `scale` goes to the surface.
    @return Case mapping.
    """
    surface = {"type": "file", "path": path}
    if "scale" in body:
        surface["scale"] = body.pop("scale")
    return {
        "properties": {"scaling": {"length_ref": 2.0, "velocity_ref": 1.0}, "fluid": {"density": 1.0, "viscosity": 1.0}},
        "grid": {"mode": "programmatic_c", "programmatic_settings": {
            "xMins": 0.0, "xMaxs": 4.0, "yMins": 0.0, "yMaxs": 4.0, "zMins": 0.0, "zMaxs": 4.0}},
        "boundary_conditions": [{"face": "-Xi", "type": "WALL", "handler": "noslip"}],
        "immersed_bodies": [{"name": "cube", "surface": surface, **body}],
    }


def build(tmp_path, case):
    """!
    @brief Build the first body's surface.
    @param[in] tmp_path Directory of the case.
    @param[in] case Case mapping.
    @return Vertices and faces.
    """
    return CORE.build_immersed_surface(CORE.normalize_immersed_bodies(case)[0], str(tmp_path / "case.yml"), "immersed_bodies[0]")


def volume(points, faces):
    """!
    @brief Volume a closed surface encloses, positive when its normals point out.
    @param[in] points Vertices.
    @param[in] faces Vertex numbers.
    @return Signed volume.
    """
    a, b, c = (points[faces[:, n]] for n in range(3))
    return float(np.einsum("ij,ij->", a, np.cross(b, c)) / 6.0)


@pytest.mark.parametrize("binary", [False, True])
def test_stl_is_read_whatever_its_header_says(tmp_path, binary):
    """!
    @brief ASCII and binary STL give the same surface, though the binary header also starts with `solid`.
    @param[in] tmp_path Pytest temporary directory.
    @param[in] binary Whether to write binary STL.
    """
    path = write_ascii(tmp_path / "cube.stl", cube())
    if binary:
        records = np.zeros(12, dtype=[("n", "<f4", 3), ("c", "<f4", (3, 3)), ("a", "<u2")])
        records["c"] = cube()
        path.write_bytes(b"solid but binary".ljust(80) + (12).to_bytes(4, "little") + records.tobytes())
    np.testing.assert_array_equal(CORE.read_stl_triangles(str(path)), cube())


def test_text_that_is_not_stl_is_refused(tmp_path):
    """!
    @brief A file without triangles is named in the refusal.
    @param[in] tmp_path Pytest temporary directory.
    """
    path = tmp_path / "notes.stl"
    path.write_text("not a surface\n", encoding="utf-8")
    with pytest.raises(ValueError, match="notes.stl holds no STL triangles"):
        CORE.read_stl_triangles(str(path))


def test_split_files_join_although_their_shared_corners_differ_in_the_last_digits(tmp_path):
    """!
    @brief Two halves of a cube exported apart close into 8 vertices and 12 triangles.
    @param[in] tmp_path Pytest temporary directory.
    """
    half = cube(1000.0, FACES[6:])
    half = half * (1.0 + 2.0e-7 * np.sin(np.arange(half.size)).reshape(half.shape))
    write_ascii(tmp_path / "a.stl", cube(1000.0, FACES[:6]))
    write_ascii(tmp_path / "b.stl", half)
    points, faces = build(tmp_path, make_case(["a.stl", "b.stl"], scale=0.001))
    assert (len(points), len(faces)) == (8, 12)
    assert volume(points, faces) == pytest.approx(1.0, rel=1e-5)


def test_transforms_place_the_body_in_the_order_given(tmp_path):
    """!
    @brief A turn then a shift is not a shift then a turn, and both are in metres after `scale`.
    @param[in] tmp_path Pytest temporary directory.
    """
    write_ascii(tmp_path / "cube.stl", cube(1000.0))
    turn, shift = "rotate:axis=z,deg=90,about=origin", "translate:dx=2"
    first, _ = build(tmp_path, make_case("cube.stl", scale=0.001, transforms=[turn, shift]))
    second, _ = build(tmp_path, make_case("cube.stl", scale=0.001, transforms=[shift, turn]))
    np.testing.assert_allclose([first.min(axis=0), first.max(axis=0)], [[1, 0, 0], [2, 1, 1]], atol=1e-12)
    np.testing.assert_allclose([second.min(axis=0), second.max(axis=0)], [[-1, 2, 0], [0, 3, 1]], atol=1e-12)


@pytest.mark.parametrize("transforms, faces", [
    ([], FACES),
    (["mirror:plane=xy"], FACES),
    ([], [face[::-1] for face in FACES]),
])
def test_surface_is_always_wound_outward(tmp_path, transforms, faces):
    """!
    @brief A mirror, or a file with inward normals, does not turn the body inside out.
    @param[in] tmp_path Pytest temporary directory.
    @param[in] transforms Transform tokens.
    @param[in] faces Winding of the file's triangles.
    """
    write_ascii(tmp_path / "cube.stl", cube(1.0, faces))
    assert volume(*build(tmp_path, make_case("cube.stl", transforms=transforms))) == pytest.approx(1.0)


@pytest.mark.parametrize("faces, message", [
    (FACES[1:], r"not closed: 3 edge\(s\)"),
    ([FACES[0][::-1]] + FACES[1:], "wound opposite ways"),
    (FACES + [(0, 1, 7), (0, 7, 1)], "more than two triangles"),
])
def test_surface_without_a_clear_inside_is_refused(tmp_path, faces, message):
    """!
    @brief Open, inconsistently wound and branching surfaces are refused, with a place in metres.
    @param[in] tmp_path Pytest temporary directory.
    @param[in] faces Triangles of the file.
    @param[in] message Expected text.
    """
    write_ascii(tmp_path / "cube.stl", cube(1.0, faces))
    with pytest.raises(ValueError, match=message + r".*\) m"):
        build(tmp_path, make_case("cube.stl"))


def test_staged_surface_is_in_solver_units_and_kept_on_a_second_staging(tmp_path):
    """!
    @brief The PICSURF is divided by length_ref, the preview is in metres, and a staged file is reused.
    @param[in] tmp_path Pytest temporary directory.
    """
    source = write_ascii(tmp_path / "cube.stl", cube(1000.0))
    case, run = make_case("cube.stl", scale=0.001, transforms=["translate:dz=1"], fluid_side="inside"), tmp_path / "run"
    lines = CORE.immersed_body_control_lines(str(run), case, str(tmp_path / "case.yml"))
    staged = run / "inputs" / "surfaces" / "cube.picsurf"
    assert lines == ["-immersed_body_count 1", "-immersed_body_0_name cube",
                     f"-immersed_body_0_surface_file {staged}", "-immersed_body_0_fluid_side inside"]
    content = staged.read_text(encoding="utf-8").splitlines()
    assert content[:2] == ["PICSURF", "8 12"] and len(content) == 2 + 8 + 12
    vertices = np.array([line.split() for line in content[2:10]], dtype=float)
    np.testing.assert_allclose([vertices.min(axis=0), vertices.max(axis=0)], [[0, 0, 0.5], [0.5, 0.5, 1.0]], atol=1e-12)
    preview = CORE.read_stl_triangles(str(run / "inputs" / "surfaces" / "cube.stl"))
    np.testing.assert_allclose([preview.min(axis=(0, 1)), preview.max(axis=(0, 1))], [[0, 0, 1], [1, 1, 2]], atol=1e-6)
    source.unlink()
    assert CORE.immersed_body_control_lines(str(run), case, str(tmp_path / "case.yml")) == lines


@pytest.mark.parametrize("change, message", [
    ({"name": "a/b"}, "name must use letters"),
    ({"fluid_side": "left"}, "fluid_side must be one of"),
    ({"side": "inside"}, "unknown keys"),
    ({"surface": {"type": "sphere"}}, r"surface.type must be one of \['file'\]"),
    ({"surface": {"type": "file"}}, "path must be an STL file path"),
    ({"surface": {"type": "file", "path": "cube.stl", "scale": 0}}, "scale must be a positive number"),
    ({"surface": {"type": "file", "path": "cube.stl", "units": "mm"}}, "unknown keys"),
    ({"transforms": "translate:dx=1"}, "transforms must be a list"),
    ({"surface_velocity": {"expression": {"u": "eta"}}}, r"cannot use \['eta'\]"),
    ({"surface_velocity": {"components": "curvilinear", "expression": {"u_xi": 1}}}, "takes a cartesian velocity"),
    ({"surface_velocity": {"expression": {"u": 1}, "speed": 2}}, "unknown keys"),
    ({"transforms": ["reverse:axis=i"]}, "unknown transform 'reverse'"),
    ({"transforms": ["rotate:axis=z,angle=3"]}, "does not take 'angle'"),
])
def test_invalid_body_is_refused(change, message):
    """!
    @brief Each malformed entry is refused with the key at fault.
    @param[in] change Keys replaced in a valid body.
    @param[in] message Expected text.
    """
    case = make_case("cube.stl")
    case["immersed_bodies"][0].update(change)
    with pytest.raises(ValueError, match=message):
        CORE.normalize_immersed_bodies(case)


def test_surface_velocity_reaches_the_solver(tmp_path):
    """!
    @brief The expressions, with their constants, become the body's source options; a body at rest has none.
    @param[in] tmp_path Pytest temporary directory.
    """
    write_ascii(tmp_path / "cube.stl", cube())
    turning = {"constants": {"rate": 2.0}, "expression": {"u": "-rate*(y-0.5)", "v": "rate*(x-0.5)"}}
    lines = CORE.immersed_body_control_lines(str(tmp_path / "run"), make_case("cube.stl", surface_velocity=turning), str(tmp_path / "case.yml"))
    options = dict(line.split(" ", 1) for line in lines)
    assert options["-immersed_body_0_surface_velocity_frame"] == "cartesian"
    assert "2.0" in options["-immersed_body_0_surface_velocity_expr_0"] and "y" in options["-immersed_body_0_surface_velocity_expr_0"]
    assert float(options["-immersed_body_0_surface_velocity_expr_2"].strip('"()')) == 0.0
    lines = CORE.immersed_body_control_lines(str(tmp_path / "still"), make_case("cube.stl"), str(tmp_path / "case.yml"))
    assert not any(line.startswith("-immersed_body_0_surface_velocity") for line in lines)


def test_two_bodies_need_two_names():
    """!
    @brief Names label files and options, so they must differ.
    """
    case = make_case("cube.stl")
    case["immersed_bodies"].append(copy.deepcopy(case["immersed_bodies"][0]))
    with pytest.raises(ValueError, match="already used"):
        CORE.normalize_immersed_bodies(case)


def test_body_outside_the_grid_and_particles_are_reported(tmp_path):
    """!
    @brief A body that misses the grid is a problem, one that reaches past it is not, and particles
           cannot be combined with a body.
    @param[in] tmp_path Pytest temporary directory.
    """
    write_ascii(tmp_path / "cube.stl", cube())
    case_path = str(tmp_path / "case.yml")
    assert CORE.immersed_body_problems(make_case("cube.stl", transforms=["translate:dx=-0.5"]), case_path) == []
    far = CORE.immersed_body_problems(make_case("cube.stl", transforms=["translate:dx=9"]), case_path)
    assert len(far) == 1 and "entirely outside the grid" in far[0]
    case = make_case("cube.stl")
    case["models"] = {"physics": {"particles": {"particles_per_cell": 4}}}
    assert any("cannot be combined with particles" in problem for problem in CORE.immersed_body_problems(case, case_path))


def surface_identity(tmp_path, case):
    """!
    @brief Identity of a case's precomputed surfaces.
    @param[in] tmp_path Directory of the case.
    @param[in] case Case mapping.
    @return Its hash.
    """
    graph = CORE.build_case_asset_graph(case, str(tmp_path / "case.yml"))
    return next(item["spec_sha256"] for item in graph["providers"] if item["kind"] == "immersed-surfaces")


def test_every_surface_type_has_a_provider():
    """!
    @brief The documented types and the table that makes their triangles name the same set.
    """
    assert set(CORE.IMMERSED_SURFACE_TYPES) == set(CORE.IMMERSED_SURFACE_PROVIDERS)


def test_asset_identity_follows_the_surface_file_and_its_placement(tmp_path):
    """!
    @brief The precomputed surface is rebuilt when a file in a list, a transform or length_ref changes.
    @param[in] tmp_path Pytest temporary directory.
    """
    write_ascii(tmp_path / "a.stl", cube(1.0, FACES[:6]))
    other = write_ascii(tmp_path / "b.stl", cube(1.0, FACES[6:]))

    case = make_case(["a.stl", "b.stl"])
    base = surface_identity(tmp_path, case)
    assert surface_identity(tmp_path, copy.deepcopy(case)) == base
    assert surface_identity(tmp_path, make_case(["a.stl", "b.stl"], transforms=["translate:dx=1"])) != base
    rescaled = copy.deepcopy(case)
    rescaled["properties"]["scaling"]["length_ref"] = 3.0
    assert surface_identity(tmp_path, rescaled) != base
    write_ascii(other, cube(1.5, FACES[6:]))
    assert surface_identity(tmp_path, case) != base
