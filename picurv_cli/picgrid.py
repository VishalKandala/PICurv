"""!
@file picgrid.py
@brief The canonical PICGRID text grid format, and the transforms that place coordinates:
       shared by the conductor and the generators.

Not a command. `core.py`, `grid.gen`, `ic.gen`, `profile.gen`, `reduce.gen` and `spectra.gen`
import it from `picurv_cli/`, as they import `petsc_binary.py`. A PICGRID file is the token
`PICGRID`, a block count, one `IM JM KM` node-count row per block, then every block's node
coordinates in block order, one `x y z` row per node with i fastest, then j, then k. Blank lines
and lines beginning with `#` are not part of the content.
"""

import math
import os

#: Coordinate text precision; 17 significant digits round-trip any binary64 value.
PICGRID_FLOAT_FORMAT = ".17e"


def format_picgrid_coordinate(value: float) -> str:
    """!
    @brief Format a coordinate with round-trip-safe binary64 precision.
    @param[in] value Coordinate value.
    @return Formatted coordinate.
    """
    return format(value, PICGRID_FLOAT_FORMAT)


def content_lines(stream):
    """!
    @brief Yield the content lines of a PICurv text payload, skipping blank and `#` lines.
    @param[in] stream Open text stream.
    @return Generator of `(line_number, stripped_line)` pairs, numbered from 1.
    """
    for lineno, raw in enumerate(stream, start=1):
        line = raw.strip()
        if line and not line.startswith("#"):
            yield lineno, line


def read_picgrid_header(lines, path: str, expected_nblk: int = None) -> list:
    """!
    @brief Consume a PICGRID header from a content-line iterator.
    @details Leaves the iterator at the first coordinate row.
    @param[in] lines Iterator from content_lines().
    @param[in] path File path, for errors.
    @param[in] expected_nblk Optional block count the caller requires.
    @return List of `(IM, JM, KM)` node-count tuples, one per block.
    @throws ValueError on a malformed header.
    """
    try:
        _, first_token = next(lines)
    except StopIteration:
        raise ValueError(f"Grid file '{path}' is empty.")
    if first_token != "PICGRID":
        raise ValueError(f"Grid file '{path}' must begin with the canonical PICGRID header token.")

    try:
        _, nblk_line = next(lines)
        nblk = int(nblk_line)
    except StopIteration:
        raise ValueError(f"Grid file '{path}' missing block count after PICGRID header.")
    except ValueError:
        raise ValueError(f"Invalid block count '{nblk_line}' in grid file '{path}'.")
    if nblk <= 0:
        raise ValueError(f"Grid file '{path}' has non-positive block count: {nblk}.")
    if expected_nblk is not None and nblk != expected_nblk:
        raise ValueError(f"Grid file block count mismatch: case expects {expected_nblk}, grid contains {nblk}.")

    dims = []
    for bi in range(nblk):
        try:
            lineno, dim_line = next(lines)
        except StopIteration:
            raise ValueError(f"Grid file '{path}' missing dimensions for block {bi}.")
        parts = dim_line.split()
        if len(parts) != 3:
            raise ValueError(f"Invalid dimensions line at {path}:{lineno}. Expected 3 integers, got: '{dim_line}'.")
        try:
            im, jm, km = (int(parts[0]), int(parts[1]), int(parts[2]))
        except ValueError:
            raise ValueError(f"Invalid dimensions line at {path}:{lineno}. Non-integer values: '{dim_line}'.")
        if im <= 0 or jm <= 0 or km <= 0:
            raise ValueError(f"Invalid block dimensions at {path}:{lineno}: ({im}, {jm}, {km}). Must be > 0.")
        dims.append((im, jm, km))
    return dims


def read_picgrid_dimensions(path: str, expected_nblk: int = None) -> list:
    """!
    @brief Read only the header of a PICGRID file.
    @param[in] path PICGRID path.
    @param[in] expected_nblk Optional block count the caller requires.
    @return List of `(IM, JM, KM)` node-count tuples, one per block.
    @throws ValueError on a missing file or malformed header.
    """
    if not os.path.isfile(path):
        raise ValueError(f"Grid file not found: {path}")
    with open(path, "r", encoding="utf-8") as stream:
        return read_picgrid_header(content_lines(stream), path, expected_nblk)


def parse_coordinate_row(lineno: int, line: str, path: str) -> tuple:
    """!
    @brief Parse one coordinate row into three finite floats.
    @param[in] lineno Line number, for errors.
    @param[in] line Stripped content line.
    @param[in] path File path, for errors.
    @return `(x, y, z)`.
    @throws ValueError when the row is not three finite numbers.
    """
    parts = line.split()
    if len(parts) != 3:
        raise ValueError(f"Invalid coordinate row at {path}:{lineno}. Expected 3 floats, got: '{line}'.")
    try:
        point = (float(parts[0]), float(parts[1]), float(parts[2]))
    except ValueError:
        raise ValueError(f"Invalid coordinate row at {path}:{lineno}. Non-numeric values: '{line}'.")
    if not all(math.isfinite(value) for value in point):
        raise ValueError(f"Invalid coordinate row at {path}:{lineno}. Coordinates must be finite: '{line}'.")
    return point


def read_picgrid_blocks(path: str, expected_nblk: int = None) -> list:
    """!
    @brief Read every block of a PICGRID file as node-coordinate arrays.
    @details For consumers that build cell geometry, so each axis needs at least two nodes.
    @param[in] path PICGRID path.
    @param[in] expected_nblk Optional block count the caller requires.
    @return List of `{"dims": (IM, JM, KM), "coords": array shaped (KM, JM, IM, 3)}`.
    @throws ValueError on a missing or malformed file.
    """
    from periodic_spectral import require_numpy

    numpy = require_numpy()
    if not os.path.isfile(path):
        raise ValueError(f"Grid file not found: {path}")
    with open(path, "r", encoding="utf-8") as stream:
        lines = content_lines(stream)
        dims = read_picgrid_header(lines, path, expected_nblk)
        blocks = []
        for block_idx, (im, jm, km) in enumerate(dims):
            if min(im, jm, km) < 2:
                raise ValueError(f"PICGRID block {block_idx} dimensions {(im, jm, km)} are too small.")
            coords = []
            for lineno, line in lines:
                coords.append(parse_coordinate_row(lineno, line, path))
                if len(coords) == im * jm * km:
                    break
            if len(coords) != im * jm * km:
                raise ValueError(f"Grid file '{path}' missing coordinates for block {block_idx}.")
            blocks.append({"dims": (im, jm, km),
                           "coords": numpy.asarray(coords, dtype=float).reshape((km, jm, im, 3))})
        if next(lines, None) is not None:
            raise ValueError(f"Grid file '{path}' has trailing coordinate rows.")
    return blocks


def _reference_point(X, Y, Z, mode: str):
    """!
    @brief Resolve the point a placement or similarity transform is measured from.
    @param[in] X Nodal x coordinates.
    @param[in] Y Nodal y coordinates.
    @param[in] Z Nodal z coordinates.
    @param[in] mode One of `bbox_min`, `bbox_max`, `bbox_center`, `centroid`, `origin`.
    @return The reference point as a length-3 array.
    @throws ValueError when the mode is not a known reference.
    """
    from periodic_spectral import require_numpy

    np = require_numpy()
    if mode == 'origin':
        return np.zeros(3)
    if mode == 'bbox_min':
        return np.array([np.min(X), np.min(Y), np.min(Z)])
    if mode == 'bbox_max':
        return np.array([np.max(X), np.max(Y), np.max(Z)])
    if mode == 'bbox_center':
        return 0.5 * np.array([np.min(X) + np.max(X), np.min(Y) + np.max(Y),
                               np.min(Z) + np.max(Z)])
    if mode == 'centroid':
        return np.array([np.mean(X), np.mean(Y), np.mean(Z)])
    raise ValueError(
        f"unknown reference point '{mode}'; expected one of "
        "bbox_min, bbox_max, bbox_center, centroid, origin"
    )


#: Placement and similarity operations available to every geometry, in the order a
#: transform list may name them. Mirroring and an odd axis permutation invert handedness,
#: which `analyze_grid_quality` reports as `right_handed` -- `jacobian_consistent` cannot,
#: because a uniformly inverted grid is self-consistent.
GRID_TRANSFORM_KINDS = ("anchor", "translate", "scale", "rotate", "mirror", "permute", "reverse")

#: Physical-axis orders `permute` accepts. Each names where x, y and z end up.
_PERMUTE_ORDERS = ("xyz", "xzy", "yxz", "yzx", "zxy", "zyx")

#: Planes `mirror` reflects across, and the coordinate each one negates.
_MIRROR_PLANES = {"yz": 0, "zx": 1, "xy": 2}


#: Parameters each specification kind reads. A key outside its kind's set is refused: the
#: parser used to accept any key and the consumer read only the ones it knew, so a typo
#: such as `mirror:axis=y` or `scale:s=2` silently produced the default geometry.
_SPEC_KEYS: dict = {
    "transform": {
        "anchor": ("mode", "x", "y", "z"),
        "translate": ("dx", "dy", "dz"),
        "scale": ("sx", "sy", "sz", "about"),
        "rotate": ("axis", "deg", "about"),
        "mirror": ("plane", "about"),
        "permute": ("order",),
        "reverse": ("axis",),
    },
    "wall segment": {
        "flat": ("len", "y"),
        "step": ("len", "dy", "shape", "y"),
        "ramp": ("len", "dy", "y"),
        "arc": ("len", "dy", "shape", "y"),
        "sine": ("len", "amp", "cycles", "y"),
        "gaussian": ("len", "amp", "width", "center", "y"),
        "hill": ("len", "height", "y"),
    },
    "path segment": {
        "straight": ("len",),
        "arc": ("radius", "deg", "axis"),
    },
}


def parse_spec_token(token: str, allowed: tuple, what: str) -> tuple:
    """!
    @brief Parse one `kind:key=value,key=value` specification token.
    @details One grammar serves every ordered list the generator accepts -- transforms,
             wall segments, path segments -- on the command line and in the config file
             alike, so none of them needs a parser of its own.
    @param[in] token Single whitespace-delimited token.
    @param[in] allowed Kinds this list accepts.
    @param[in] what Noun used in diagnostics, e.g. "transform" or "wall segment".
    @return The kind and its raw string parameters.
    @throws ValueError when the kind is unknown or a parameter is malformed.
    """
    kind, _, raw = token.partition(":")
    kind = kind.strip()
    if kind not in allowed:
        raise ValueError(
            f"unknown {what} '{kind}' in '{token}'; expected one of {', '.join(allowed)}"
        )
    params: dict = {}
    for field in (f for f in raw.split(",") if f.strip()):
        key, sep, value = field.partition("=")
        if not sep:
            raise ValueError(
                f"{what} '{kind}' parameter '{field}' is not 'key=value' in '{token}'"
            )
        params[key.strip()] = value.strip()
    known = _SPEC_KEYS.get(what, {}).get(kind)
    if known is not None:
        unknown = sorted(set(params) - set(known))
        if unknown:
            raise ValueError(
                f"{what} '{kind}' does not take {', '.join(repr(k) for k in unknown)} in "
                f"'{token}'; its parameters are {', '.join(known)}"
            )
    return kind, params


def parse_transform_token(token: str) -> tuple:
    """!
    @brief Parse one transform token.
    @param[in] token Single whitespace-delimited transform token.
    @return The operation name and its raw string parameters.
    @throws ValueError when the kind is unknown or a parameter is malformed.
    """
    return parse_spec_token(token, GRID_TRANSFORM_KINDS, "transform")


def _spec_float(params: dict, key: str, default: float,
                kind: str, what: str) -> float:
    """!
    @brief Read one numeric parameter from a specification token.
    @param[in] params Raw string parameters.
    @param[in] key Parameter name.
    @param[in] default Value when the parameter is absent; None makes it required.
    @param[in] kind Operation name, for diagnostics.
    @param[in] what Noun used in diagnostics.
    @return The parsed value.
    @throws ValueError when a required parameter is missing or is not a number.
    """
    raw = params.get(key)
    if raw is None:
        if default is None:
            raise ValueError(f"{what} '{kind}' requires '{key}'")
        return default
    try:
        return float(raw)
    except ValueError:
        raise ValueError(f"{what} '{kind}' parameter '{key}' must be a number, got '{raw}'")


def _transform_vector(params: dict, keys: tuple,
                      default: float, kind: str):
    """!
    @brief Read a three-component transform parameter.
    @param[in] params Raw string parameters for one transform.
    @param[in] keys Parameter names carrying the x, y and z components.
    @param[in] default Value used for a component the caller omitted.
    @param[in] kind Operation name, for diagnostics.
    @return The three components as an array.
    @throws ValueError when a named component is not a number.
    """
    from periodic_spectral import require_numpy

    np = require_numpy()
    out = []
    for key in keys:
        raw = params.get(key)
        if raw is None:
            out.append(default)
            continue
        try:
            out.append(float(raw))
        except ValueError:
            raise ValueError(f"transform '{kind}' parameter '{key}' must be a number, got '{raw}'")
    return np.array(out)


def apply_transforms(X, Y, Z,
                     transforms: list) -> tuple:
    """!
    @brief Apply an ordered placement and similarity transform list to coordinates.
    @details Transforms act on physical coordinates after the geometry map, so they are
             geometry-independent: the same list places a swept duct and a shaped box.
             Order is significant and is the order given.
    @param[in] X x coordinates, in an array of any shape.
    @param[in] Y y coordinates, shaped like X.
    @param[in] Z z coordinates, shaped like X.
    @param[in] transforms Transform tokens in application order.
    @return The transformed coordinates.
    @throws ValueError on an unknown operation or an invalid parameter.
    """
    from periodic_spectral import require_numpy

    np = require_numpy()
    for token in transforms:
        kind, params = parse_transform_token(token)
        if kind == 'anchor':
            mode = params.get('mode', 'bbox_min')
            target = _transform_vector(params, ('x', 'y', 'z'), 0.0, kind)
            reference = _reference_point(X, Y, Z, mode)
            shift = target - reference
            X, Y, Z = X + shift[0], Y + shift[1], Z + shift[2]
        elif kind == 'translate':
            shift = _transform_vector(params, ('dx', 'dy', 'dz'), 0.0, kind)
            X, Y, Z = X + shift[0], Y + shift[1], Z + shift[2]
        elif kind == 'scale':
            factors = _transform_vector(params, ('sx', 'sy', 'sz'), 1.0, kind)
            if np.any(factors == 0.0):
                raise ValueError("transform 'scale' factors must be non-zero")
            about = _reference_point(X, Y, Z, params.get('about', 'bbox_min'))
            X = about[0] + (X - about[0])*factors[0]
            Y = about[1] + (Y - about[1])*factors[1]
            Z = about[2] + (Z - about[2])*factors[2]
        elif kind == 'rotate':
            axis = params.get('axis', 'z')
            if axis not in ('x', 'y', 'z'):
                raise ValueError(f"transform 'rotate' axis must be x, y or z, got '{axis}'")
            try:
                angle = np.deg2rad(float(params['deg']))
            except KeyError:
                raise ValueError("transform 'rotate' requires 'deg'")
            except ValueError:
                raise ValueError(f"transform 'rotate' deg must be a number, got '{params['deg']}'")
            about = _reference_point(X, Y, Z, params.get('about', 'bbox_center'))
            cos_a, sin_a = np.cos(angle), np.sin(angle)
            dx, dy, dz = X - about[0], Y - about[1], Z - about[2]
            if axis == 'x':
                dy, dz = cos_a*dy - sin_a*dz, sin_a*dy + cos_a*dz
            elif axis == 'y':
                dz, dx = cos_a*dz - sin_a*dx, sin_a*dz + cos_a*dx
            else:
                dx, dy = cos_a*dx - sin_a*dy, sin_a*dx + cos_a*dy
            X, Y, Z = about[0] + dx, about[1] + dy, about[2] + dz
        elif kind == 'mirror':
            plane = params.get('plane', 'xy')
            if plane not in _MIRROR_PLANES:
                raise ValueError(
                    f"transform 'mirror' plane must be one of {', '.join(sorted(_MIRROR_PLANES))}, "
                    f"got '{plane}'"
                )
            about = _reference_point(X, Y, Z, params.get('about', 'bbox_center'))
            index = _MIRROR_PLANES[plane]
            coords = [X, Y, Z]
            coords[index] = 2.0*about[index] - coords[index]
            X, Y, Z = coords
        elif kind == 'permute':
            order = params.get('order', 'xyz')
            if order not in _PERMUTE_ORDERS:
                raise ValueError(
                    f"transform 'permute' order must be one of {', '.join(_PERMUTE_ORDERS)}, "
                    f"got '{order}'"
                )
            source = {'x': X, 'y': Y, 'z': Z}
            X, Y, Z = (source[name] for name in order)
        elif kind == 'reverse':
            # Re-indexing, not geometry: the same nodes, numbered from the other end of
            # one logical axis, so that axis's two faces trade names. It is how a
            # mirrored or oddly permuted grid is made right-handed again.
            axis = params.get('axis')
            if axis not in ('i', 'j', 'k'):
                raise ValueError(f"transform 'reverse' axis must be i, j or k, got '{axis}'")
            dim = 'ijk'.index(axis)
            X, Y, Z = (np.flip(A, axis=dim).copy() for A in (X, Y, Z))
    return X, Y, Z
