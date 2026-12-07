"""Geometry-derived large-feature description for rounded support families.

Lengths are millimetres.  Detection is independent of names, catalogue IDs,
triangle counts and source-frame orientation.  The sole detail scale is a
fraction of the cross-section diameter; it does not alter collision geometry.
"""
from __future__ import annotations

from functools import lru_cache
import hashlib
from itertools import combinations
import math
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull, QhullError
from scipy.spatial.transform import Rotation
import trimesh

MODEL_VERSION = "geometry-rounded-large-features-v1"
FEATURE_SCALE_FRACTION = .01
MINIMUM_ROUND_ARC_FRACTION = .35
MINIMUM_ARC_DEGREES = 90.
MAXIMUM_CIRCLE_SAMPLES = 24
BROAD_PLANE_AREA_FRACTION = .08
MINIMUM_FLAT_BOUNDARY_FRACTION = .03
NORMAL_TOLERANCE_DEG = 5.


def _canonical_axis(axis):
    axis = np.asarray(axis, dtype=float)
    axis = axis / np.linalg.norm(axis)
    if axis[int(np.argmax(np.abs(axis)))] < 0:
        axis = -axis
    return axis


def _basis(axis):
    first = np.eye(3)[int(np.argmin(np.abs(axis)))]
    u = first - axis * float(first @ axis)
    u /= np.linalg.norm(u)
    return np.column_stack((u, np.cross(axis, u), axis))


def projected_circle_fit(points):
    """Recognize curved boundary arcs without calling polygons cylinders.

    A long chord joining points on a circumcircle is a flat support, not a
    tessellated circular arc.  The sagitta test makes that distinction using
    the same physical feature scale as the radial fit.
    """
    points = np.asarray(points, dtype=float)
    try:
        boundary = points[ConvexHull(points).vertices]
    except (ValueError, QhullError):
        return None
    if len(boundary) < 3:
        return None
    diameter = float(np.linalg.norm(boundary[:, None] - boundary[None, :], axis=2).max())
    tolerance = FEATURE_SCALE_FRACTION * diameter
    if tolerance <= 0:
        return None
    origin = boundary.mean(axis=0)
    p = boundary - origin
    indices = np.unique(np.linspace(0, len(p) - 1, min(len(p), MAXIMUM_CIRCLE_SAMPLES), dtype=int))
    triples = np.asarray(list(combinations(indices, 3)), dtype=int)
    a, b, c = (p[triples[:, i]] for i in range(3))
    v, w = b - a, c - a
    det = 2 * (v[:, 0] * w[:, 1] - v[:, 1] * w[:, 0])
    valid = np.abs(det) > 1e-8 * diameter * diameter
    a, v, w, det = a[valid], v[valid], w[valid], det[valid]
    if not len(det):
        return None
    vv, ww = (v * v).sum(axis=1), (w * w).sum(axis=1)
    centers = a + np.column_stack((w[:, 1] * vv - v[:, 1] * ww,
                                   v[:, 0] * ww - w[:, 0] * vv)) / det[:, None]
    radii = np.linalg.norm(a - centers, axis=1)
    valid = (radii > .12 * diameter) & (radii < 1.2 * diameter)
    centers, radii = centers[valid], radii[valid]
    if not len(radii):
        return None
    # Exact and finely tessellated circles otherwise generate thousands of
    # numerically duplicate hypotheses. This affects work only, not tolerance.
    bins = np.round(np.column_stack((centers, radii)) / (tolerance * .05)).astype(np.int64)
    _, unique = np.unique(bins, axis=0, return_index=True)
    centers, radii = centers[unique], radii[unique]
    distances = np.linalg.norm(p[None] - centers[:, None], axis=2)
    edges = np.roll(p, -1, axis=0) - p
    lengths = np.linalg.norm(edges, axis=1)
    radial = np.abs(distances - radii[:, None]) <= tolerance
    sagitta = radii[:, None] - np.sqrt(np.maximum(0., radii[:, None] ** 2 - (lengths[None] / 2) ** 2))
    supported = radial & np.roll(radial, -1, axis=1) & (lengths[None] < 2 * radii[:, None]) & (sagitta <= tolerance)
    fractions = (supported * lengths[None]).sum(axis=1) / lengths.sum()
    arc = (supported * 2 * np.arcsin(np.clip(lengths[None] / (2 * radii[:, None]), 0, 1))).sum(axis=1)
    fractions[arc < math.radians(MINIMUM_ARC_DEGREES)] = 0
    score = fractions.max(initial=0)
    if score < MINIMUM_ROUND_ARC_FRACTION:
        return None
    candidates = np.flatnonzero(fractions >= score - 1e-12)
    residual = np.array([np.average(np.abs(distances[i] - radii[i]), weights=lengths * supported[i])
                         for i in candidates])
    best = int(candidates[int(np.argmin(residual))])
    # Refit all accepted arc endpoints to remove dependence on the sampled
    # triple and reduce STL tessellation round-off.
    matched = supported[best] | np.roll(supported[best], 1)
    fit_points = p[matched]
    matrix = np.column_stack((2 * fit_points, np.ones(len(fit_points))))
    solution = np.linalg.lstsq(matrix, np.einsum('ij,ij->i', fit_points, fit_points), rcond=None)[0]
    center = solution[:2]
    radius = math.sqrt(max(0., solution[2] + center @ center))
    # A local osculating circle can fit part of an ellipse. It must not make
    # the remaining, genuinely different curvature disappear. Every boundary
    # section must be represented by this circle or a substantial flat.
    refit_distances = np.linalg.norm(p - center, axis=1)
    radial_match = np.abs(refit_distances - radius) <= tolerance
    refit_sagitta = radius - np.sqrt(np.maximum(0., radius ** 2 - (lengths / 2) ** 2))
    circular_edges = (radial_match & np.roll(radial_match, -1) &
                      (lengths < 2 * radius) & (refit_sagitta <= tolerance))
    edge_normals = np.column_stack((edges[:, 1], -edges[:, 0])) / lengths[:, None]
    flat_edges = np.zeros(len(lengths), dtype=bool)
    perimeter = float(lengths.sum())
    seeds = np.flatnonzero(~circular_edges & (lengths >= MINIMUM_FLAT_BOUNDARY_FRACTION * perimeter))
    for index in seeds:
        normal = edge_normals[index]
        offset = float(normal @ p[index])
        distances_to_plane = np.abs(p @ normal - offset)
        flat_edges |= ((distances_to_plane <= tolerance) &
                       (np.roll(distances_to_plane, -1) <= tolerance) &
                       (edge_normals @ normal >= math.cos(math.radians(NORMAL_TOLERANCE_DEG))))
    covered = circular_edges | flat_edges
    unexplained_fraction = float(lengths[~covered].sum() / perimeter)
    if unexplained_fraction > FEATURE_SCALE_FRACTION + 1e-12:
        return None
    arc_fraction = float(lengths[circular_edges].sum() / perimeter)
    if arc_fraction < MINIMUM_ROUND_ARC_FRACTION:
        return None
    return dict(center=(center + origin).tolist(), radius=float(radius),
                diameter=diameter, tolerance=tolerance, arc_fraction=arc_fraction,
                arc_degrees=float(np.degrees(arc[best])), boundary=boundary.tolist(),
                supported_edges=circular_edges.tolist(), flat_supported_edges=flat_edges.tolist(),
                boundary_coverage_fraction=1 - unexplained_fraction,
                unexplained_boundary_fraction=unexplained_fraction,
                radial_residual_mm=float(np.abs(np.linalg.norm(fit_points - center, axis=1) - radius).mean()))


def _axis_candidates(mesh, hull):
    candidates = []
    for tensor in (mesh.moment_inertia, hull.moment_inertia,
                   np.cov(np.asarray(hull.vertices).T)):
        if np.isfinite(tensor).all():
            candidates.extend(np.linalg.eigh(tensor)[1].T)
    areas = np.asarray([hull.area_faces[f].sum() for f in hull.facets])
    normals = np.asarray(hull.facets_normal)
    if len(normals):
        candidates.extend(normals[np.argsort(areas)[-8:]])
        weighted = np.einsum('i,ij,ik->jk', areas / areas.sum(), normals, normals)
        candidates.extend(np.linalg.eigh(weighted)[1].T)
    result = []
    for item in candidates:
        axis = _canonical_axis(item)
        if not any(abs(axis @ old) > 1 - 1e-12 for old in result):
            result.append(axis)
    return result


def _support_error(points, rotation, center, directions):
    original = points - center
    transformed = original @ rotation.T
    return float(np.abs((original @ directions.T).max(axis=0) -
                        (transformed @ directions.T).max(axis=0)).max())


def _surface_samples(vertices, center, maximum=128):
    """Deterministic farthest-spaced samples, independent of face subdivision."""
    vertices = np.asarray(vertices)
    if len(vertices) <= maximum:
        return vertices
    first = int(np.argmax(np.einsum('ij,ij->i', vertices - center, vertices - center)))
    selected = [first]
    distances = np.einsum('ij,ij->i', vertices - vertices[first], vertices - vertices[first])
    for _ in range(maximum - 1):
        index = int(np.argmax(distances))
        selected.append(index)
        delta = vertices - vertices[index]
        distances = np.minimum(distances, np.einsum('ij,ij->i', delta, delta))
    return vertices[selected]


def _surface_error(mesh, rotation, center):
    """Check full solid surfaces after cheap necessary symmetry conditions.

    Nearest *triangle* distance avoids mistaking different tessellation phase
    for an asymmetric solid. Chunking avoids an all-faces memory expansion.
    """
    points = _surface_samples(mesh.vertices, center)
    points = (points - center) @ rotation.T + center
    chunk = max(1, min(16, 20000 // len(mesh.faces)))
    worst = 0.
    for start in range(0, len(points), chunk):
        _, distances, _ = trimesh.proximity.closest_point_naive(mesh, points[start:start + chunk])
        worst = max(worst, float(distances.max(initial=0.)))
    return worst


def _description(path):
    mesh = trimesh.load_mesh(path, process=True)
    if not isinstance(mesh, trimesh.Trimesh) or not mesh.is_watertight or not mesh.is_volume:
        return None
    hull = mesh.convex_hull
    vertices = np.asarray(hull.vertices, dtype=float)
    candidates = []
    for axis in _axis_candidates(mesh, hull):
        basis = _basis(axis)
        fit = projected_circle_fit(vertices @ basis[:, :2])
        if fit is not None:
            candidates.append((round(fit['arc_fraction'], 12), -fit['radial_residual_mm'] / fit['diameter'], axis, basis, fit))
    if not candidates:
        return None
    candidates.sort(key=lambda entry: (entry[0], entry[1]), reverse=True)
    # An isotropic rounded body has no reproducible shaft axis. Leave it to
    # the general classifier rather than invent a coordinate-dependent axis.
    eigenvalues = np.linalg.eigvalsh(mesh.moment_inertia)
    isotropic = np.ptp(eigenvalues) <= .02 * max(float(np.mean(eigenvalues)), np.finfo(float).tiny)
    if isotropic and any(entry[0] > .9 and abs(entry[2] @ candidates[0][2]) < math.cos(math.radians(20))
                         for entry in candidates[1:]):
        return None
    _, _, axis, basis, fit = candidates[0]
    scale = fit['tolerance']
    center_mass = np.asarray(mesh.center_mass, dtype=float)
    stations = vertices @ axis
    axial_middle = .5 * (stations.min() + stations.max())
    axis_origin = basis[:, :2] @ np.asarray(fit['center']) + axis * axial_middle
    radial_offset = center_mass - axis_origin - axis * float((center_mass - axis_origin) @ axis)
    axial_offset = float(center_mass @ axis - axial_middle)
    profile = []
    hull_edges = vertices[np.asarray(hull.edges_unique)]
    edge_stations = hull_edges @ axis
    for fraction in np.linspace(0., 1., 9):
        station = float(stations.min() + fraction * np.ptp(stations))
        lower, upper = edge_stations[:, 0], edge_stations[:, 1]
        usable = (np.minimum(lower, upper) <= station + 1e-10) & (np.maximum(lower, upper) >= station - 1e-10) & (np.abs(upper - lower) > 1e-12)
        if usable.any():
            weight = (station - lower[usable]) / (upper[usable] - lower[usable])
            section = hull_edges[usable, 0] + weight[:, None] * (hull_edges[usable, 1] - hull_edges[usable, 0])
            radial = (section - axis_origin) @ basis[:, :2]
            radius = float(np.linalg.norm(radial, axis=1).max())
        else:
            radius = 0.
        profile.append(dict(axial_fraction=float(fraction), radius_mm=radius))
    normals = np.asarray(hull.facets_normal)
    areas = np.asarray([hull.area_faces[f].sum() for f in hull.facets])
    side = np.abs(normals @ axis) < math.cos(math.radians(20))
    lateral_area = float(areas[side].sum())
    boundary = np.asarray(fit['boundary'])
    edges = np.roll(boundary, -1, axis=0) - boundary
    lengths = np.linalg.norm(edges, axis=1)
    edge_normals = np.column_stack((edges[:, 1], -edges[:, 0])) / lengths[:, None]
    flat_directions = edge_normals[~np.asarray(fit['supported_edges']) & (lengths >= MINIMUM_FLAT_BOUNDARY_FRACTION * lengths.sum())]
    broad = []
    for normal, area, is_side in zip(normals, areas, side):
        if not is_side:
            continue
        radial = normal @ basis[:, :2]
        radial /= max(float(np.linalg.norm(radial)), 1e-15)
        has_flat = bool(len(flat_directions) and (flat_directions @ radial).max() >= math.cos(math.radians(NORMAL_TOLERANCE_DEG)))
        substantial_plane = area >= BROAD_PLANE_AREA_FRACTION * lateral_area
        if has_flat or substantial_plane:
            if not any(normal @ entry['normal_part'] >= math.cos(math.radians(NORMAL_TOLERANCE_DEG)) for entry in broad):
                broad.append(dict(normal_part=normal.tolist(), area_mm2=float(area)))
    coarse_points = vertices - center_mass
    coarse_mass_center = np.asarray(hull.center_mass, dtype=float)
    internal_offset = center_mass - coarse_mass_center
    internal_radial_offset = internal_offset - axis * float(internal_offset @ axis)
    # Support-function sampling includes all true hull face normals, both
    # directions and an azimuth/elevation lattice. It measures physical error,
    # rather than nearest tessellation-vertex distance.
    extra = []
    for elevation in (-.8, -.4, 0., .4, .8):
        for theta in np.linspace(0, 2 * np.pi, 72, endpoint=False):
            extra.append(basis @ [math.sqrt(1 - elevation ** 2) * math.cos(theta),
                                  math.sqrt(1 - elevation ** 2) * math.sin(theta), elevation])
    directions = np.vstack((normals, -normals, np.asarray(extra), axis, -axis))
    # Proper end reversal must preserve both the coarse solid and its mass
    # placement. Axial COM offset is a necessary condition, not proof by itself.
    flip = None
    flip_error = None
    flip_surface_error = None
    flip_candidates = [basis[:, 0], basis[:, 1]]
    for vector in np.linalg.eigh(mesh.moment_inertia)[1].T:
        vector = vector - axis * float(vector @ axis)
        if np.linalg.norm(vector) > .5:
            flip_candidates.append(vector / np.linalg.norm(vector))
    for entry in broad:
        vector = np.asarray(entry['normal_part'])
        vector -= axis * float(vector @ axis)
        if np.linalg.norm(vector) > .5:
            vector /= np.linalg.norm(vector)
            flip_candidates.extend((vector.copy(), np.cross(axis, vector)))
    if 2 * abs(axial_offset) <= scale:
        for vector in flip_candidates:
            rotation = Rotation.from_rotvec(np.pi * vector).as_matrix()
            error = _support_error(vertices, rotation, axis_origin, directions)
            mass_error = float(np.linalg.norm(rotation @ (center_mass - axis_origin) - (center_mass - axis_origin)))
            inertia = np.asarray(mesh.moment_inertia)
            inertia_error = float(np.linalg.norm(rotation @ inertia @ rotation.T - inertia) / max(np.linalg.norm(inertia), np.finfo(float).tiny))
            if error <= scale and mass_error <= scale and inertia_error <= 2 * FEATURE_SCALE_FRACTION:
                surface_error = _surface_error(mesh, rotation, axis_origin)
                if surface_error <= scale and (flip_error is None or error < flip_error):
                    flip, flip_error, flip_surface_error = rotation, error, surface_error
    rotations = [np.eye(3)]
    angles = [0.]
    broad_normals = np.asarray([entry['normal_part'] for entry in broad]).reshape(-1, 3)
    for a in broad_normals:
        for b in broad_normals:
            aa, bb = a - axis * float(a @ axis), b - axis * float(b @ axis)
            if min(np.linalg.norm(aa), np.linalg.norm(bb)) < 1e-8:
                continue
            aa, bb = aa / np.linalg.norm(aa), bb / np.linalg.norm(bb)
            angles.append(math.atan2(float(axis @ np.cross(aa, bb)), float(aa @ bb)))
    for angle in angles:
        rotation = Rotation.from_rotvec(axis * angle).as_matrix()
        mass_error = float(np.linalg.norm(rotation @ (center_mass - axis_origin) - (center_mass - axis_origin)))
        inertia = np.asarray(mesh.moment_inertia)
        inertia_error = float(np.linalg.norm(rotation @ inertia @ rotation.T - inertia) / max(np.linalg.norm(inertia), np.finfo(float).tiny))
        if (_support_error(vertices, rotation, axis_origin, directions) <= scale
                and mass_error <= scale and inertia_error <= 2 * FEATURE_SCALE_FRACTION):
            if not any(np.linalg.norm(rotation - old) < 1e-7 for old in rotations):
                rotations.append(rotation)
    if flip is not None:
        rotations += [flip @ rotation for rotation in list(rotations)]
    # Plane equivalence comes from geometry-preserving proper rotations, not
    # from assuming every planar face has the same role.
    parent = list(range(len(broad)))
    def owner(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for rotation in rotations:
        for i, normal in enumerate(broad_normals):
            distances = broad_normals @ (rotation @ normal)
            for j in np.flatnonzero(distances >= math.cos(math.radians(NORMAL_TOLERANCE_DEG))):
                if abs(broad[i]['area_mm2'] - broad[int(j)]['area_mm2']) <= max(broad[i]['area_mm2'], broad[int(j)]['area_mm2']) * .05:
                    parent[owner(i)] = owner(int(j))
    orbit_labels = {key: i for i, key in enumerate(sorted({owner(i) for i in range(len(broad))}))}
    ids = [orbit_labels[owner(i)] for i in range(len(broad))]
    return dict(model=MODEL_VERSION, axis_part=axis.tolist(), directed_axis=flip is None,
                broad_support_normals_part=broad_normals.tolist(), broad_support_feature_ids=ids,
                broad_support_features=[{**entry, 'equivalence_id': ids[i]} for i, entry in enumerate(broad)],
                end_flip_rotation_part=None if flip is None else flip.tolist(),
                macro_symmetry_rotations_part=[rotation.tolist() for rotation in rotations],
                coarse_vertices_part=coarse_points.tolist(), coarse_center_source_mm=center_mass.tolist(),
                coarse_mass_center_source_mm=coarse_mass_center.tolist(),
                internal_mass_offset_part_mm=internal_offset.tolist(),
                internal_radial_mass_offset_part_mm=internal_radial_offset.tolist(),
                internal_radial_mass_offset_mm=float(np.linalg.norm(internal_radial_offset)),
                significant_internal_eccentricity=bool(np.linalg.norm(internal_radial_offset) > scale),
                axis_origin_source_mm=axis_origin.tolist(),
                center_mass_offset_from_axis_part=radial_offset.tolist(),
                radial_mass_offset_mm=float(np.linalg.norm(radial_offset)),
                significant_eccentricity=bool(np.linalg.norm(radial_offset) > scale),
                axial_mass_offset_mm=axial_offset, end_flip_error_mm=flip_error,
                end_flip_surface_error_mm=flip_surface_error,
                circle_radius_mm=fit['radius'], feature_scale_mm=scale,
                axial_extent_mm=float(np.ptp(stations)), axial_radius_profile=profile,
                rounded_arc_fraction=fit['arc_fraction'], rounded_arc_degrees=fit['arc_degrees'],
                rounded_boundary_coverage_fraction=fit['boundary_coverage_fraction'],
                unexplained_boundary_fraction=fit['unexplained_boundary_fraction'],
                circle_fit_residual_mm=fit['radial_residual_mm'],
                axis_basis_part=basis.tolist(), confidence=fit['arc_fraction'],
                settings=dict(feature_scale_fraction=FEATURE_SCALE_FRACTION,
                              minimum_round_arc_fraction=MINIMUM_ROUND_ARC_FRACTION,
                              minimum_arc_degrees=MINIMUM_ARC_DEGREES,
                              broad_plane_area_fraction=BROAD_PLANE_AREA_FRACTION,
                              minimum_flat_boundary_fraction=MINIMUM_FLAT_BOUNDARY_FRACTION,
                              maximum_unexplained_boundary_fraction=FEATURE_SCALE_FRACTION,
                              maximum_end_symmetry_surface_samples=128,
                              normal_tolerance_deg=NORMAL_TOLERANCE_DEG),
                interpretation='Large-feature support equivalence; no collision mesh or exact recognition symmetry is changed.')


@lru_cache(maxsize=128)
def _cached(path, digest):
    return _description(Path(path))


def characterize_round_geometry(mesh_path):
    """Return geometry-derived rounded features, or None for polygonal solids.

    The checksum invalidates memoized geometry only. It does not select a rule.
    Returned dictionaries are independent copies so callers cannot mutate the
    shared cached geometry descriptor.
    """
    import copy
    path = Path(mesh_path).expanduser().resolve()
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    return copy.deepcopy(_cached(str(path), digest))
