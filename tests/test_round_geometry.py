"""Geometry-derived rounding and feature equivalence, without model identities."""
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation
import trimesh

from dashas_drop_sim.catalog import catalog_models
from dashas_drop_sim.round_geometry import characterize_round_geometry


def export(mesh, tmp_path, name='component.stl'):
    path = tmp_path / name
    mesh.export(path)
    return path


def clipped_prism(cuts, height=30):
    angle = np.linspace(0, 2 * np.pi, 96, endpoint=False)
    points = np.column_stack((10 * np.cos(angle), 10 * np.sin(angle)))
    for normal, distance in cuts:
        normal = np.asarray(normal, dtype=float)
        clipped = []
        for first, second in zip(points, np.roll(points, -1, axis=0)):
            a, b = float(first @ normal - distance), float(second @ normal - distance)
            a = 0. if abs(a) < 1e-10 else a
            b = 0. if abs(b) < 1e-10 else b
            if a <= 1e-10:
                clipped.append(first)
            if (a < 0 < b) or (b < 0 < a):
                clipped.append(first + a / (a - b) * (second - first))
        points = np.asarray(clipped)
    n = len(points)
    vertices = np.vstack((np.column_stack((points, np.full(n, -height / 2))),
                          np.column_stack((points, np.full(n, height / 2))),
                          [[*points.mean(axis=0), -height / 2], [*points.mean(axis=0), height / 2]]))
    faces = []
    for i in range(n):
        j = (i + 1) % n
        faces.extend(([2*n, j, i], [2*n+1, n+i, n+j], [i, j, n+j], [i, n+j, n+i]))
    return trimesh.Trimesh(vertices=vertices, faces=faces, process=True)


def test_shared_detector_selects_curved_benchmark_geometries_without_names():
    rounded = {name for name, path in catalog_models(benchmark_only=True).items() if characterize_round_geometry(path) is not None}
    assert rounded == {'Kf1i', 'Kf2a', 'Kf4i', 'Kk1a', 'Kk2i', 'Kk4a', 'Kl1i', 'Kl2a', 'Kl4i', 'Rl1a'}


def test_axis_is_geometric_and_stable_under_rotation_scale_and_translation(tmp_path):
    rotation = Rotation.from_euler('xyz', [24, 53, 16], degrees=True)
    for index, scale in enumerate((.2, 1., 8.)):
        mesh = trimesh.creation.cylinder(radius=10, height=30, sections=64)
        mesh.vertices = rotation.apply(mesh.vertices * scale) + [42, -19, 73]
        result = characterize_round_geometry(export(mesh, tmp_path, f'box_named_{index}.stl'))
        assert result is not None
        assert abs(np.dot(result['axis_part'], rotation.apply([0, 0, 1]))) > 1 - 1e-8
        assert not result['directed_axis']
        assert not result['broad_support_normals_part']
        assert abs(result['feature_scale_mm'] - .2 * scale) < .0001 * scale


def test_long_polygon_edges_do_not_become_circular_by_circumcircle_fit(tmp_path):
    for index, mesh in enumerate((trimesh.creation.box(extents=[20, 20, 30]),
                                  trimesh.creation.cylinder(radius=10, height=30, sections=3),
                                  trimesh.creation.cylinder(radius=10, height=30, sections=6))):
        assert characterize_round_geometry(export(mesh, tmp_path, f'round_named_{index}.stl')) is None


def test_cylinder_ends_are_equivalent_but_cone_ends_are_distinct(tmp_path):
    cylinder = characterize_round_geometry(export(trimesh.creation.cylinder(radius=10, height=30, sections=64), tmp_path))
    cone = characterize_round_geometry(export(trimesh.creation.cone(radius=10, height=30, sections=64), tmp_path, 'cone.stl'))
    assert not cylinder['directed_axis'] and cylinder['end_flip_rotation_part'] is not None
    assert np.linalg.det(cylinder['end_flip_rotation_part']) > .99999
    assert cone['directed_axis'] and cone['end_flip_rotation_part'] is None


def test_large_flat_support_is_detected(tmp_path):
    result = characterize_round_geometry(export(clipped_prism([([1, 0], 0)]), tmp_path))
    assert result is not None and len(result['broad_support_normals_part']) == 1
    assert np.dot(result['broad_support_normals_part'][0], [1, 0, 0]) > .9999
    assert not result['directed_axis']
    assert not result['significant_internal_eccentricity']


def test_equal_opposite_flats_are_equivalent_but_unequal_cuts_are_not(tmp_path):
    symmetric = characterize_round_geometry(export(clipped_prism([([1, 0], 6), ([-1, 0], 6)]), tmp_path))
    assert len(symmetric['broad_support_normals_part']) == 2
    assert len(set(symmetric['broad_support_feature_ids'])) == 1
    normal = Rotation.from_euler('z', 70, degrees=True).apply([-1, 0, 0])[:2]
    asymmetric = characterize_round_geometry(export(clipped_prism([([-1, 0], 3), (normal, 5)]), tmp_path, 'unequal.stl'))
    assert asymmetric is not None
    assert len(asymmetric['broad_support_normals_part']) == 2
    assert len(set(asymmetric['broad_support_feature_ids'])) == 2


def test_fine_pin_clocking_does_not_hide_main_round_axis(tmp_path):
    body = trimesh.creation.cylinder(radius=9, height=50, sections=64)
    pins = []
    for xy in ((2, 0), (-1, 1), (-1, -1)):
        pin = trimesh.creation.cylinder(radius=.35, height=4, sections=16)
        pin.apply_translation([*xy, 27])
        pins.append(pin)
    mesh = trimesh.util.concatenate([body, *pins])
    result = characterize_round_geometry(export(mesh, tmp_path))
    assert result is not None and abs(result['axis_part'][2]) > .9999
    assert not result['broad_support_normals_part']
    assert not result['significant_internal_eccentricity']


def test_cache_is_invalidated_by_geometry_not_selected_by_filename(tmp_path):
    path = export(trimesh.creation.cylinder(radius=10, height=30, sections=64), tmp_path, 'Qf1i.stl')
    before = characterize_round_geometry(path)
    before['axis_part'][0] = 123
    assert characterize_round_geometry(path)['axis_part'][0] != 123
    trimesh.creation.box(extents=[20, 20, 30]).export(path)
    assert characterize_round_geometry(path) is None


def test_symmetric_internal_moments_do_not_prove_chiral_end_equivalence(tmp_path):
    normal = Rotation.from_euler('z', 70, degrees=True).apply([-1, 0, 0])[:2]
    mesh = clipped_prism([([-1, 0], 3), (normal, 5)])
    result = characterize_round_geometry(export(mesh, tmp_path))
    assert abs(result['axial_mass_offset_mm']) < result['feature_scale_mm']
    assert result['directed_axis']


def test_curvature_rule_is_consistent_across_adequate_tessellations(tmp_path):
    results = []
    for sections in (16, 24, 64, 128):
        mesh = trimesh.creation.cylinder(radius=10, height=30, sections=sections)
        result = characterize_round_geometry(export(mesh, tmp_path, f'tessellation_{sections}.stl'))
        assert result is not None
        results.append((result['directed_axis'], len(result['broad_support_normals_part'])))
    assert results == [(False, 0)] * 4


def test_isotropic_rounded_body_does_not_get_an_arbitrary_shaft_axis(tmp_path):
    sphere = trimesh.creation.icosphere(subdivisions=3, radius=10)
    assert characterize_round_geometry(export(sphere, tmp_path)) is None


def test_oval_curvature_is_not_hidden_by_one_locally_matching_circle(tmp_path):
    # Its 0/90-degree clockings have different widths. A partial local circle
    # fit must not label the unsupported elliptical remainder rotationally
    # interchangeable with that circle.
    ellipse = trimesh.creation.cylinder(radius=10, height=30, sections=128)
    ellipse.apply_scale([1.5, 1, 1])
    assert characterize_round_geometry(export(ellipse, tmp_path)) is None
