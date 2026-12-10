"""Behavioral contracts for geometry-derived, name-independent round grouping."""
from __future__ import annotations

import copy
import json
from types import SimpleNamespace

import numpy as np
from scipy.spatial.transform import Rotation
import trimesh

from dashas_drop_sim.grouping import analyze_groups
from dashas_drop_sim.grouped_run import retained_group
from dashas_drop_sim.observed import ObservedPoseResolver
from dashas_drop_sim.rounded_grouping import MODEL_VERSION, PREVIOUS_MODEL_VERSION, grouped_resolver


RECOGNITION = {
    "quaternion_order": "xyzw",
    "rotation": "part_to_chute",
    "symmetry_symbol": "C1",
    "symmetry_quaternions_xyzw": [[0, 0, 0, 1]],
    "continuous_axis_part": None,
    "tolerance_deg": 5,
    "ambiguity_margin_deg": 1,
}


def observations(items):
    return [{"id": key, "quaternion_xyzw": rot.as_quat().tolist(), "count": 1}
            for key, rot in items]


def partitions(result):
    return {frozenset(group) for group in result["groups"]}


def analyze(tmp_path, mesh, members, name="unseen_component.stl", *, model=None):
    path = tmp_path / name
    mesh.export(path)
    return analyze_groups(path, members, copy.deepcopy(RECOGNITION), model=model)


def along_belt():
    return Rotation.from_euler("y", 90, degrees=True)


def clipped_round_prism(cuts):
    """Extrude a clipped circle using convex hulls, with no optional triangulator."""
    angles = np.linspace(0, 2 * np.pi, 193)[:-1]
    polygon = 10 * np.column_stack((np.cos(angles), np.sin(angles)))
    for normal, limit in cuts:
        normal = np.asarray(normal, dtype=float)
        clipped = []
        for first, second in zip(polygon, np.roll(polygon, -1, axis=0)):
            da, db = float(first @ normal - limit), float(second @ normal - limit)
            if da <= 0:
                clipped.append(first)
            if (da < 0 < db) or (db < 0 < da):
                clipped.append(first + (second - first) * da / (da - db))
        polygon = np.asarray(clipped)
    vertices = np.vstack((np.column_stack((polygon, np.full(len(polygon), -15))),
                          np.column_stack((polygon, np.full(len(polygon), 15)))))
    return trimesh.Trimesh(vertices=vertices, faces=[]).convex_hull


def eccentric_annular_prism():
    """A closed cylinder with one substantial off-axis through hole."""
    count = 96
    angles = np.linspace(0, 2 * np.pi, count, endpoint=False)
    directions = np.column_stack((np.cos(angles), np.sin(angles)))
    outer = 10 * directions
    inner = 5 * directions + [4, 0]
    rings = [np.column_stack((xy, np.full(count, z)))
             for xy, z in ((outer, -15), (outer, 15), (inner, -15), (inner, 15))]
    vertices, faces = np.vstack(rings), []
    for i in range(count):
        j = (i + 1) % count
        ob, oj, ot, otj = i, j, count + i, count + j
        ib, ij, it, itj = 2 * count + i, 2 * count + j, 3 * count + i, 3 * count + j
        faces.extend(((ob, oj, otj), (ob, otj, ot),
                      (ib, itj, ij), (ib, it, itj),
                      (ot, otj, itj), (ot, itj, it),
                      (ob, ij, oj), (ob, ib, ij)))
    return trimesh.Trimesh(vertices=vertices, faces=np.asarray(faces), process=True)


def test_full_circle_clocking_is_one_family_without_full_quaternion_guard(tmp_path):
    mesh = trimesh.creation.cylinder(radius=9, height=30, sections=96)
    q = along_belt()
    members = observations([(f"phase_{angle}", q * Rotation.from_euler("z", angle, degrees=True))
                            for angle in (0, 45, 90, 135, 180, 225, 270, 315)])
    result = analyze(tmp_path, mesh, members)
    assert partitions(result) == {frozenset(m["id"] for m in members)}
    assert result["model"] != "observed-seated-geodesic-basins-v1"


def test_symmetric_round_solid_can_reverse_ends_but_cone_cannot(tmp_path):
    q = along_belt()
    members = observations([("forward", q), ("reverse", q * Rotation.from_euler("x", 180, degrees=True))])
    symmetric = analyze(tmp_path, trimesh.creation.cylinder(radius=9, height=30, sections=96), members, "symmetric.stl")
    asymmetric = analyze(tmp_path, trimesh.creation.cone(radius=9, height=30, sections=96), members, "asymmetric.stl")
    assert partitions(symmetric) == {frozenset(("forward", "reverse"))}
    assert partitions(asymmetric) == {frozenset(("forward",)), frozenset(("reverse",))}


def test_broad_flat_contact_is_not_merged_with_rounded_side(tmp_path):
    angles = np.linspace(-np.pi / 2, np.pi / 2, 97)
    xy = 10 * np.column_stack((np.cos(angles), np.sin(angles)))
    vertices = np.vstack((np.column_stack((xy, np.full(len(xy), -15))),
                          np.column_stack((xy, np.full(len(xy), 15)))))
    # A convex half-round prism, constructed without a polygon triangulation dependency.
    mesh = trimesh.Trimesh(vertices=vertices, faces=[]).convex_hull
    q = along_belt()
    members = observations([("rounded_0", q),
                            ("rounded_20", q * Rotation.from_euler("z", 20, degrees=True)),
                            ("flat", q * Rotation.from_euler("z", 180, degrees=True))])
    groups = partitions(analyze(tmp_path, mesh, members))
    assert frozenset(("rounded_0", "rounded_20")) in groups
    assert frozenset(("flat",)) in groups


def test_geometrically_equivalent_opposite_flats_can_share_family(tmp_path):
    mesh = clipped_round_prism([([1, 0], 6), ([-1, 0], 6)])
    q = along_belt()
    members = observations([("flat_a", q), ("flat_b", q * Rotation.from_euler("z", 180, degrees=True))])
    assert partitions(analyze(tmp_path, mesh, members)) == {frozenset(("flat_a", "flat_b"))}


def test_unequal_large_flats_are_not_merged_just_because_both_are_flat(tmp_path):
    angle = np.radians(70)
    mesh = clipped_round_prism([([-1, 0], 3), ([-np.cos(angle), -np.sin(angle)], 5)])
    q = along_belt()
    members = observations([("flat_a", q * Rotation.from_euler("z", 180, degrees=True)),
                            ("flat_b", q * Rotation.from_euler("z", 110, degrees=True))])
    assert partitions(analyze(tmp_path, mesh, members)) == {frozenset(("flat_a",)), frozenset(("flat_b",))}


def test_eccentric_clocking_uses_coarse_supports_by_default_and_v1_can_be_replayed(tmp_path):
    mesh = eccentric_annular_prism()
    assert mesh.is_watertight and mesh.is_volume
    assert np.linalg.norm(mesh.center_mass - mesh.convex_hull.center_mass) > 1
    q = along_belt()
    members = observations([("heavy_side_a", q),
                            ("heavy_side_b", q * Rotation.from_euler("z", 90, degrees=True))])
    current = analyze(tmp_path, mesh, members)
    archived = analyze(tmp_path, mesh, members, model=PREVIOUS_MODEL_VERSION)
    assert current["model"] == MODEL_VERSION
    assert partitions(current) == {frozenset(("heavy_side_a", "heavy_side_b"))}
    assert current["internal_mass_offset_direction_applied"] is False
    assert current["geometry"]["significant_internal_eccentricity"]
    assert all(feature["internal_feature_direction_chute"] is not None
               for feature in current["contact_evidence"].values())
    assert archived["model"] == PREVIOUS_MODEL_VERSION
    assert partitions(archived) == {frozenset(("heavy_side_a",)), frozenset(("heavy_side_b",))}
    assert "internal_mass_offset_direction_applied" not in archived


def test_eccentric_support_policy_is_name_and_order_independent(tmp_path):
    mesh = eccentric_annular_prism()
    q = along_belt()
    members = observations([("first", q),
                            ("clocked", q * Rotation.from_euler("z", 90, degrees=True)),
                            ("end", Rotation.identity())])
    for model in (MODEL_VERSION, PREVIOUS_MODEL_VERSION):
        expected = analyze(tmp_path, mesh, members, "Kk2i.stl", model=model)
        actual = analyze(tmp_path, mesh, list(reversed(members)), "unregistered.stl", model=model)
        assert actual == expected


def test_saved_rounded_resolver_preserves_v1_and_v2_clocking_policies(tmp_path):
    mesh = eccentric_annular_prism()
    q = along_belt()
    members = observations([("first", q),
                            ("clocked", q * Rotation.from_euler("z", 90, degrees=True))])
    path = tmp_path / "eccentric.stl"
    mesh.export(path)
    direct = ObservedPoseResolver(path, data={"poses": members, "recognition": RECOGNITION})
    unsampled = (q * Rotation.from_euler("z", 45, degrees=True)).as_quat()
    for model in (MODEL_VERSION, PREVIOUS_MODEL_VERSION):
        analysis = analyze_groups(path, members, RECOGNITION, model=model)
        mapping = {key: f"group_{i}" for i, group in enumerate(analysis["groups"]) for key in group}
        # The resolver must use the recorded model after JSON persistence.
        resolver = grouped_resolver(direct, mapping, json.loads(json.dumps(analysis)))
        for member in members:
            match = resolver.resolve(member["quaternion_xyzw"])
            assert match.status == "matched" and match.pose_id == mapping[member["id"]]
        match = resolver.resolve(unsampled)
        if model == MODEL_VERSION:
            assert match.status == "matched" and match.pose_id == mapping["first"]
        else:
            assert match.status == "unmatched"


def test_matching_oblique_states_can_merge_without_cartesian_snapping(tmp_path):
    mesh = trimesh.creation.cylinder(radius=9, height=30, sections=96)
    q = along_belt()
    members = observations([("oblique_a", Rotation.from_euler("z", 20, degrees=True) * q),
                            ("oblique_b", Rotation.from_euler("z", 24, degrees=True) * q
                             * Rotation.from_euler("z", 130, degrees=True)),
                            ("different_tilt", Rotation.from_euler("z", 38, degrees=True) * q)])
    groups = partitions(analyze(tmp_path, mesh, members))
    assert frozenset(("oblique_a", "oblique_b")) in groups
    assert frozenset(("different_tilt",)) in groups


def test_axis_angle_complete_link_prevents_chained_merging(tmp_path):
    mesh = trimesh.creation.cylinder(radius=9, height=30, sections=96)
    q = along_belt()
    # Keep the same oblique support regime; only the pairwise axis spread changes.
    rotations = {str(angle): Rotation.from_euler("z", angle, degrees=True) * q for angle in (20, 28, 36)}
    members = observations(list(rotations.items()))
    groups = analyze(tmp_path, mesh, members)["groups"]
    assert len(groups) == 2
    for group in groups:
        axes = [rotations[key].apply([0, 0, 1]) for key in group]
        for first in axes:
            for second in axes:
                assert np.degrees(np.arccos(np.clip(abs(first @ second), -1, 1))) <= 10 + 1e-6


def test_cad_rotation_filename_and_scale_do_not_change_partition(tmp_path):
    mesh = trimesh.creation.cone(radius=9, height=30, sections=96)
    q = along_belt()
    base = observations([("front", q), ("clocked", q * Rotation.from_euler("z", 123, degrees=True)),
                         ("back", q * Rotation.from_euler("x", 180, degrees=True))])
    expected = partitions(analyze(tmp_path, mesh, base, "first_name.stl"))
    changed = mesh.copy()
    cad_rotation = Rotation.from_euler("xyz", [24, 17, -39], degrees=True)
    transform = np.eye(4)
    transform[:3, :3] = cad_rotation.as_matrix()
    changed.apply_transform(transform)
    changed.apply_scale(2.5)
    transformed = [{**member,
                    "quaternion_xyzw": (Rotation.from_quat(member["quaternion_xyzw"])
                                         * cad_rotation.inv()).as_quat().tolist()} for member in base]
    actual = partitions(analyze(tmp_path, changed, transformed, "unrelated_new_name.stl"))
    assert actual == expected


def test_grouping_is_order_invariant_and_preserves_records(tmp_path):
    mesh = trimesh.creation.cylinder(radius=9, height=30, sections=96)
    q = along_belt()
    members = observations([("a", q), ("b", q * Rotation.from_euler("z", 145, degrees=True)),
                            ("tilted", Rotation.from_euler("z", 30, degrees=True) * q)])
    before = json.dumps(members, sort_keys=True)
    descriptor = copy.deepcopy(RECOGNITION)
    path = tmp_path / "retained_source.stl"
    mesh.export(path)
    first = analyze_groups(path, members, descriptor)
    second = analyze_groups(path, list(reversed(members)), descriptor)
    assert first == second
    assert json.dumps(members, sort_keys=True) == before
    assert descriptor == RECOGNITION


def test_non_round_unknown_box_keeps_general_grouping_route(tmp_path):
    mesh = trimesh.creation.box(extents=(18, 18, 30))
    members = observations([("a", Rotation.identity()),
                            ("b", Rotation.from_euler("z", 90, degrees=True))])
    result = analyze(tmp_path, mesh, members, "round_sounding_filename.stl")
    assert result["model"] == "observed-seated-geodesic-basins-v1"
    assert partitions(result) == {frozenset(("a",)), frozenset(("b",))}


def test_retention_accepts_unsampled_equivalent_clocking_trace(tmp_path):
    mesh = trimesh.creation.cylinder(radius=9, height=30, sections=96)
    q = along_belt()
    members = observations([("source", q)])
    path = tmp_path / "new_round_body.stl"
    mesh.export(path)
    analysis = analyze_groups(path, members, copy.deepcopy(RECOGNITION))
    direct = ObservedPoseResolver(path, data={"poses": members, "recognition": RECOGNITION})
    mapping = {"source": "group_000"}
    resolver = grouped_resolver(direct, mapping, analysis)
    clocking = [(q * Rotation.from_euler("z", angle, degrees=True)).as_quat().tolist() for angle in (90, 180, 270)]
    assert direct.grouped(mapping).resolve(clocking[0]).status == "unmatched"
    outcome = SimpleNamespace(status="settled", settled_trace_quat_xyzw=clocking[:2], final_quat_xyzw=clocking[-1])
    assert retained_group("group_000", outcome, resolver)
    changed_axis = (Rotation.from_euler("z", 20, degrees=True) * q).as_quat().tolist()
    changed = SimpleNamespace(status="settled", settled_trace_quat_xyzw=[clocking[0], changed_axis], final_quat_xyzw=clocking[-1])
    assert not retained_group("group_000", changed, resolver)


def test_overlapping_group_acceptance_is_explicitly_ambiguous(tmp_path):
    mesh = trimesh.creation.cylinder(radius=9, height=30, sections=96)
    q = along_belt()
    members = observations([("a", Rotation.from_euler("z", 20, degrees=True) * q),
                            ("b", Rotation.from_euler("z", 36, degrees=True) * q)])
    path = tmp_path / "ambiguous_axis.stl"
    mesh.export(path)
    analysis = analyze_groups(path, members, copy.deepcopy(RECOGNITION))
    direct = ObservedPoseResolver(path, data={"poses": members, "recognition": RECOGNITION})
    mapping = {member: f"group_{i:03d}" for i, group in enumerate(analysis["groups"]) for member in group}
    resolver = grouped_resolver(direct, mapping, analysis)
    query = (Rotation.from_euler("z", 28, degrees=True) * q
             * Rotation.from_euler("z", 70, degrees=True)).as_quat().tolist()
    assert resolver.resolve(query).status == "ambiguous"


def test_known_macro_feature_remains_in_its_family_when_neighbourhoods_overlap(tmp_path):
    from dashas_drop_sim.observed import ObservedPoseResolver
    from dashas_drop_sim.rounded_grouping import grouped_resolver
    mesh = trimesh.creation.cylinder(radius=9, height=30, sections=96)
    path = tmp_path / "known_macro_feature.stl"
    mesh.export(path)
    q = along_belt()
    members = observations([(key, Rotation.from_euler("z", angle, degrees=True) * q)
                            for key, angle in (("first", 20), ("middle", 28), ("last", 36))])
    result = analyze_groups(path, members, RECOGNITION)
    mapping = {key: f"group_{i}" for i, group in enumerate(result["groups"]) for key in group}
    direct = ObservedPoseResolver(path, data={"poses": members, "recognition": RECOGNITION})
    resolver = grouped_resolver(direct, mapping, result)
    for angle in (28, 28.1):
        query = Rotation.from_euler("z", angle, degrees=True) * q * Rotation.from_euler("z", 77, degrees=True)
        match = resolver.resolve(query.as_quat())
        assert match.status == "matched" and match.pose_id == mapping["middle"]


def test_unmodelled_oval_curvature_is_not_declared_clocking_equivalent(tmp_path):
    mesh = trimesh.creation.cylinder(radius=10, height=30, sections=128)
    mesh.apply_scale([1.5, 1., 1.])
    q = along_belt()
    members = observations([("long_side", q), ("wide_side", q * Rotation.from_euler("z", 90, degrees=True))])
    result = analyze(tmp_path, mesh, members, "rounded_but_not_circular.stl")
    assert result["model"] == "observed-seated-geodesic-basins-v1"
    assert partitions(result) == {frozenset(("long_side",)), frozenset(("wide_side",))}
