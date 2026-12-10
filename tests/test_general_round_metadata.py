"""Selected-model provenance and explicit archive/uncertainty behavior."""
from dataclasses import replace
from types import SimpleNamespace

import pytest
from scipy.spatial.transform import Rotation
import trimesh

from dashas_drop_sim.config import RunConfig
from dashas_drop_sim.geometry import prepare_part
from dashas_drop_sim.grouped_run import retained_group
from dashas_drop_sim.grouping import analyze_groups
from dashas_drop_sim.observed import ObservedPoseResolver
from dashas_drop_sim.pose_matching import PoseMatch
from dashas_drop_sim.rounded_grouping import MODEL_VERSION, PREVIOUS_MODEL_VERSION
from dashas_drop_sim.runner import build_manifest


@pytest.mark.parametrize('rounded', [True, False])
def test_manifest_records_selected_geometry_model_without_changing_recognition(tmp_path, rounded):
    mesh = trimesh.creation.cylinder(radius=9, height=30, sections=64) if rounded else trimesh.creation.box(extents=(18, 18, 30))
    path = tmp_path / 'unseen.stl'
    mesh.export(path)
    config = RunConfig(mesh_path=path, output_dir=tmp_path / 'results')
    part = prepare_part(path, tmp_path / 'cache', config.density_g_cm3)
    resolver = ObservedPoseResolver(path, data={'poses': []})
    before = resolver.recognition_descriptor()
    manifest = build_manifest(config, part, resolver)
    assert manifest['grouping_model'] == (MODEL_VERSION if rounded else 'observed-seated-geodesic-basins-v1')
    assert manifest['recognition'] == before
    assert build_manifest(replace(config, group_poses=False), part, resolver)['grouping_model'] is None


def test_explicit_generic_model_can_reproduce_archived_round_mesh_grouping(tmp_path):
    path = tmp_path / 'archived.stl'
    trimesh.creation.cylinder(radius=9, height=30, sections=64).export(path)
    q = Rotation.from_euler('y', 90, degrees=True)
    members = [{'id': str(a), 'quaternion_xyzw': (q * Rotation.from_euler('z', a, degrees=True)).as_quat().tolist()}
               for a in (0, 90)]
    recognition = ObservedPoseResolver(path, data={'poses': []}).recognition_descriptor()
    current = analyze_groups(path, members, recognition)
    archived = analyze_groups(path, members, recognition, model='observed-seated-geodesic-basins-v1')
    assert len(current['groups']) == 1 and current['model'] == MODEL_VERSION
    assert len(archived['groups']) == 2 and archived['model'] == 'observed-seated-geodesic-basins-v1'


def test_retention_records_classification_uncertainty_separately_from_physical_status():
    outcome = SimpleNamespace(status='settled', settled_trace_quat_xyzw=(), final_quat_xyzw=[0, 0, 0, 1])
    resolver = SimpleNamespace(resolve=lambda quat: PoseMatch('ambiguous', None, 3.))
    details = {}
    assert not retained_group('group_0', outcome, resolver, details=details)
    assert outcome.status == 'settled' and details['classification'] == 'ambiguous'
    details.clear()
    outcome.status = 'unsettled'
    assert not retained_group('group_0', outcome, resolver, details=details)
    assert details['classification'] == 'not_settled'


@pytest.mark.parametrize("model", [MODEL_VERSION, PREVIOUS_MODEL_VERSION])
def test_physical_query_reports_geometric_match_not_unobserved_quaternion_match(tmp_path, model):
    from dashas_drop_sim.physical_allocation import allocate_physical_poses
    path = tmp_path / "physical_round_query.stl"
    trimesh.creation.cylinder(radius=9, height=30, sections=64).export(path)
    q = Rotation.from_euler("y", 90, degrees=True)
    members = [{"id": "source", "quaternion_xyzw": q.as_quat().tolist()}]
    recognition = ObservedPoseResolver(path, data={"poses": []}).recognition_descriptor()
    analysis = analyze_groups(path, members, recognition, model=model)
    reference = {"physical_pose_label": 2,
                 "quaternion_xyzw": (q * Rotation.from_euler("z", 123, degrees=True)).as_quat().tolist()}
    result = allocate_physical_poses(path, members, [{"group_id": 7, "members": ["source"]}],
                                     recognition, [reference], geometry_analysis=analysis)
    row = result["allocations"][0]
    assert row["status"] == "assigned" and row["group_id"] == 7
    assert row["method"] == "rounded_support_family"
    assert row["recognition_distance_deg"] is None and row["geometry_distance_deg"] < 1e-4
    assert row["grouping_model"] == model


@pytest.mark.parametrize("model", [MODEL_VERSION, PREVIOUS_MODEL_VERSION])
def test_explicit_rounded_model_requires_rounded_geometry(tmp_path, model):
    path = tmp_path / "polygon.stl"
    trimesh.creation.box(extents=(18, 18, 30)).export(path)
    with pytest.raises(ValueError, match="does not match this geometry"):
        analyze_groups(path, [], {}, model=model)
