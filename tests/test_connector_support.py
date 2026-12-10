"""Connector reuses round-workpiece support families without changing recognition."""
import copy
import hashlib
import json

import numpy as np
import pytest
from scipy.spatial.transform import Rotation
import trimesh

from dashas_drop_sim.catalog import catalog_models
from dashas_drop_sim.contact_families import (
    AXIS_TOLERANCE_DEG, SUPPORT_NORMAL_TOLERANCE_DEG, CONTACT_MODEL_VERSION,
    CONTACT_MESHES, LARGE_FEATURE_MESHES, PROFILES, large_feature_identity,
)
from dashas_drop_sim.grouping import analyze_groups as _analyze_groups


def analyze_groups(*args, **kwargs):
    """Reproduce the explicitly historical grouping fixtures."""
    return _analyze_groups(*args, model="legacy", **kwargs)
from dashas_drop_sim.observed import ObservedPoseResolver


@pytest.fixture
def connector(tmp_path, monkeypatch):
    mesh = tmp_path / 'Connector.stl'
    trimesh.creation.cylinder(radius=9, height=60, sections=24).export(mesh)
    checksum = hashlib.sha256(mesh.read_bytes()).hexdigest()
    monkeypatch.setitem(LARGE_FEATURE_MESHES, 'Connector', checksum)
    monkeypatch.setitem(CONTACT_MESHES, 'Connector', checksum)
    return mesh


def member(key, rotation):
    return {'id': key, 'quaternion_xyzw': rotation.as_quat().tolist()}


def recognition(mesh):
    return ObservedPoseResolver(mesh, data={'poses': []}).recognition_descriptor()


def test_registered_profile_reuses_kk4a_without_aliasing():
    assert PROFILES['Connector'] == PROFILES['Kk4a']
    assert PROFILES['Connector'] is not PROFILES['Kk4a']
    assert AXIS_TOLERANCE_DEG == 10 and SUPPORT_NORMAL_TOLERANCE_DEG == 5
    assert LARGE_FEATURE_MESHES == {'Connector': '0a4bba6c00c079bf0a87cfde5c9eafcb5d69de9ecb8f4e3e0eb0c9a579122f84'}


def test_every_benchmark_mesh_stays_outside_large_feature_registration():
    models = catalog_models(benchmark_only=True)
    assert len(models) == 39
    assert all(large_feature_identity(mesh) is None for mesh in models.values())


def test_bundled_connector_matches_its_recorded_legacy_identity():
    mesh = catalog_models()['Connector']
    assert hashlib.sha256(mesh.read_bytes()).hexdigest() == LARGE_FEATURE_MESHES['Connector']
    assert large_feature_identity(mesh) == 'Connector'


def test_clocking_is_ignored_but_opposite_ends_stay_separate(connector):
    axis_x = Rotation.from_euler('y', 90, degrees=True)
    members = [member('forward_' + str(a), axis_x * Rotation.from_euler('z', a, degrees=True))
               for a in (0, 40, 130, 270)]
    members.append(member('backward', axis_x * Rotation.from_euler('x', 180, degrees=True)))
    descriptor = recognition(connector)
    before = copy.deepcopy(descriptor)
    result = analyze_groups(connector, members, descriptor)
    assert {'forward_' + str(a) for a in (0, 40, 130, 270)} in [set(g) for g in result['groups']]
    assert ['backward'] in result['groups']
    assert len(result['groups']) == 2
    assert descriptor == before and descriptor['symmetry_symbol'] == 'C1'
    assert result['model'] == CONTACT_MODEL_VERSION
    assert result['support_family_equivalence']['shared_profile'] == 'Kk4a'
    assert not result['support_family_equivalence']['recognition_changed']
    assert not result['energy_barrier_applied']


def test_axis_guard_matches_kk4a_and_keeps_oblique_for_review(connector):
    axis_x = Rotation.from_euler('y', 90, degrees=True)
    members = [member('base', axis_x),
               member('inside', Rotation.from_euler('z', 9, degrees=True) * axis_x),
               member('outside', Rotation.from_euler('z', 11, degrees=True) * axis_x)]
    result = analyze_groups(connector, members, recognition(connector))
    assert ['base', 'inside'] in result['groups']
    assert ['outside'] in result['groups']
    assert result['review'][0]['reason'] == 'axis_outside_contact_family'
    assert result['axis_tolerance_deg'] == 10
    assert result['support_normal_tolerance_deg'] == 5


def test_end_on_belt_azimuth_merges_with_directed_ends(connector):
    members = [member('up0', Rotation.identity()), member('up90', Rotation.from_euler('z', 90, degrees=True)),
               member('down', Rotation.from_euler('x', 180, degrees=True))]
    result = analyze_groups(connector, members, recognition(connector))
    assert ['up0', 'up90'] in result['groups'] and ['down'] in result['groups']


def test_registration_uses_bytes_and_survives_rename(connector, tmp_path):
    renamed = tmp_path / 'copied_component.stl'
    renamed.write_bytes(connector.read_bytes())
    assert large_feature_identity(renamed) == 'Connector'
    trimesh.creation.box(extents=(10, 10, 10)).export(connector)
    assert large_feature_identity(connector) is None
    result = analyze_groups(connector, [member('a', Rotation.identity())], recognition(connector))
    assert result['model'] == 'observed-seated-geodesic-basins-v1'


def test_grouping_is_input_order_invariant_and_preserves_source_data(connector):
    axis_x = Rotation.from_euler('y', 90, degrees=True)
    members = [member('a', axis_x), member('b', axis_x * Rotation.from_euler('z', 130, degrees=True))]
    before = json.dumps(members, sort_keys=True)
    descriptor = recognition(connector)
    assert analyze_groups(connector, members, descriptor) == analyze_groups(connector, list(reversed(members)), descriptor)
    assert json.dumps(members, sort_keys=True) == before
