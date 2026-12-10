"""Geometry-derived support families, with axial clocking quotiented out.

All dimensions/tolerances come from one geometry policy. Source orientations,
fine recognition symmetry and collision meshes are never modified here.
"""
from __future__ import annotations

from copy import deepcopy
import math

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.spatial.transform import Rotation

from .physics import _chute_rotation
from .pose_matching import PoseMatch, _quat

MODEL_VERSION = "geometry-rounded-support-families-v2"
PREVIOUS_MODEL_VERSION = "geometry-rounded-support-families-v1"
SUPPORTED_MODELS = (PREVIOUS_MODEL_VERSION, MODEL_VERSION)
AXIS_TOLERANCE_DEG = 10.
SUPPORT_NORMAL_TOLERANCE_DEG = 5.
FEATURE_ANGLE_TOLERANCE_DEG = 10.
EXACT_FEATURE_EPSILON_DEG = 1e-5


def _angle(first, second, *, unsigned=False):
    dot = float(np.clip(np.dot(first, second), -1., 1.))
    return math.degrees(math.acos(abs(dot) if unsigned else dot))


def orientation_features(quaternion, geometry):
    """Canonical contact features for a query, including unseen roll phases."""
    rotation = Rotation.from_quat(_quat(quaternion)).as_matrix()
    axis = np.asarray(geometry['axis_part'], dtype=float)
    normals = np.asarray(geometry.get('broad_support_normals_part', []), dtype=float).reshape(-1, 3)
    ids = geometry.get('broad_support_feature_ids', list(range(len(normals))))
    supports = []
    limit = math.cos(math.radians(SUPPORT_NORMAL_TOLERANCE_DEG))
    for name, normal in (('wall', [0., -1., 0.]), ('belt', [0., 0., -1.])):
        part_normal = rotation.T @ normal
        end = float(part_normal @ axis)
        if abs(end) >= limit - 1e-12:
            signature = 'end:equivalent' if not geometry['directed_axis'] else ('end:+' if end > 0 else 'end:-')
            supports.append(dict(surface=name, kind='end', signature=signature, normal_part=part_normal.tolist()))
            continue
        dots = normals @ part_normal
        if len(dots) and float(dots.max()) >= limit - 1e-12:
            candidates = np.flatnonzero(dots >= limit - 1e-12)
            best = int(candidates[np.argmax(dots[candidates])])
            signature = 'flat:' + str(ids[best])
            supports.append(dict(surface=name, kind='flat', signature=signature,
                                 feature_id=ids[best], normal_part=part_normal.tolist()))
        else:
            supports.append(dict(surface=name, kind='rounded', signature='rounded', normal_part=part_normal.tolist()))
    # Retain the measured mass-offset direction as evidence and for v1 replay.
    # V2 classifies coarse contact supports, so this axial clocking marker does
    # not split a support family even when it affects physical balance.
    residual = np.asarray(geometry.get('internal_mass_offset_part_mm', [0., 0., 0.]), dtype=float)
    residual = residual - axis * float(residual @ axis)
    significant = float(np.linalg.norm(residual)) > float(geometry['feature_scale_mm'])
    marker = (rotation @ (residual / np.linalg.norm(residual))).tolist() if significant else None
    return dict(axis_chute=(rotation @ axis).tolist(),
                support_signature=[s['signature'] for s in supports], supports=supports,
                internal_feature_direction_chute=marker)


def feature_distance(first, second, geometry, *, model=MODEL_VERSION):
    """Compare axis/support families, preserving the v1 clocking metric."""
    if model not in SUPPORTED_MODELS:
        raise ValueError('Unknown rounded grouping model: ' + str(model))
    if first['support_signature'] != second['support_signature']:
        return math.inf
    distance = _angle(first['axis_chute'], second['axis_chute'], unsigned=not geometry['directed_axis'])
    a, b = first.get('internal_feature_direction_chute'), second.get('internal_feature_direction_chute')
    if model == PREVIOUS_MODEL_VERSION and a is not None and b is not None:
        distance = max(distance, _angle(a, b) * AXIS_TOLERANCE_DEG / FEATURE_ANGLE_TOLERANCE_DEG)
    return distance


def analyze_round_groups(mesh_path, members, descriptor, *, geometry, alpha_deg=45,
                         beta_deg=0, barrier_mm=.5, max_angle_deg=60, step_deg=.1,
                         model=MODEL_VERSION):
    """Complete-link axis/support families without a full-quaternion guard.

    Oblique states use the same pairwise axis metric as aligned states. A
    360-degree roll does not split a family, while a chain of small tilts
    cannot join endpoints outside the common angular tolerance.
    """
    import hashlib
    from pathlib import Path
    if model not in SUPPORTED_MODELS:
        raise ValueError('Unknown rounded grouping model: ' + str(model))
    ordered = sorted(members, key=lambda item: str(item['id']))
    keys = [str(m['id']) for m in ordered]
    if len(set(keys)) != len(keys):
        raise ValueError('Expected unique source pose IDs')
    features = {str(m['id']): orientation_features(m['quaternion_xyzw'], geometry) for m in ordered}
    count = len(keys)
    distances = np.zeros((count, count))
    for i, a in enumerate(keys):
        for j in range(i + 1, count):
            distance = feature_distance(features[a], features[keys[j]], geometry, model=model)
            distances[i, j] = distances[j, i] = distance if math.isfinite(distance) else 181.
    if count > 1:
        labels = fcluster(linkage(squareform(distances), method='complete'),
                          t=AXIS_TOLERANCE_DEG + 1e-9, criterion='distance')
    else:
        labels = np.ones(count, dtype=int)
    groups = sorted([sorted(keys[i] for i in range(count) if labels[i] == label)
                     for label in sorted(set(labels))], key=tuple)
    spreads = [max((float(distances[keys.index(a), keys.index(b)]) for a in group for b in group), default=0.)
               for group in groups]
    vertices = np.asarray(geometry['coarse_vertices_part'], dtype=float)
    gravity = _chute_rotation(alpha_deg, beta_deg).inv().apply([0., 0., -9.81])
    heights = {}
    for member in ordered:
        points = vertices @ Rotation.from_quat(member['quaternion_xyzw']).as_matrix().T
        heights[str(member['id'])] = float((gravity[1] * points[:, 1].min() + gravity[2] * points[:, 2].min()) / np.linalg.norm(gravity))
    result = dict(model=model, geometry=deepcopy(geometry), groups=groups, review=[], paths=[],
                mesh_sha256=hashlib.sha256(Path(mesh_path).read_bytes()).hexdigest(),
                contact_evidence=features, group_axis_feature_spread_deg=spreads,
                observed_heights_mm=heights, axis_part=list(geometry['axis_part']),
                axis_tolerance_deg=AXIS_TOLERANCE_DEG, support_normal_tolerance_deg=SUPPORT_NORMAL_TOLERANCE_DEG,
                feature_angle_tolerance_deg=FEATURE_ANGLE_TOLERANCE_DEG,
                ambiguity_margin_deg=float(descriptor.get('ambiguity_margin_deg', 1.)),
                resolver_policy='exact macro-feature match, then complete-link candidates and nearest-feature ambiguity margin',
                barrier_mm=barrier_mm, max_angle_deg=max_angle_deg, sampling_step_deg=step_deg,
                angle_limit_scope='pairwise axis and significant support features; axial clocking excluded',
                energy_barrier_applied=False, recognition_changed=False,
                interpretation='Geometry-derived support equivalence, not a proof of zero energy barrier or exact rotational symmetry.')
    if model == MODEL_VERSION:
        result.update(internal_mass_offset_direction_applied=False,
                      axial_clocking_policy='ignored within the same axis and flat/end support family',
                      angle_limit_scope='pairwise axis and distinct flat/end supports; axial clocking excluded')
    return result


class RoundGroupResolver:
    """Recognize a saved rounded group without requiring sampled clock angles."""
    def __init__(self, analysis, mapping):
        if analysis['model'] not in SUPPORTED_MODELS:
            raise ValueError('Expected geometry-derived rounded grouping evidence')
        self.model = analysis['model']
        self.geometry = deepcopy(analysis['geometry'])
        self.features = deepcopy(analysis['contact_evidence'])
        self.ambiguity_margin_deg = float(analysis.get('ambiguity_margin_deg', 1.))
        self.groups = {}
        for members in analysis['groups']:
            owners = {str(mapping[key]) for key in members}
            if len(owners) != 1:
                raise ValueError('A saved round family must map to exactly one group')
            self.groups[next(iter(owners))] = list(members)
        self.known_pose_ids = tuple(sorted(self.groups))

    def resolve(self, quaternion):
        features = orientation_features(quaternion, self.geometry)
        candidates, closest = [], math.inf
        for key, members in self.groups.items():
            distances = [feature_distance(features, self.features[member], self.geometry, model=self.model)
                         for member in members]
            farthest, nearest = max(distances, default=math.inf), min(distances, default=math.inf)
            closest = min(closest, nearest)
            if farthest <= AXIS_TOLERANCE_DEG + 1e-9:
                candidates.append((key, nearest))
        candidates.sort(key=lambda item: (item[1], item[0]))
        # This compares geometry features, never full quaternions. Thus a new
        # clock angle of a concentric shaft is an exact match too. Recorded
        # source states don't become ambiguous merely because tolerance
        # neighbourhoods of two complete-link families overlap.
        exact = [item for item in candidates if item[1] <= EXACT_FEATURE_EPSILON_DEG]
        if len(exact) == 1:
            return PoseMatch('matched', exact[0][0], exact[0][1])
        if len(exact) > 1:
            return PoseMatch('ambiguous', None, exact[0][1])
        if candidates:
            if len(candidates) == 1 or candidates[1][1] - candidates[0][1] > self.ambiguity_margin_deg + 1e-9:
                return PoseMatch('matched', candidates[0][0], candidates[0][1])
            return PoseMatch('ambiguous', None, candidates[0][1])
        return PoseMatch('unmatched', None, closest if math.isfinite(closest) else None)


def grouped_resolver(direct, mapping, analysis):
    """Use the identical geometric rule for rounded assessment trace samples."""
    if analysis.get('model') in SUPPORTED_MODELS:
        return RoundGroupResolver(analysis, mapping)
    return direct.grouped(mapping)
