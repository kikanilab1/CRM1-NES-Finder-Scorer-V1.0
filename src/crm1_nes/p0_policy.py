"""RC1.4 narrow P0 classification correction (no detection/scoring changes).

Apply after the original classifier, before per-model class consensus. The
original source remains directly runnable for historical reproduction.
"""
import math
import re
from . import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as engine

P0_DISTANCE_CUTOFF_A = 1.5
SCHEMA = '2.7.6-rc1.4-p0.1'
VERSION = '3.0.0-rc1.4-manuscript-p0.1'
CORE_CLASS = re.compile(r'^(?:1[a-d]|2|4)(?:-R)?(?:_Ex)?$')
_original = engine.classify_candidate_from_scoring


def supplemental_p0(occupancy, cls, orientation):
    """Return P0 distance only for a valid core class with canonical off-register P0.

    P0 and P1 must be present; all five assigned pockets are required. The
    distance belongs to the scorer-assigned P0 residue, not an alternative
    physical occupant. Missing/nonfinite measurements never imply weak P0.
    """
    if orientation not in {'forward','reverse'} or not CORE_CLASS.fullmatch(str(cls)):
        return None
    if set(occupancy) != set(engine.ALL_POCKETS):
        return None
    p0, p1 = occupancy['P0'], occupancy['P1']
    if p0['aa'] not in {'I','L','V','F','M'}:
        return None
    # Match the existing absolute intervening-residue spacing convention.
    delta = int(p1['residue_number']) - int(p0['residue_number'])
    if abs(delta) == 3:
        return None
    try:
        distance = float(p0['distance_A'])
    except (KeyError, TypeError, ValueError):
        return None
    return distance if math.isfinite(distance) and distance >= 0 else None


def apply_p0_policy(result):
    """Only demote a formerly defined core class when P0 is tightly centered."""
    distance = supplemental_p0(result.get('classification_occupancy', {}),
                               result.get('NES_Class'), result.get('Classification_Orientation'))
    if distance is None or distance >= P0_DISTANCE_CUTOFF_A:
        return result
    corrected = dict(result)
    corrected['NES_Class'] = 'undefined-R' if result['Classification_Orientation'] == 'reverse' else 'undefined'
    corrected['Extended_Reason'] = ''
    return corrected


def classify_candidate_from_scoring(group, anchors_in_window, pocket_centers, structural_orientation, nes_sequence):
    result = apply_p0_policy(_original(group, anchors_in_window, pocket_centers, structural_orientation, nes_sequence))
    # Extended_Reason is reserved for actual extended classes; this is reporting only.
    if result.get('Extended_Reason') and not str(result.get('NES_Class', '')).endswith('_Ex'):
        result = dict(result)
        result['Extended_Reason'] = ''
    return result


def is_supplemental_display_p0(candidate):
    """Light blue only when the displayed P0 is the same weak assigned anchor."""
    occ = candidate.get('classification_occupancy', {})
    d = supplemental_p0(occ, candidate.get('NES_Class'), candidate.get('Classification_Orientation'))
    if d is None or d < P0_DISTANCE_CUTOFF_A:
        return False
    physical = candidate.get('physical_occupancy', {}).get('P0')
    assigned = occ['P0']
    return bool(physical and physical.get('aa') == assigned['aa']
                and physical.get('residue_number') == assigned['residue_number'])
