#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""Unified structural scoring of CRM1* and native hCRM1 AlphaFold 3 cargo models.

NES_CRM1_AIO v3.0.0-rc1
========================

This single program consolidates the CRM1* (6CIT) and native
human CRM1 (3GJX-derived) pipelines.  It preserves scoring schema and
classification schema while sharing one candidate-detection, scoring,
classification, stability, consensus, plotting, and Excel-output engine.

Scaffold selection
------------------
Each AF3 CIF is classified independently.  The primary study-design rule is four
protein chains for CRM1* (Ran/RanBP1/CRM1/cargo) and three for native hCRM1
(Ran/CRM1/cargo).  Expected CRM1 chain placement and CRM1 reference-sequence
identity verify the call.  Atypical or conflicting inputs are reported as
ambiguous rather than silently assigned; --scaffold can be used for an explicit
override.  Mixed 6CIT and hCRM1 models may therefore be analyzed in one run.

Reference geometry
------------------
CRM1* pocket geometry is derived from the bound NS2 peptide in PDB 6CIT.  Native
hCRM1 pocket geometry is independently derived from the two CRM1-Snurportin1
complexes in PDB 3GJX.  Reference CRM1 sequences are aligned to each unrenumbered
AF3 receptor and the H11-H12 groove is locally superposed before cargo analysis.

Scoring and classification
--------------------------
The frozen manuscript scoring scale is unchanged: an 18-point structural base
score plus up to five reproducibility points across AF3 diffusion samples, for a
23-point theoretical consensus maximum.  The fields Exposure_Score and HBond_*
retain legacy names for workbook compatibility: Exposure_Score is pLDDT-derived,
and HBond_* records distance-based donor/acceptor polar-contact support rather
than a full angular hydrogen-bond calculation.

Outputs
-------
A mixed batch produces scaffold-separated PerModel, Consensus, pocket-map,
reference-pocket, and reference-polar-contact worksheets, plus Cross_Scaffold
and Run_Log worksheets.  Groove maps and pocket schematics are generated for
every model with a selected candidate and are separated into 6CIT and hCRM1
plot directories.

Typical mixed batch::

    python NES_CRM1_AIO_v3_0_RC1.py --root-folder AF3_models \
        --reference-6cit 6CIT.cif --reference-3gjx 3GJX.cif

If 6CIT.cif and 3GJX.cif are placed beside the script, the explicit reference
arguments may be omitted.  When --root-folder is omitted, a folder chooser is
used where available.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import multiprocessing as mp
import os
import re
import time
import traceback
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.Data.IUPACData import protein_letters_3to1
from Bio.PDB import MMCIF2Dict, MMCIFParser
from Bio.PDB.Polypeptide import is_aa
from Bio.SeqUtils import seq1


# -----------------------------------------------------------------------------
# Release metadata
# -----------------------------------------------------------------------------

PROGRAM_NAME = "NES_CRM1_AIO"
__version__ = "3.0.0-rc1.4-manuscript"
SCORING_SCHEMA_VERSION = "2.6"
CLASSIFICATION_SCHEMA_VERSION = "2.7.6-rc1.4"
REFERENCE_PDB_ID = "6CIT + 3GJX"

# The score limits below document the frozen manuscript-release scoring scale.
# They are validated at startup so future edits cannot silently change the
# advertised score range.
MAX_LENGTH_SCORE = 2
MAX_PLDDT_SCORE = 2
MAX_CONTACT_SCORE = 1
MAX_CONFIDENCE_SUPPORT_SCORE = 1  # exported under the legacy name Exposure_Score
MAX_POLAR_CONTACT_SCORE = 6       # exported under the legacy name HBond_Score
MAX_POCKET_SCORE = 5
MAX_STRUCTURE_SCORE = 1
THEORETICAL_BASE_SCORE_MAX = 18
MAX_REPRODUCIBILITY_SCORE = 5
THEORETICAL_CONSENSUS_SCORE_MAX = 23


# -----------------------------------------------------------------------------
# Scaffold geometry and analysis parameters
# -----------------------------------------------------------------------------

DEFAULT_CRM1_CHAIN = "C"
DEFAULT_EXCLUDE_CHAINS = ("A", "B", "C")
DEFAULT_REFERENCE_CRM1_CHAIN = "C"
DEFAULT_REFERENCE_PEPTIDE_CHAIN = "D"

REFERENCE_ANCHORS = {
    "P0": 79,  # V79
    "P1": 82,  # M82
    "P2": 86,  # F86
    "P3": 89,  # L89
    "P4": 91,  # I91
}
ALL_POCKETS = tuple(REFERENCE_ANCHORS.keys())
REFERENCE_NES_RANGE = (77, 93)

# These are 6CIT author/human-equivalent CRM1 numbers. They are never assumed
# to be target AF3 residue IDs; sequence alignment maps them into the target.
CRM1_ALIGNMENT_RANGE = (480, 600)
GROOVE_RANGE = (500, 590)
# Six homologous polar-contact positions shared with the hCRM1/3GJX scoring
# framework. Keys are 6CIT CRM1 author numbers; values are the human-equivalent
# hCRM1 labels used in output columns so both scaffold workbooks are directly
# comparable. The K560-equivalent position is N571 in 6CIT.
REFERENCE_SUPPORT_SITES = {
    540: "E529",
    548: "K537",
    571: "K560",
    575: "T564",
    579: "K568",
    586: "E575",
}
REFERENCE_SUPPORT_NUMBERS = tuple(REFERENCE_SUPPORT_SITES.keys())

# Native human CRM1 reference geometry (3GJX).  These values are used only
# while deriving the hCRM1 reference from the experimentally determined
# CRM1-Snurportin1-RanGTP complex.
HCRM1_REFERENCE_COMPLEXES = (("A", "B"), ("D", "E"))
HCRM1_REFERENCE_ANCHORS = {
    "P0": 1,   # M1
    "P1": 4,   # L4
    "P2": 8,   # L8
    "P3": 12,  # F12
    "P4": 14,  # V14
}
HCRM1_REFERENCE_NES_RANGE = (1, 16)


POCKET_LINING_CUTOFF = 5.0
REFERENCE_HBOND_CUTOFF = 4.0
POCKET_CUTOFF = 4.9
GROOVE_CUTOFF = 5.0
SUPPORT_CUTOFF = 4.0
CONTACT_CUTOFF = 5.2
HBOND_CUTOFF = 4.0

NES_HYDROPHOBICS = {"L", "I", "F", "M", "V"}
RELAXED_AT = {"A", "T"}
PHYSICAL_OCCUPANCY_CUTOFF = 4.9

# Integrated structure-aware NES classification (classification schema v2.7.3)
# Strict hydrophobic pocket calls come directly from the existing scoring engine.
# A/T can supplement an otherwise unoccupied classification pocket only when
# strongly seated within the already-selected local NES window.
AT_CLASSIFICATION_CUTOFF = 3.0
PHI = NES_HYDROPHOBICS
AT = RELAXED_AT
SCHEMES_P0_P4 = {
    "1a": (2, 3, 2, 1),
    "1b": (2, 2, 2, 1),
    "1c": (2, 3, 3, 1),
    "1d": (2, 2, 3, 1),
    "2":  (2, 1, 2, 1),
}
SCHEME_P0_P3 = {"3": (2, 3, 2)}
SCHEMES_P1_P4 = {
    "1a": (3, 2, 1),
    "1b": (2, 2, 1),
    "1c": (3, 3, 1),
    "1d": (2, 3, 1),
    "2":  (1, 2, 1),
}
CLASS5_SCHEMES = {
    "5a": (2, 3, 4),
    "5b": (3, 2, 4),
    "5c": (6, 3, 2),
    "5d": (5, 2, 1),
    "5e": (6, 2, 3),
    "5f": (4, 2, 1),
    "5g": (3, 6, 3),
}

# Required physical CRM1 pocket omitted in each Class 5 subclass.
CLASS5_SKIPPED_POCKET = {"5a": 3, "5b": 3, "5c": 1, "5d": 1,
                         "5e": 1, "5f": 1, "5g": 2}

ANCHOR_CLUSTER_GAP = 6
WINDOW_PAD = 3
NES_LEN_MIN, NES_LEN_MAX = 8, 25

REPRO_OVERLAP_FRAC = 0.80
REPRO_MIN_SHARED = 5

MIN_CORE_LEN = 5
PLDDT_HIGH = 70.0
PLDDT_MED = 50.0

HBOND_DONOR_NAMES = {
    "N", "NE", "NH1", "NH2", "ND1", "NE2", "NZ", "NE1",
    "OG", "OG1", "OH",
}
HBOND_ACCEPTOR_NAMES = {
    "O", "OD1", "OD2", "OE1", "OE2", "OG", "OG1", "OH",
    "ND1", "NE2",
}


def validate_release_configuration() -> None:
    """Validate frozen score-scale assumptions for the manuscript release.

    This check guards against future edits that change the number of scored
    pockets or polar-contact sites without also incrementing the scoring schema.
    It does not inspect model data and does not alter scoring behavior.
    """
    if len(REFERENCE_SUPPORT_SITES) != MAX_POLAR_CONTACT_SCORE:
        raise RuntimeError(
            "Polar-contact scoring configuration mismatch: "
            f"expected {MAX_POLAR_CONTACT_SCORE} sites but found "
            f"{len(REFERENCE_SUPPORT_SITES)}."
        )
    if len(ALL_POCKETS) != MAX_POCKET_SCORE:
        raise RuntimeError(
            "Pocket scoring configuration mismatch: "
            f"expected {MAX_POCKET_SCORE} pockets but found {len(ALL_POCKETS)}."
        )

    calculated_base_max = (
        MAX_LENGTH_SCORE
        + MAX_PLDDT_SCORE
        + MAX_CONTACT_SCORE
        + MAX_CONFIDENCE_SUPPORT_SCORE
        + MAX_POLAR_CONTACT_SCORE
        + MAX_POCKET_SCORE
        + MAX_STRUCTURE_SCORE
    )
    if calculated_base_max != THEORETICAL_BASE_SCORE_MAX:
        raise RuntimeError(
            "Scoring configuration mismatch: calculated theoretical base-score "
            f"maximum is {calculated_base_max}, but release metadata declares "
            f"{THEORETICAL_BASE_SCORE_MAX}. Increment the scoring schema and "
            "update the documentation before release."
        )
    if (
        THEORETICAL_BASE_SCORE_MAX + MAX_REPRODUCIBILITY_SCORE
        != THEORETICAL_CONSENSUS_SCORE_MAX
    ):
        raise RuntimeError(
            "Consensus scoring configuration mismatch: base-score and "
            "reproducibility maxima do not match the declared consensus maximum."
        )


# -----------------------------------------------------------------------------
# Basic structural utilities
# -----------------------------------------------------------------------------

def three_to_one_safe(resname: str) -> str:
    try:
        return protein_letters_3to1[resname.capitalize()]
    except KeyError:
        try:
            return seq1(resname, custom_map={"MSE": "M", "UNK": "X"})
        except Exception:
            return "X"


def residue_id_int(res) -> Optional[int]:
    try:
        hetflag, resseq, _icode = res.get_id()
        return int(resseq) if hetflag == " " else None
    except Exception:
        return None


def aa_residues(chain) -> List:
    if chain is None:
        return []
    return [r for r in chain.get_residues() if is_aa(r, standard=False) and "CA" in r]


def sequence_and_residues(chain) -> Tuple[str, List]:
    residues = aa_residues(chain)
    sequence = "".join(three_to_one_safe(r.get_resname().upper()) for r in residues)
    return sequence, residues


def sidechain_centroid(res) -> Optional[np.ndarray]:
    coords = []
    for atom in res.get_atoms():
        name = atom.get_name().upper()
        if atom.element.upper().startswith("H"):
            continue
        if name in ("N", "CA", "C", "O"):
            continue
        coords.append(atom.get_coord())
    if coords:
        return np.asarray(coords, dtype=float).mean(axis=0)
    if "CA" in res:
        return np.asarray(res["CA"].get_coord(), dtype=float)
    return None


def heavy_atoms(res, sidechain_only: bool = False) -> List:
    atoms = []
    for atom in res.get_atoms():
        if atom.element.upper().startswith("H"):
            continue
        if sidechain_only and atom.get_name().upper() in ("N", "CA", "C", "O"):
            continue
        atoms.append(atom)
    return atoms


def atom_distance(a, b) -> float:
    return float(np.linalg.norm(a.get_coord() - b.get_coord()))


def physical_occupancy_type(aa: str) -> str:
    aa = str(aa).upper()
    if aa in NES_HYDROPHOBICS:
        return "Strict hydrophobic Phi"
    if aa in RELAXED_AT:
        return "Relaxed A/T"
    return "Non-hydrophobic physical occupant"


def assign_physical_pocket_occupancy(
    residues: List,
    pocket_centers: Dict[str, np.ndarray],
    radius: float = PHYSICAL_OCCUPANCY_CUTOFF,
) -> Dict[str, Dict[str, Any]]:
    """Globally assign all-residue physical P0-P4 occupancy.

    The assignment maximizes the number of occupied pockets, then minimizes
    total side-chain-centroid distance, with one residue per pocket and one
    pocket per residue. Gly falls back to CA through sidechain_centroid().
    """
    options: Dict[str, List[Dict[str, Any]]] = {}
    for pocket in ALL_POCKETS:
        center = pocket_centers.get(pocket)
        pocket_options = []
        if center is not None:
            for residue in residues:
                rn = residue_id_int(residue)
                ctr = sidechain_centroid(residue)
                if rn is None or ctr is None:
                    continue
                distance = float(np.linalg.norm(ctr - center))
                if distance <= radius:
                    aa = three_to_one_safe(residue.get_resname()).upper()
                    # v2.7.3: Cys is not a valid NES pocket occupant for the
                    # physical groove map.  Do not let a nearby Cys fill an
                    # otherwise empty pocket merely to maximize occupancy.
                    if aa == "C":
                        continue
                    pocket_options.append({
                        "pocket": pocket,
                        "residue_number": int(rn),
                        "aa": aa,
                        "distance_A": distance,
                        "occupancy_type": physical_occupancy_type(aa),
                        "classification_eligible": aa in NES_HYDROPHOBICS,
                    })
        options[pocket] = sorted(
            pocket_options,
            key=lambda x: (x["distance_A"], x["residue_number"]),
        )

    best: Dict[str, Dict[str, Any]] = {}
    best_key = (-1, float("-inf"), float("-inf"))

    def recurse(
        index: int,
        used: set,
        chosen: Dict[str, Dict[str, Any]],
        total_distance: float,
    ) -> None:
        nonlocal best, best_key
        if index == len(ALL_POCKETS):
            key = (
                len(chosen),
                -total_distance,
                -sum(x["residue_number"] for x in chosen.values()) * 1e-9,
            )
            if key > best_key:
                best_key = key
                best = {k: dict(v) for k, v in chosen.items()}
            return
        pocket = ALL_POCKETS[index]
        recurse(index + 1, used, chosen, total_distance)
        for candidate in options[pocket]:
            rn = candidate["residue_number"]
            if rn in used:
                continue
            used.add(rn)
            chosen[pocket] = candidate
            recurse(index + 1, used, chosen, total_distance + candidate["distance_A"])
            chosen.pop(pocket, None)
            used.remove(rn)

    recurse(0, set(), {}, 0.0)
    return best


def structural_direction_from_occupancy(
    occupancy: Dict[str, Dict[str, Any]],
) -> Tuple[str, str, float]:
    ordered = [
        (i, occupancy[p]["residue_number"])
        for i, p in enumerate(ALL_POCKETS)
        if p in occupancy
    ]
    if len(ordered) < 2:
        return "unclear", "Insufficient physical pocket occupancy", 0.0
    residue_numbers = [rn for _idx, rn in ordered]
    increasing = all(b > a for a, b in zip(residue_numbers, residue_numbers[1:]))
    decreasing = all(b < a for a, b in zip(residue_numbers, residue_numbers[1:]))
    path = " -> ".join(
        f"{ALL_POCKETS[idx]}:{occupancy[ALL_POCKETS[idx]]['aa']}{rn}"
        for idx, rn in ordered
    )
    confidence = round(min(1.0, len(ordered) / 4.0), 3)
    if increasing:
        return "forward", f"Residue numbers increase with pocket number: {path}", confidence
    if decreasing:
        return "reverse", f"Residue numbers decrease with pocket number: {path}", confidence
    return "unclear", f"Physical pocket order is non-monotonic: {path}", 0.0


# -----------------------------------------------------------------------------
# Integrated NES classification from the scorer-selected local candidate
# -----------------------------------------------------------------------------

def _classification_occupancy_from_scoring(
    group: List,
    anchors_in_window: Dict[Any, Tuple[str, float, None]],
    pocket_centers: Dict[str, np.ndarray],
) -> Dict[str, Dict[str, Any]]:
    """Build one class-defining anchor per pocket from the scorer's own calls.

    1) Strict Phi residues use the existing scoring assignment (closest pocket,
       <= POCKET_CUTOFF) and are never reassigned to a different pocket.
    2) If a pocket is still empty, A/T may supplement it only within the same
       local candidate window and only at <= 3.0 A.
    3) A/T may not create an adjacent-pocket zero-gap conflict (residue numbers
       differing by <=1) with another class-defining anchor.
    """
    occ: Dict[str, Dict[str, Any]] = {}

    # Strict Phi: preserve the scorer's own closest-pocket call exactly.
    by_pocket: Dict[str, List[Tuple[float, int, str, Any]]] = defaultdict(list)
    for residue, data in anchors_in_window.items():
        pocket, distance, _ = data
        aa = three_to_one_safe(residue.get_resname()).upper()
        rn = residue_id_int(residue)
        if aa in PHI and rn is not None:
            by_pocket[pocket].append((float(distance), int(rn), aa, residue))
    for pocket, values in by_pocket.items():
        distance, rn, aa, _residue = min(values, key=lambda x: (x[0], x[1]))
        occ[pocket] = {
            "pocket": pocket,
            "residue_number": rn,
            "aa": aa,
            "distance_A": distance,
            "classification_source": "Scorer strict Phi",
        }

    # A/T supplementation is only for pockets not already occupied by scorer Phi.
    empty = [p for p in ALL_POCKETS if p not in occ]
    at_options: Dict[str, List[Dict[str, Any]]] = {p: [] for p in empty}
    strict_rn_by_idx = {
        ALL_POCKETS.index(p): int(v["residue_number"]) for p, v in occ.items()
    }
    for pocket in empty:
        pidx = ALL_POCKETS.index(pocket)
        center = pocket_centers[pocket]
        for residue in group:
            aa = three_to_one_safe(residue.get_resname()).upper()
            rn = residue_id_int(residue)
            ctr = sidechain_centroid(residue)
            if aa not in AT or rn is None or ctr is None:
                continue
            distance = float(np.linalg.norm(ctr - center))
            if distance > AT_CLASSIFICATION_CUTOFF:
                continue
            # Do not let A/T create a Pn-P(n+1) zero-gap/adjacent-residue conflict.
            conflict = False
            for neighbor_idx in (pidx - 1, pidx + 1):
                if (
                    neighbor_idx in strict_rn_by_idx
                    and abs(int(rn) - strict_rn_by_idx[neighbor_idx]) <= 1
                ):
                    conflict = True
                    break
            if conflict:
                continue
            at_options[pocket].append({
                "pocket": pocket,
                "residue_number": int(rn),
                "aa": aa,
                "distance_A": distance,
                "classification_source": f"A/T supplement <= {AT_CLASSIFICATION_CUTOFF:.1f} A",
            })
        at_options[pocket].sort(key=lambda x: (x["distance_A"], x["residue_number"]))

    # Globally choose A/T supplements: maximize filled empty pockets, then minimize distance.
    best: Dict[str, Dict[str, Any]] = {}
    best_key = (-1, float("-inf"))
    empty_order = list(empty)
    used = {int(v["residue_number"]) for v in occ.values()}

    def valid_with_chosen(
        pocket: str,
        cand: Dict[str, Any],
        chosen: Dict[str, Dict[str, Any]],
    ) -> bool:
        pidx = ALL_POCKETS.index(pocket)
        rn = int(cand["residue_number"])
        combined = dict(occ)
        combined.update(chosen)
        for neighbor_idx in (pidx - 1, pidx + 1):
            if 0 <= neighbor_idx < len(ALL_POCKETS):
                neighbor = ALL_POCKETS[neighbor_idx]
                if (
                    neighbor in combined
                    and abs(rn - int(combined[neighbor]["residue_number"])) <= 1
                ):
                    return False
        return True

    def recurse(i: int, chosen: Dict[str, Dict[str, Any]], used_rn: set, total_d: float) -> None:
        nonlocal best, best_key
        if i == len(empty_order):
            key = (len(chosen), -total_d)
            if key > best_key:
                best_key = key
                best = {k: dict(v) for k, v in chosen.items()}
            return
        pocket = empty_order[i]
        recurse(i + 1, chosen, used_rn, total_d)
        for cand in at_options[pocket]:
            rn = int(cand["residue_number"])
            if rn in used_rn or not valid_with_chosen(pocket, cand, chosen):
                continue
            used_rn.add(rn)
            chosen[pocket] = cand
            recurse(i + 1, chosen, used_rn, total_d + float(cand["distance_A"]))
            chosen.pop(pocket, None)
            used_rn.remove(rn)

    recurse(0, {}, set(used), 0.0)
    occ.update(best)
    return occ


def _classification_seats(occupancy: Dict[str, Dict[str, Any]]) -> List[Tuple[int, int, str]]:
    return [
        (i, int(occupancy[p]["residue_number"]), str(occupancy[p]["aa"]).upper())
        for i, p in enumerate(ALL_POCKETS) if p in occupancy
    ]


def _orient_classification_seats(
    seats_physical: List[Tuple[int, int, str]],
    orientation: str,
) -> List[Tuple[int, int, str]]:
    if orientation == "forward":
        return list(seats_physical)
    return sorted([(4-k, rn, aa) for k, rn, aa in seats_physical], key=lambda x: x[0])


def _seqpos_and_gaps(
    seats: List[Tuple[int, int, str]],
    start_res: int,
) -> Tuple[List[int], List[int]]:
    rnums = [int(rn) for _k, rn, _aa in seats]
    idxs = [rn - int(start_res) for rn in rnums]
    gaps = [abs(rnums[i+1] - rnums[i]) - 1 for i in range(len(rnums)-1)]
    return idxs, gaps


def _phi12_ok(anchors: List[str]) -> bool:
    a1 = anchors[1] if len(anchors) > 1 else "X"
    a2 = anchors[2] if len(anchors) > 2 else "X"
    return ((a1 in PHI or a1 in AT) and (a2 in PHI or a2 in AT) and not (a1 in AT and a2 in AT))


def _tail_status_p0p4(anchors: List[str]) -> Tuple[bool, bool]:
    a3 = anchors[3] if len(anchors) > 3 else "X"
    a4 = anchors[4] if len(anchors) > 4 else "X"
    strict = a3 in PHI and a4 in PHI
    like = (a3 in PHI or a3 in AT) and (a4 in PHI or a4 in AT) and (a3 in AT or a4 in AT)
    return strict, like


def _tail_status_p1p4(anchors: List[str]) -> Tuple[bool, bool]:
    a3 = anchors[2] if len(anchors) > 2 else "X"
    a4 = anchors[3] if len(anchors) > 3 else "X"
    strict = a3 in PHI and a4 in PHI
    like = (a3 in PHI or a3 in AT) and (a4 in PHI or a4 in AT) and (a3 in AT or a4 in AT)
    return strict, like


def _classify_from_register(
    seq: str,
    seats_oriented: List[Tuple[int, int, str]],
    gaps_oriented: List[int],
    idxs_oriented: List[int],
    orientation: str,
) -> Tuple[str, str]:
    """RC1.4: exact physical registers and unified Classes 1–4 chemistry.

    P0 is supplemental for Classes 1, 2, 4 in either direction. Class 3
    requires P0–P3. Class 5 branch is retained byte-for-byte from RC1.3.
    The classification result does not filter or change NES scoring.
    """
    def label(base: str, extended: bool = False) -> str:
        if base == "undefined":
            return "undefined-R" if orientation == "reverse" else "undefined"
        out = base + ("-R" if orientation == "reverse" else "")
        return out + ("_Ex" if extended else "")

    pockets = tuple(f"P{k}" for k, _rn, _aa in seats_oriented)
    anchors = [aa for _k, _rn, aa in seats_oriented]
    gaps_oriented = tuple(int(g) for g in gaps_oriented)
    spacing_gaps = gaps_oriented if orientation == "forward" else tuple(reversed(gaps_oriented))

    def exact(ref) -> bool:
        return spacing_gaps == tuple(int(x) for x in ref)

    def spacer_has_pw(i: int, j: int) -> bool:
        lo, hi = sorted((int(i), int(j)))
        seg = seq[lo+1:hi].upper()
        return "P" in seg or "W" in seg

    # Convert orientation-relative seat numbers back to fixed physical CRM1
    # pockets. All classification-only geometry/chemistry uses these identities.
    physical = {k if orientation == "forward" else 4-k: (aa, idx)
                for (k, _rn, aa), idx in zip(seats_oriented, idxs_oriented)}
    occupied = set(physical)

    def gap(p, q):
        return abs(physical[p][1] - physical[q][1]) - 1

    def chemistry(base):
        core = sorted(occupied & {1, 2, 3, 4})
        if any(physical[p][0] not in PHI | AT for p in core):
            return label("undefined"), "Nonpermitted anchor chemistry across physical P1-P4"
        if sum(physical[p][0] in AT for p in core) > 1:
            return label("undefined"), "More than one A/T across physical P1-P4"
        reasons = []
        tail = sorted(occupied & {3, 4})
        tail_at = [p for p in tail if physical[p][0] in AT]
        if tail_at:
            if orientation == "reverse":
                if 0 not in physical or physical[0][0] not in {"L", "I", "F", "M"}:
                    return label("undefined"), "Reverse tail A/T requires compensatory LIFM at physical P0"
                # Preserve the previously agreed in-register compensation.
                if gap(0, 1) != 2:
                    return label("undefined"), "Reverse tail A/T requires in-register compensatory P0 (gap 2)"
                reasons.append("Compensatory LIFM at physical P0")
            reasons.append("A/T at physical " + ",".join(f"P{p}" for p in tail_at))
        elif orientation == "reverse" and len(tail) == 2 and not any(
                physical[p][0] in {"L", "F", "M"} for p in tail):
            return label("undefined"), "Canonical reverse P3/P4 pair requires at least one LFM"
        # Published sequence rubric excludes P/W in physical P2–P3 and
        # P3–P4, except that Class 4 needs Pro in the P3–P4 turn.
        for p, q in ((2, 3), (3, 4)):
            if base == "4" and (p, q) == (3, 4):
                continue
            if p in physical and q in physical and spacer_has_pw(physical[p][1], physical[q][1]):
                reasons.append(f"Pro/Trp in restricted physical P{p}-P{q} spacer")
        if base == "4":
            lo, hi = sorted((physical[3][1], physical[4][1]))
            if "P" not in seq[lo+1:hi].upper():
                reasons.append("Class-4 P3-P4 Pro requirement relaxed")
        return label(base, bool(reasons)), "; ".join(reasons)

    # Exact P1–P4 core; P0 may be absent, in register, or supplemental at
    # another spacing. Both orientations use the same physical core.
    if occupied in ({1, 2, 3, 4}, {0, 1, 2, 3, 4}):
        core_gaps = tuple(gap(p, p+1) for p in (1, 2, 3))
        for key, ref in SCHEMES_P1_P4.items():
            if core_gaps == tuple(ref):
                return chemistry(key)
        if core_gaps == (3, 2, 3):
            return chemistry("4")

    # A Class-3 register leaves the narrow-end P4 empty in both directions.
    if occupied == {0, 1, 2, 3} and exact(SCHEME_P0_P3["3"]):
        return chemistry("3")

    # ------------------------------------------------------------------
    # Class 5: exact physical spacing and subclass-specific physical skip.
    # Reverse N-to-C gaps are the reverse of the forward reference.
    # The physical pocket identity is invariant under orientation reversal.
    # ------------------------------------------------------------------
    if len(anchors) == 4 and pockets and pockets[0] == "P0" and pockets[-1] == "P4" \
       and sum(1 for p in pockets if p in {"P1","P2","P3"}) == 2:
        physical_pnums = {k if orientation == "forward" else 4-k
                          for k, _rn, _aa in seats_oriented}
        skipped_physical = (set(range(5)) - physical_pnums).pop()
        matched = next((key for key, ref in CLASS5_SCHEMES.items()
                        if exact(ref) and skipped_physical == CLASS5_SKIPPED_POCKET[key]), None)

        if matched is not None:
            reasons = []
            extended = False

            at_positions = [f"P{k if orientation == 'forward' else 4-k}"
                            for k, _rn, aa in seats_oriented if aa in AT]
            if at_positions:
                extended = True
                reasons.append("A/T anchor in Class 5 at " + ",".join(at_positions))

            # Identify the skipped internal pocket from oriented topology.
            pnums = [int(p[1:]) for p in pockets]
            for i in range(len(pnums)-1):
                if pnums[i+1] - pnums[i] == 2 and len(idxs_oriented) > i+1:
                    skipped = f"P{skipped_physical}"
                    left, right = (pnums[i], pnums[i+1]) if orientation == "forward" else (4-pnums[i], 4-pnums[i+1])
                    if spacer_has_pw(idxs_oriented[i], idxs_oriented[i+1]):
                        extended = True
                        reasons.append(
                            f"Pro/Trp in Class-5 P{left}-P{right} "
                            f"skip spacer ({skipped} skipped)"
                        )
                    break

            return label(matched, extended), "; ".join(reasons)

    return label("undefined"), ""

def classify_candidate_from_scoring(
    group: List,
    anchors_in_window: Dict[Any, Tuple[str, float, None]],
    pocket_centers: Dict[str, np.ndarray],
    structural_orientation: str,
    nes_sequence: str,
) -> Dict[str, Any]:
    """Classify one already-selected scorer candidate without re-detecting its NES."""
    occ = _classification_occupancy_from_scoring(group, anchors_in_window, pocket_centers)
    seats_phys = _classification_seats(occ)
    orientation = (
        structural_orientation
        if structural_orientation in {"forward", "reverse"}
        else "unclear"
    )
    if orientation == "unclear":
        inferred, _reason, _conf = structural_direction_from_occupancy(occ)
        orientation = inferred
    if orientation not in {"forward","reverse"} or len(seats_phys) < 3:
        return {
            "NES_Class": "undefined" if orientation != "reverse" else "undefined-R",
            "Extended_Reason": "Insufficient coherent class-defining pocket register",
            "Classification_Pocket_Engagement": " | ".join(
                f"{p}:{occ[p]['aa']}{occ[p]['residue_number']}"
                for p in ALL_POCKETS
                if p in occ
            ),
            "Classification_Spacing_Physical": "",
            "Classification_Spacing_Oriented": "",
            "Classification_Orientation": orientation,
            "classification_occupancy": occ,
        }
    seats_or = _orient_classification_seats(seats_phys, orientation)
    start_res = min(residue_id_int(r) for r in group if residue_id_int(r) is not None)
    idxs_or, gaps_or = _seqpos_and_gaps(seats_or, start_res)
    _idxs_phys, gaps_phys = _seqpos_and_gaps(seats_phys, start_res)
    cls, reason = _classify_from_register(nes_sequence, seats_or, gaps_or, idxs_or, orientation)
    return {
        "NES_Class": cls,
        "Extended_Reason": reason,
        "Classification_Pocket_Engagement": " | ".join(
            f"{p}:{occ[p]['aa']}{occ[p]['residue_number']}"
            for p in ALL_POCKETS
            if p in occ
        ),
        "Classification_Spacing_Physical": ",".join(map(str,gaps_phys)),
        "Classification_Spacing_Oriented": ",".join(map(str,gaps_or)),
        "Classification_Orientation": orientation,
        "classification_occupancy": occ,
    }

# -----------------------------------------------------------------------------
# Sequence-aware superposition
# -----------------------------------------------------------------------------

_ALIGNER = PairwiseAligner()
_ALIGNER.mode = "global"
_ALIGNER.match_score = 2.0
_ALIGNER.mismatch_score = -1.0
_ALIGNER.open_gap_score = -10.0
_ALIGNER.extend_gap_score = -0.5


def kabsch_row_vector(mobile: np.ndarray, reference: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Return R,t such that mobile @ R + t best matches reference."""
    mobile = np.asarray(mobile, dtype=float)
    reference = np.asarray(reference, dtype=float)
    if mobile.shape != reference.shape or len(mobile) < 3:
        raise ValueError("Kabsch fit requires >=3 matched coordinates with identical shape.")

    cm = mobile.mean(axis=0)
    cr = reference.mean(axis=0)
    x = mobile - cm
    y = reference - cr
    u, _s, vt = np.linalg.svd(x.T @ y)
    rotation = u @ vt
    if np.linalg.det(rotation) < 0:
        u[:, -1] *= -1
        rotation = u @ vt
    translation = cr - cm @ rotation
    return rotation, translation


def transform_coord(coord: np.ndarray, rotation: np.ndarray, translation: np.ndarray) -> np.ndarray:
    return np.asarray(coord, dtype=float) @ rotation + translation


# -----------------------------------------------------------------------------
# 6CIT reference geometry
# -----------------------------------------------------------------------------

@dataclass
class ReferenceGeometry:
    """Reference geometry for either CRM1* (6CIT) or native hCRM1 (3GJX)."""

    scaffold: str
    source: str
    crm1_reference_chain: str
    peptide_reference_chain: str
    crm1_sequence: str
    crm1_residue_numbers: List[int]
    crm1_ca_coordinates: List[List[float]]
    pocket_centers: Dict[str, List[float]]
    pocket_lining_residues: Dict[str, List[int]]
    pocket_lining_labels: Dict[str, List[str]]
    support_sites: Dict[int, str]
    support_contact_details: List[Dict[str, Any]]
    anchor_labels: Dict[str, str]
    reference_nes_range: Tuple[int, int]
    author_to_polymer_position: Dict[int, int] = field(default_factory=dict)
    copy_agreement_A: Dict[str, float] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        pockets = {}
        for p in ALL_POCKETS:
            item = {
                "anchor": self.anchor_labels[p],
                "center": self.pocket_centers[p],
                "residue_numbers": self.pocket_lining_residues[p],
                "residues": self.pocket_lining_labels[p],
            }
            if p in self.copy_agreement_A:
                item["copy_center_agreement_A"] = self.copy_agreement_A[p]
            pockets[p] = item
        return {
            "software": PROGRAM_NAME,
            "software_version": __version__,
            "scaffold": self.scaffold,
            "source": self.source,
            "crm1_reference_chain": self.crm1_reference_chain,
            "peptide_reference_chain": self.peptide_reference_chain,
            "crm1_alignment_range": list(CRM1_ALIGNMENT_RANGE),
            "groove_range": list(GROOVE_RANGE),
            "reference_nes_range": list(self.reference_nes_range),
            "anchors_peptide_NtoC": [self.anchor_labels[p] for p in ALL_POCKETS],
            "pockets": pockets,
            "support_sites": {str(k): v for k, v in self.support_sites.items()},
            "support_contact_details": self.support_contact_details,
            "author_to_polymer_position": {str(k): v for k, v in self.author_to_polymer_position.items()},
        }

def _residue_by_number(chain, number: int):
    return next((r for r in chain.get_residues() if residue_id_int(r) == number), None)


def _author_to_label_seq_map(reference_cif: str, author_chain: str) -> Dict[int, int]:
    """Read the RCSB auth_seq_id -> label_seq_id mapping for one chain."""
    try:
        cif = MMCIF2Dict.MMCIF2Dict(reference_cif)
        auth_chains = cif.get("_atom_site.auth_asym_id", [])
        auth_seq = cif.get("_atom_site.auth_seq_id", [])
        label_seq = cif.get("_atom_site.label_seq_id", [])
        groups = cif.get("_atom_site.group_PDB", ["ATOM"] * len(auth_chains))
        mapping: Dict[int, int] = {}
        for group, chain_id, auth_value, label_value in zip(
            groups, auth_chains, auth_seq, label_seq
        ):
            if str(group).upper() != "ATOM" or str(chain_id) != str(author_chain):
                continue
            try:
                a = int(float(str(auth_value)))
                l = int(float(str(label_value)))
            except Exception:
                continue
            mapping.setdefault(a, l)
        return mapping
    except Exception:
        return {}


def _pocket_liners(crm1_chain, anchor_res, cutoff: float) -> Dict[int, str]:
    anchor_atoms = heavy_atoms(anchor_res, sidechain_only=True)
    result: Dict[int, str] = {}
    for residue in aa_residues(crm1_chain):
        residue_atoms = heavy_atoms(residue, sidechain_only=True)
        if not residue_atoms:
            continue
        best = min(
            (atom_distance(a, b) for a in anchor_atoms for b in residue_atoms),
            default=999.0,
        )
        if best <= cutoff:
            number = residue_id_int(residue)
            if number is not None:
                result[number] = residue.get_resname().upper()
    return result


def _polar_contact_records(
    crm1_chain, peptide_chain, nes_range: Tuple[int, int], cutoff: float
) -> List[Dict[str, Any]]:
    records: List[Dict[str, Any]] = []
    peptide_residues = [
        r for r in aa_residues(peptide_chain)
        if residue_id_int(r) is not None
        and nes_range[0] <= residue_id_int(r) <= nes_range[1]
    ]
    for support_number in REFERENCE_SUPPORT_NUMBERS:
        crm_res = _residue_by_number(crm1_chain, support_number)
        if crm_res is None:
            continue
        found = False
        for peptide_res in peptide_residues:
            for a in heavy_atoms(crm_res):
                for b in heavy_atoms(peptide_res):
                    a_name = a.get_name().upper()
                    b_name = b.get_name().upper()
                    polar = (
                        (a_name in HBOND_DONOR_NAMES and b_name in HBOND_ACCEPTOR_NAMES)
                        or (b_name in HBOND_DONOR_NAMES and a_name in HBOND_ACCEPTOR_NAMES)
                    )
                    if not polar:
                        continue
                    distance = atom_distance(a, b)
                    if distance <= cutoff:
                        found = True
                        records.append({
                            "crm1_residue": support_number,
                            "crm1_resname": crm_res.get_resname().upper(),
                            "crm1_atom": a_name,
                            "cargo_residue": residue_id_int(peptide_res),
                            "cargo_resname": peptide_res.get_resname().upper(),
                            "cargo_atom": b_name,
                            "distance_A": round(distance, 3),
                        })
        if not found:
            records.append({
                "crm1_residue": support_number,
                "crm1_resname": crm_res.get_resname().upper(),
                "crm1_atom": None,
                "cargo_residue": None,
                "cargo_resname": None,
                "cargo_atom": None,
                "distance_A": None,
                "note": (
                    "Homologous CRM1 scoring position retained for cross-scaffold "
                    "scoring; the bound 6CIT NS2 peptide does not form a reference "
                    "polar contact within cutoff at this site."
                ),
            })
    return records


def derive_6cit_reference(
    reference_cif: str,
    reference_crm1_chain: str = DEFAULT_REFERENCE_CRM1_CHAIN,
    reference_peptide_chain: str = DEFAULT_REFERENCE_PEPTIDE_CHAIN,
) -> ReferenceGeometry:
    """Derive reference pocket geometry and polar-contact sites from 6CIT."""
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("6CIT_reference", reference_cif)
    model = next(structure.get_models(), None)
    if model is None:
        raise ValueError("The 6CIT reference contains no structural model.")
    if reference_crm1_chain not in model:
        raise ValueError(
            f"6CIT reference is missing CRM1 chain {reference_crm1_chain!r}."
        )
    if reference_peptide_chain not in model:
        raise ValueError(
            f"6CIT reference is missing NS2 chain {reference_peptide_chain!r}."
        )

    crm1_chain = model[reference_crm1_chain]
    peptide_chain = model[reference_peptide_chain]
    author_to_polymer = _author_to_label_seq_map(reference_cif, reference_crm1_chain)

    pocket_centers: Dict[str, List[float]] = {}
    pocket_liners: Dict[str, List[int]] = {}
    pocket_labels: Dict[str, List[str]] = {}
    anchor_labels: Dict[str, str] = {}

    for pocket, anchor_number in REFERENCE_ANCHORS.items():
        anchor = _residue_by_number(peptide_chain, anchor_number)
        if anchor is None:
            raise ValueError(
                f"Missing 6CIT NS2 anchor residue {anchor_number} for {pocket}."
            )
        center = sidechain_centroid(anchor)
        if center is None:
            raise ValueError(f"Cannot calculate side-chain center for {pocket}.")
        liners = _pocket_liners(crm1_chain, anchor, POCKET_LINING_CUTOFF)
        if not liners:
            raise ValueError(f"No 6CIT CRM1 pocket liners found for {pocket}.")
        pocket_centers[pocket] = [round(float(x), 6) for x in center]
        pocket_liners[pocket] = sorted(liners)
        pocket_labels[pocket] = [
            f"{n}-{liners[n]}" for n in sorted(liners)
        ]
        anchor_labels[pocket] = (
            f"{anchor_number}{three_to_one_safe(anchor.get_resname())}"
        )

    support_sites: Dict[int, str] = {}
    for number, human_label in REFERENCE_SUPPORT_SITES.items():
        residue = _residue_by_number(crm1_chain, number)
        if residue is None:
            raise ValueError(
                f"6CIT reference CRM1 chain {reference_crm1_chain} is missing "
                f"required homologous support residue {number} ({human_label}-equivalent)."
            )
        # Use human-equivalent labels in output so 6CIT and hCRM1 produce
        # identical HBond_to_* column names. The actual 6CIT residue/number is
        # retained in the reference JSON and support mapping audit.
        support_sites[number] = human_label

    crm1_seq, crm1_residues = sequence_and_residues(crm1_chain)
    residue_numbers = [residue_id_int(r) for r in crm1_residues]
    ca_coords = [[float(x) for x in r["CA"].get_coord()] for r in crm1_residues]

    return ReferenceGeometry(
        scaffold="6CIT",
        source=os.path.basename(reference_cif),
        crm1_reference_chain=reference_crm1_chain,
        peptide_reference_chain=reference_peptide_chain,
        crm1_sequence=crm1_seq,
        crm1_residue_numbers=residue_numbers,
        crm1_ca_coordinates=ca_coords,
        pocket_centers=pocket_centers,
        pocket_lining_residues=pocket_liners,
        pocket_lining_labels=pocket_labels,
        support_sites=support_sites,
        support_contact_details=_polar_contact_records(
            crm1_chain, peptide_chain, REFERENCE_NES_RANGE, REFERENCE_HBOND_CUTOFF
        ),
        anchor_labels=anchor_labels,
        reference_nes_range=REFERENCE_NES_RANGE,
        author_to_polymer_position=author_to_polymer,
    )



def sequence_residue_pairs(reference_chain, target_chain) -> Tuple[List[Tuple], float]:
    ref_seq, ref_res = sequence_and_residues(reference_chain)
    tar_seq, tar_res = sequence_and_residues(target_chain)
    if not ref_seq or not tar_seq:
        return [], 0.0

    alignment = _ALIGNER.align(ref_seq, tar_seq)[0]
    pairs = []
    for (rs, re), (ts, te) in zip(alignment.aligned[0], alignment.aligned[1]):
        for i, j in zip(range(rs, re), range(ts, te)):
            pairs.append((ref_res[i], tar_res[j]))

    if not pairs:
        return [], 0.0
    identity = sum(
        three_to_one_safe(a.get_resname().upper()) == three_to_one_safe(b.get_resname().upper())
        for a, b in pairs
    ) / len(pairs)
    return pairs, identity

def _polar_contact_records_hcrm1(crm1_chain, cargo_chain, nes_range: Tuple[int, int], cutoff: float) -> List[Dict[str, Any]]:
    records = []
    for crm_res in aa_residues(crm1_chain):
        crm_num = residue_id_int(crm_res)
        for cargo_res in aa_residues(cargo_chain):
            cargo_num = residue_id_int(cargo_res)
            if cargo_num is None or not (nes_range[0] <= cargo_num <= nes_range[1]):
                continue
            for a in heavy_atoms(crm_res):
                for b in heavy_atoms(cargo_res):
                    a_name = a.get_name().upper()
                    b_name = b.get_name().upper()
                    polar = (
                        (a_name in HBOND_DONOR_NAMES and b_name in HBOND_ACCEPTOR_NAMES)
                        or (b_name in HBOND_DONOR_NAMES and a_name in HBOND_ACCEPTOR_NAMES)
                    )
                    if not polar:
                        continue
                    distance = atom_distance(a, b)
                    if distance <= cutoff:
                        records.append({
                            "crm1_residue": crm_num,
                            "crm1_resname": crm_res.get_resname().upper(),
                            "crm1_atom": a_name,
                            "cargo_residue": cargo_num,
                            "cargo_resname": cargo_res.get_resname().upper(),
                            "cargo_atom": b_name,
                            "distance_A": round(distance, 3),
                        })
    return records

def derive_3gjx_reference(reference_cif: str) -> ReferenceGeometry:
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("3GJX_reference", reference_cif)
    model = next(structure.get_models())

    for crm_id, cargo_id in HCRM1_REFERENCE_COMPLEXES:
        if crm_id not in model or cargo_id not in model:
            raise ValueError(f"3GJX reference is missing required chains {crm_id}/{cargo_id}.")

    crm1_a, cargo_a = model[HCRM1_REFERENCE_COMPLEXES[0][0]], model[HCRM1_REFERENCE_COMPLEXES[0][1]]
    crm1_b, cargo_b = model[HCRM1_REFERENCE_COMPLEXES[1][0]], model[HCRM1_REFERENCE_COMPLEXES[1][1]]

    # Align the second crystallographic copy onto the first using the CRM1 groove.
    copy_pairs, _ = sequence_residue_pairs(crm1_a, crm1_b)
    fit_pairs = [
        (a, b) for a, b in copy_pairs
        if CRM1_ALIGNMENT_RANGE[0] <= residue_id_int(a) <= CRM1_ALIGNMENT_RANGE[1]
    ]
    if len(fit_pairs) < 20:
        raise ValueError("Insufficient matched CRM1 groove residues between 3GJX copies.")
    r_copy, t_copy = kabsch_row_vector(
        np.array([b["CA"].get_coord() for a, b in fit_pairs]),
        np.array([a["CA"].get_coord() for a, b in fit_pairs]),
    )

    pocket_centers: Dict[str, List[float]] = {}
    pocket_liners: Dict[str, List[int]] = {}
    pocket_labels: Dict[str, List[str]] = {}
    anchor_labels: Dict[str, str] = {}
    agreement: Dict[str, float] = {}

    for pocket, anchor_number in HCRM1_REFERENCE_ANCHORS.items():
        anchor_a = _residue_by_number(cargo_a, anchor_number)
        anchor_b = _residue_by_number(cargo_b, anchor_number)
        if anchor_a is None or anchor_b is None:
            raise ValueError(f"Missing Snurportin1 anchor residue {anchor_number} for {pocket}.")

        center_a = sidechain_centroid(anchor_a)
        center_b_raw = sidechain_centroid(anchor_b)
        if center_a is None or center_b_raw is None:
            raise ValueError(f"Cannot calculate side-chain center for {pocket}.")
        center_b = transform_coord(center_b_raw, r_copy, t_copy)
        center = (center_a + center_b) / 2.0

        liners_a = _pocket_liners(crm1_a, anchor_a, POCKET_LINING_CUTOFF)
        liners_b = _pocket_liners(crm1_b, anchor_b, POCKET_LINING_CUTOFF)
        common_numbers = sorted(set(liners_a) & set(liners_b))
        if not common_numbers:
            raise ValueError(f"No reproducible CRM1 pocket liners found for {pocket}.")

        pocket_centers[pocket] = [round(float(x), 6) for x in center]
        pocket_liners[pocket] = common_numbers
        pocket_labels[pocket] = [f"{n}-{liners_a[n]}" for n in common_numbers]
        anchor_labels[pocket] = f"{anchor_number}{three_to_one_safe(anchor_a.get_resname())}"
        agreement[pocket] = round(float(np.linalg.norm(center_a - center_b)), 4)

    polar_a = _polar_contact_records_hcrm1(crm1_a, cargo_a, HCRM1_REFERENCE_NES_RANGE, REFERENCE_HBOND_CUTOFF)
    polar_b = _polar_contact_records_hcrm1(crm1_b, cargo_b, HCRM1_REFERENCE_NES_RANGE, REFERENCE_HBOND_CUTOFF)
    common_support = sorted(
        {x["crm1_residue"] for x in polar_a} & {x["crm1_residue"] for x in polar_b}
    )
    support_sites = {}
    for number in common_support:
        residue = _residue_by_number(crm1_a, number)
        support_sites[number] = f"{three_to_one_safe(residue.get_resname())}{number}"

    # Keep a compact, de-duplicated set of reference polar contacts from both copies.
    detail_key = lambda x: (
        x["crm1_residue"], x["crm1_atom"], x["cargo_residue"], x["cargo_atom"]
    )
    a_map = {detail_key(x): x for x in polar_a}
    b_map = {detail_key(x): x for x in polar_b}
    details = []
    for key in sorted(set(a_map) & set(b_map)):
        record = dict(a_map[key])
        record["distance_copy1_A"] = a_map[key]["distance_A"]
        record["distance_copy2_A"] = b_map[key]["distance_A"]
        record["distance_A"] = round((a_map[key]["distance_A"] + b_map[key]["distance_A"]) / 2, 3)
        details.append(record)

    crm1_seq, crm1_residues = sequence_and_residues(crm1_a)
    residue_numbers = [residue_id_int(r) for r in crm1_residues]
    ca_coords = [[float(x) for x in r["CA"].get_coord()] for r in crm1_residues]

    return ReferenceGeometry(
        scaffold="hCRM1",
        source=os.path.basename(reference_cif),
        crm1_reference_chain=HCRM1_REFERENCE_COMPLEXES[0][0],
        peptide_reference_chain=HCRM1_REFERENCE_COMPLEXES[0][1],
        crm1_sequence=crm1_seq,
        crm1_residue_numbers=residue_numbers,
        crm1_ca_coordinates=ca_coords,
        pocket_centers=pocket_centers,
        pocket_lining_residues=pocket_liners,
        pocket_lining_labels=pocket_labels,
        support_sites=support_sites,
        support_contact_details=details,
        anchor_labels=anchor_labels,
        reference_nes_range=HCRM1_REFERENCE_NES_RANGE,
        copy_agreement_A=agreement,
    )

def save_reference_json(reference: ReferenceGeometry, output_path: str) -> None:
    with open(output_path, "w", encoding="utf-8") as handle:
        json.dump(reference.to_dict(), handle, indent=2)


def target_geometry(reference: ReferenceGeometry, target_crm1_chain) -> Dict[str, Any]:
    """Transform reference pocket centers into an unrenumbered target CRM1 frame."""
    target_sequence, target_residues = sequence_and_residues(target_crm1_chain)
    if not target_sequence:
        raise ValueError("Target CRM1 chain contains no amino-acid residues.")

    alignment = _ALIGNER.align(reference.crm1_sequence, target_sequence)[0]
    target_map: Dict[int, Any] = {}
    matched_total = 0
    matched_identity = 0
    for (rs, re), (ts, te) in zip(alignment.aligned[0], alignment.aligned[1]):
        for i, j in zip(range(rs, re), range(ts, te)):
            ref_number = reference.crm1_residue_numbers[i]
            if ref_number is not None:
                target_map[ref_number] = target_residues[j]
            matched_total += 1
            if reference.crm1_sequence[i] == target_sequence[j]:
                matched_identity += 1

    fit_ref = []
    fit_target = []
    for ref_number, ref_coord in zip(
        reference.crm1_residue_numbers, reference.crm1_ca_coordinates
    ):
        if ref_number is None or not (
            CRM1_ALIGNMENT_RANGE[0] <= ref_number <= CRM1_ALIGNMENT_RANGE[1]
        ):
            continue
        target_residue = target_map.get(ref_number)
        if target_residue is None or "CA" not in target_residue:
            continue
        fit_ref.append(ref_coord)
        fit_target.append(target_residue["CA"].get_coord())

    if len(fit_ref) < 20:
        raise ValueError(
            "Insufficient sequence-mapped CRM1 groove residues between reference and target model."
        )

    rotation, translation = kabsch_row_vector(
        np.asarray(fit_ref), np.asarray(fit_target)
    )
    centers = {
        p: transform_coord(np.asarray(reference.pocket_centers[p]), rotation, translation)
        for p in ALL_POCKETS
    }

    support_sites: Dict[int, str] = {}
    support_mapping_rows: List[Dict[str, Any]] = []
    for ref_number, label in reference.support_sites.items():
        target_residue = target_map.get(ref_number)
        if target_residue is None:
            continue
        target_number = residue_id_int(target_residue)
        if target_number is None:
            continue
        support_sites[target_number] = label
        support_mapping_rows.append({
            "Human_Equivalent_Site": label,
            "Reference_Residue_Number": ref_number,
            "Reference_Polymer_Position": reference.author_to_polymer_position.get(ref_number),
            "Target_Residue": f"{three_to_one_safe(target_residue.get_resname())}{target_number}",
            "Target_Number": target_number,
        })

    groove_residues = [
        residue for ref_number, residue in target_map.items()
        if GROOVE_RANGE[0] <= ref_number <= GROOVE_RANGE[1]
    ]
    groove_residues = sorted(
        groove_residues, key=lambda r: residue_id_int(r) or -10**9
    )
    lining_residues = {
        p: [target_map[n] for n in reference.pocket_lining_residues[p] if n in target_map]
        for p in ALL_POCKETS
    }

    transformed = np.asarray(fit_ref) @ rotation + translation
    fit_rmsd = float(
        np.sqrt(np.mean(np.sum((transformed - np.asarray(fit_target)) ** 2, axis=1)))
    )
    return {
        "centers": centers,
        "support_sites": support_sites,
        "support_mapping_rows": support_mapping_rows,
        "groove_residues": groove_residues,
        "lining_residues": lining_residues,
        "fit_rmsd_A": fit_rmsd,
        "matched_fit_residues": len(fit_ref),
        "sequence_identity": matched_identity / matched_total if matched_total else 0.0,
        "target_map": target_map,
    }


# -----------------------------------------------------------------------------
# Scoring
# -----------------------------------------------------------------------------

def range_and_seq(group: List) -> Tuple[str, str]:
    if not group:
        return "", ""
    residues = sorted(
        [r for r in group if residue_id_int(r) is not None],
        key=lambda r: residue_id_int(r),
    )
    if not residues:
        return "", ""
    nums = [residue_id_int(r) for r in residues]
    seq = "".join(three_to_one_safe(r.get_resname().upper()) for r in residues)
    return f"{min(nums)}-{max(nums)}", seq


def avg_plddt(residues: List) -> float:
    values = []
    for residue in residues:
        if "CA" in residue:
            try:
                values.append(float(residue["CA"].get_bfactor()))
            except Exception:
                pass
    return sum(values) / len(values) if values else 0.0


def contact_count_score(nes_group: List, groove_residues: List, cutoff: float) -> Tuple[int, int]:
    contacted_residues = 0
    atom_hits = 0
    for crm_res in groove_residues:
        hit_residue = False
        for cargo_res in nes_group:
            for a in heavy_atoms(cargo_res):
                for b in heavy_atoms(crm_res):
                    if atom_distance(a, b) <= cutoff:
                        atom_hits += 1
                        hit_residue = True
                # Do not break: retain total atom-pair count.
        if hit_residue:
            contacted_residues += 1
    return contacted_residues, atom_hits


def length_score(length: int) -> int:
    if length < MIN_CORE_LEN:
        return 0
    if length < NES_LEN_MIN:
        return 1
    return 2


def plddt_score(value: float) -> int:
    if value >= PLDDT_HIGH:
        return 2
    if value >= PLDDT_MED:
        return 1
    return 0


def exposure_score_from_plddt(value: float) -> int:
    """Return the legacy ``Exposure_Score`` confidence-support term.

    Historical compatibility note: this component is derived only from mean
    candidate pLDDT and does *not* estimate solvent exposure or accessible
    surface area. The output field name is retained so release v2.7.3 remains
    compatible with previously generated workbooks and downstream analyses.
    """
    return 1 if value >= PLDDT_MED else 0


def _collect_donors_acceptors(residues: List) -> Tuple[List, List]:
    donors, acceptors = [], []
    for residue in residues:
        for atom in heavy_atoms(residue):
            name = atom.get_name().upper()
            if name in HBOND_DONOR_NAMES:
                donors.append(atom)
            if name in HBOND_ACCEPTOR_NAMES:
                acceptors.append(atom)
    return donors, acceptors


def detect_hbond_flags(
    core_group: List,
    crm1_chain,
    support_sites: Dict[int, str],
) -> Dict[str, int]:
    """Return distance-based polar-contact flags for predefined CRM1 sites.

    ``HBond_*`` is legacy output nomenclature. A hit requires compatible
    donor/acceptor atom names within ``HBOND_CUTOFF``; angular geometry and
    explicit hydrogens are not evaluated.
    """
    flags = {label: 0 for label in support_sites.values()}
    if not core_group or crm1_chain is None:
        return flags

    cargo_donors, cargo_acceptors = _collect_donors_acceptors(core_group)
    for number, label in support_sites.items():
        crm_residue = _residue_by_number(crm1_chain, number)
        if crm_residue is None:
            continue
        crm_donors, crm_acceptors = _collect_donors_acceptors([crm_residue])
        hit = any(atom_distance(d, a) <= HBOND_CUTOFF for d in cargo_donors for a in crm_acceptors)
        if not hit:
            hit = any(
                atom_distance(d, a) <= HBOND_CUTOFF
                for d in crm_donors
                for a in cargo_acceptors
            )
        flags[label] = int(hit)
    return flags


def score_components(
    core_group: List,
    groove_residues: List,
    crm1_chain,
    support_sites: Dict[int, str],
    pocket_count: int,
) -> Dict[str, Any]:
    """Calculate the frozen v2.6 structural score for one candidate region.

    The base score combines candidate length (0-2), mean pLDDT (0-2), CRM1
    residue contact support (0-1), the legacy pLDDT-derived ``Exposure_Score``
    term (0-1), six polar-contact flags (0-6), pocket occupancy (0-5), and a
    structure-support term for >=3 pockets (0-1), for a theoretical maximum
    of 18.
    """
    if not core_group:
        return {}

    nums = [residue_id_int(r) for r in core_group if residue_id_int(r) is not None]
    start_pos, end_pos = min(nums), max(nums)
    length = end_pos - start_pos + 1
    mean_plddt = avg_plddt(core_group)
    crm_contacts, atom_contacts = contact_count_score(
        core_group, groove_residues, CONTACT_CUTOFF
    )
    hb_flags = detect_hbond_flags(core_group, crm1_chain, support_sites)

    s_length = length_score(length)
    s_plddt = plddt_score(mean_plddt)
    s_contact = int(crm_contacts >= 3)
    s_exposure = exposure_score_from_plddt(mean_plddt)
    s_hbond = sum(hb_flags.values())
    s_pocket = float(pocket_count)
    s_structure = int(pocket_count >= 3)
    base = (
        s_length
        + s_plddt
        + s_contact
        + s_exposure
        + s_hbond
        + s_pocket
        + s_structure
    )

    result = {
        "Start_Pos": start_pos,
        "End_Pos": end_pos,
        "Length": length,
        "Avg_pLDDT": round(mean_plddt, 2),
        "CRM1_Residue_Contacts": crm_contacts,
        "Atom_Atom_Contacts": atom_contacts,
        "Length_Score": s_length,
        "pLDDT_Score": s_plddt,
        "Contact_Score": s_contact,
        "Exposure_Score": s_exposure,
        "HBond_Score": s_hbond,
        "Pocket_Count": pocket_count,
        "Pocket_Score": s_pocket,
        "Structure_Score": s_structure,
        "Base_Score": float(base),
    }
    for label in support_sites.values():
        result[f"HBond_to_{label}"] = hb_flags.get(label, 0)
    return result


# -----------------------------------------------------------------------------
# Candidate detection
# -----------------------------------------------------------------------------

def _parse_chain_list(value: Optional[str]) -> Optional[List[str]]:
    if value is None:
        return None
    values = [item.strip() for item in str(value).split(",") if item.strip()]
    return values or None


def _available_protein_chain_ids(model) -> List[str]:
    return [chain.id for chain in model.get_chains() if aa_residues(chain)]


def _choose_scan_chains(
    model,
    crm1_chain_id: str,
    exclude_chains: Sequence[str],
    scan_chains: Optional[Sequence[str]],
) -> List[str]:
    available = _available_protein_chain_ids(model)
    if scan_chains:
        missing = [chain for chain in scan_chains if chain not in available]
        if missing:
            raise ValueError(
                f"Requested scan chain(s) not found: {', '.join(missing)}. "
                f"Available protein chains: {', '.join(available)}"
            )
        return [chain for chain in scan_chains if chain != crm1_chain_id]
    excluded = set(exclude_chains) | {crm1_chain_id}
    return [chain for chain in available if chain not in excluded]


def _analyze_one_contributing_chain(
    cargo_chain,
    chain_id: str,
    pocket_centers: Dict[str, np.ndarray],
    groove_residues: List,
    crm1_chain,
    support_sites: Dict[int, str],
    pocket_radius: float,
    groove_cutoff: float,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], Dict[str, Any]]:
    """Stable hCRM1 candidate logic applied independently to one protein chain."""
    cargo_residues = aa_residues(cargo_chain)
    by_position = {
        residue_id_int(r): r
        for r in cargo_residues
        if residue_id_int(r) is not None
    }
    positions = sorted(by_position)
    if not positions:
        return [], [], {}

    anchors: Dict[Any, Tuple[str, float, None]] = {}
    all_hydrophobe_distances: List[Dict[str, Any]] = []
    for residue in cargo_residues:
        one = three_to_one_safe(residue.get_resname().upper())
        if one not in NES_HYDROPHOBICS:
            continue
        center = sidechain_centroid(residue)
        if center is None:
            continue
        distances = {
            p: float(np.linalg.norm(center - pocket_centers[p]))
            for p in ALL_POCKETS
        }
        closest = min(distances, key=distances.get)
        all_hydrophobe_distances.append({
            "Contributor_Chain": chain_id,
            "Residue": f"{one}{residue_id_int(residue)}",
            "Residue_Number": residue_id_int(residue),
            "Closest_Pocket": closest,
            "Closest_Distance_A": round(distances[closest], 3),
            **{f"Distance_to_{p}_A": round(distances[p], 3) for p in ALL_POCKETS},
        })
        if distances[closest] <= pocket_radius:
            anchors[residue] = (closest, distances[closest], None)

    if not anchors:
        return [], all_hydrophobe_distances, {}

    anchor_residues = sorted(
        anchors, key=lambda r: residue_id_int(r) or -10**9
    )
    clusters = [[anchor_residues[0]]]
    for residue in anchor_residues[1:]:
        if (
            residue_id_int(residue)
            - residue_id_int(clusters[-1][-1])
            <= ANCHOR_CLUSTER_GAP
        ):
            clusters[-1].append(residue)
        else:
            clusters.append([residue])

    lo, hi = min(positions), max(positions)

    def has_groove_contact(cargo_residue) -> bool:
        for a in heavy_atoms(cargo_residue):
            for crm_residue in groove_residues:
                for b in heavy_atoms(crm_residue):
                    if atom_distance(a, b) <= groove_cutoff:
                        return True
        return False

    contact_cache = {
        pos: has_groove_contact(res) for pos, res in by_position.items()
    }

    def refine_window(start: int, end: int) -> Tuple[int, int, int]:
        s = max(lo, start)
        e = min(hi, end)
        while (
            (s - 1) in by_position
            and contact_cache[s - 1]
            and e - (s - 1) + 1 <= NES_LEN_MAX
        ):
            s -= 1
        while (
            (e + 1) in by_position
            and contact_cache[e + 1]
            and (e + 1) - s + 1 <= NES_LEN_MAX
        ):
            e += 1
        while e - s + 1 < NES_LEN_MIN and (s - 1) in by_position:
            s -= 1
        while e - s + 1 < NES_LEN_MIN and (e + 1) in by_position:
            e += 1
        count = sum(contact_cache.get(pos, False) for pos in range(s, e + 1))
        return s, e, int(count)

    candidates: List[Dict[str, Any]] = []
    for cluster_index, cluster in enumerate(clusters, start=1):
        cluster_positions = [residue_id_int(r) for r in cluster]
        s, e, groove_position_count = refine_window(
            min(cluster_positions) - WINDOW_PAD,
            max(cluster_positions) + WINDOW_PAD,
        )
        group = [by_position[pos] for pos in range(s, e + 1) if pos in by_position]

        pocket_hits: Dict[str, List[str]] = defaultdict(list)
        closest_records = []
        anchors_in_window = {}
        for residue in group:
            if residue not in anchors:
                continue
            pocket, distance, _ = anchors[residue]
            anchors_in_window[residue] = anchors[residue]
            token = (
                f"{three_to_one_safe(residue.get_resname())}"
                f"{residue_id_int(residue)}"
            )
            pocket_hits[pocket].append(token)
            closest_records.append(f"{pocket}:{token}@{distance:.2f}A")

        unique_pockets = set(pocket_hits)
        raw_geometry_score = (
            3.0 * len(unique_pockets)
            + 2.0 * len(anchors_in_window)
            + groove_position_count
            + 0.5 * max(0, len(group) - NES_LEN_MIN)
        )
        scoring = score_components(
            group,
            groove_residues,
            crm1_chain,
            support_sites,
            len(unique_pockets),
        )
        physical_occupancy = assign_physical_pocket_occupancy(
            group, pocket_centers, radius=pocket_radius
        )
        structural_direction, direction_reason, direction_confidence = (
            structural_direction_from_occupancy(physical_occupancy)
        )
        physical_string = " | ".join(
            f"{p}:{physical_occupancy[p]['aa']}"
            f"{physical_occupancy[p]['residue_number']}"
            for p in ALL_POCKETS if p in physical_occupancy
        )
        nonhydrophobic_string = " | ".join(
            f"{p}:{physical_occupancy[p]['aa']}"
            f"{physical_occupancy[p]['residue_number']}"
            for p in ALL_POCKETS
            if p in physical_occupancy
            and physical_occupancy[p]["occupancy_type"]
            == "Non-hydrophobic physical occupant"
        )
        relaxed_string = " | ".join(
            f"{p}:{physical_occupancy[p]['aa']}"
            f"{physical_occupancy[p]['residue_number']}"
            for p in ALL_POCKETS
            if p in physical_occupancy
            and physical_occupancy[p]["occupancy_type"] == "Relaxed A/T"
        )
        nes_range, nes_sequence = range_and_seq(group)
        classification = classify_candidate_from_scoring(
            group, anchors_in_window, pocket_centers, structural_direction, nes_sequence
        )
        pocket_string = " | ".join(
            f"{p}:{','.join(sorted(tokens, key=lambda x: int(re.sub('[^0-9-]', '', x))))}"
            for p, tokens in pocket_hits.items()
        )
        unoccupied = ", ".join(
            p for p in ALL_POCKETS if p not in unique_pockets
        )
        candidate = {
            "Candidate_ID": cluster_index,
            "Contributor_Chain": chain_id,
            "NES_Sequence": nes_sequence,
            "NES_Residue_Range": nes_range,
            "Pocket_Engagement": pocket_string,
            "Classification_Pocket_Engagement": classification["Classification_Pocket_Engagement"],
            "NES_Class": classification["NES_Class"],
            "Extended_Reason": classification["Extended_Reason"],
            "Classification_Spacing_Physical": classification["Classification_Spacing_Physical"],
            "Classification_Spacing_Oriented": classification["Classification_Spacing_Oriented"],
            "Classification_Orientation": classification["Classification_Orientation"],
            "Physical_Pocket_Occupancy": physical_string,
            "Physical_Pockets_Unoccupied": ", ".join(
                p for p in ALL_POCKETS if p not in physical_occupancy
            ),
            "Nonhydrophobic_Pocket_Occupancy": nonhydrophobic_string,
            "Relaxed_AT_Pocket_Occupancy": relaxed_string,
            "Structural_Orientation": structural_direction,
            "Structural_Orientation_Method": "Physical_Pocket_Order",
            "Structural_Orientation_Confidence": direction_confidence,
            "Structural_Orientation_Reason": direction_reason,
            "Pockets_Unoccupied": unoccupied,
            "ClosestPocketPerHydrophobe": "; ".join(sorted(closest_records)),
            "physical_occupancy": physical_occupancy,
            "classification_occupancy": classification["classification_occupancy"],
            "GrooveContactPositions": groove_position_count,
            "Geometry_Score": round(raw_geometry_score, 2),
            "anchors_in_window": anchors_in_window,
            "group": group,
            **scoring,
        }
        for p in ALL_POCKETS:
            item = physical_occupancy.get(p)
            candidate[f"{p}_Physical_Residue"] = (
                f"{item['aa']}{item['residue_number']}" if item else ""
            )
            candidate[f"{p}_Physical_AA"] = item["aa"] if item else ""
            candidate[f"{p}_Physical_Residue_Number"] = (
                item["residue_number"] if item else None
            )
            candidate[f"{p}_Physical_Distance_A"] = (
                round(item["distance_A"], 3) if item else None
            )
            candidate[f"{p}_Physical_Type"] = (
                item["occupancy_type"] if item else "Unoccupied"
            )
            candidate[f"{p}_Classification_Eligible"] = (
                bool(item["classification_eligible"]) if item else False
            )
        candidates.append(candidate)

    anchor_summary = {
        f"{three_to_one_safe(res.get_resname())}{residue_id_int(res)}": {
            "pocket": data[0],
            "distance_A": round(data[1], 3),
        }
        for res, data in anchors.items()
    }
    return candidates, all_hydrophobe_distances, anchor_summary


def _candidate_rank(candidate: Dict[str, Any]) -> Tuple[Any, ...]:
    return (
        candidate.get("Geometry_Score", 0),
        candidate.get("Pocket_Count", 0),
        candidate.get("Base_Score", 0),
        candidate.get("Length", 0),
    )


def analyze_model(
    cif_path: str,
    reference: ReferenceGeometry,
    crm1_chain_id: str = DEFAULT_CRM1_CHAIN,
    exclude_chains: Sequence[str] = DEFAULT_EXCLUDE_CHAINS,
    scan_chains: Optional[Sequence[str]] = None,
    pocket_radius: float = POCKET_CUTOFF,
    groove_cutoff: float = GROOVE_CUTOFF,
) -> Dict[str, Any]:
    """Analyze one AF3 CIF and return the ranked CRM1 groove-bound candidates."""
    parser = MMCIFParser(QUIET=True)
    sid = os.path.splitext(os.path.basename(cif_path))[0]
    structure = parser.get_structure(sid, cif_path)
    model = next(structure.get_models(), None)
    if model is None:
        raise ValueError(f"No structural model found in {cif_path}.")
    if crm1_chain_id not in model:
        raise ValueError(f"CRM1 chain {crm1_chain_id!r} not found in {cif_path}.")

    crm1_chain = model[crm1_chain_id]
    geometry = target_geometry(reference, crm1_chain)
    pocket_centers: Dict[str, np.ndarray] = geometry["centers"]
    support_sites: Dict[int, str] = geometry["support_sites"]
    groove_residues: List = geometry["groove_residues"]
    groove_by_number = {residue_id_int(r): r for r in groove_residues}

    selected_scan_chains = _choose_scan_chains(
        model, crm1_chain_id, exclude_chains, scan_chains
    )
    if not selected_scan_chains:
        raise ValueError(
            "No non-scaffold protein chains are available for NES scanning."
        )

    candidates: List[Dict[str, Any]] = []
    hydrophobe_rows: List[Dict[str, Any]] = []
    anchors_by_chain: Dict[str, Any] = {}
    for chain_id in selected_scan_chains:
        chain_candidates, chain_hydrophobes, anchor_summary = (
            _analyze_one_contributing_chain(
                model[chain_id],
                chain_id,
                pocket_centers,
                groove_residues,
                crm1_chain,
                support_sites,
                pocket_radius,
                groove_cutoff,
            )
        )
        candidates.extend(chain_candidates)
        hydrophobe_rows.extend(chain_hydrophobes)
        anchors_by_chain[chain_id] = anchor_summary

    candidates = sorted(candidates, key=_candidate_rank, reverse=True)
    scanned_text = ",".join(selected_scan_chains)
    for index, candidate in enumerate(candidates, start=1):
        candidate["Candidate_ID"] = index
        candidate["Scanned_Chains"] = scanned_text

    selected = candidates[0] if candidates else None
    return {
        "sid": sid,
        "selected": selected,
        "candidates": candidates,
        "hydrophobe_distances": hydrophobe_rows,
        "fit_rmsd_A": geometry["fit_rmsd_A"],
        "fit_residue_count": geometry["matched_fit_residues"],
        "support_sites": support_sites,
        "support_mapping_rows": geometry["support_mapping_rows"],
        "pocket_centers": {
            p: pocket_centers[p].tolist() for p in ALL_POCKETS
        },
        "anchors": anchors_by_chain,
        "groove_by_number": groove_by_number,
        "scanned_chains": selected_scan_chains,
        "crm1_sequence_identity": geometry["sequence_identity"],
    }


# -----------------------------------------------------------------------------
# Plotting
# -----------------------------------------------------------------------------

def _occupancy_color(item: Dict[str, Any]) -> Tuple[str, str]:
    if not item:
        return "white", "black"
    kind = item.get("occupancy_type", "")
    if kind == "Strict hydrophobic Phi":
        return "#2563EB", "white"
    if kind == "Relaxed A/T":
        return "#F59E0B", "black"
    return "#DC2626", "white"


def save_groove_map_png(
    out_png_path: str,
    candidate: Dict[str, Any],
    groove_by_number: Dict[int, Any],
    support_sites: Dict[int, str],
    title: str,
) -> None:
    group = candidate.get("group", [])
    physical_occupancy = candidate.get("physical_occupancy", {})
    positions = [residue_id_int(r) for r in group if residue_id_int(r) is not None]
    if not positions:
        return
    xmin, xmax = min(positions), max(positions)
    groove_counts, support_hits = {}, {}
    for residue in group:
        pos = residue_id_int(residue)
        groove_counts[pos] = sum(
            any(
                atom_distance(a, b) <= GROOVE_CUTOFF
                for a in heavy_atoms(residue)
                for b in heavy_atoms(crm_residue)
            )
            for crm_residue in groove_by_number.values()
        )
        hits = []
        for support_number, label in support_sites.items():
            crm_residue = groove_by_number.get(support_number)
            if crm_residue is None:
                continue
            best = min(
                (
                    atom_distance(a, b)
                    for a in heavy_atoms(residue)
                    for b in heavy_atoms(crm_residue)
                ),
                default=999.0,
            )
            if best <= SUPPORT_CUTOFF:
                hits.append(label)
        if hits:
            support_hits[pos] = hits

    fig, ax = plt.subplots(figsize=(max(8, (xmax - xmin + 1) * 0.36), 5.25))
    pocket_to_row = {p: i for i, p in enumerate(ALL_POCKETS)}
    for row in pocket_to_row.values():
        ax.hlines(row + 0.5, xmin - 0.5, xmax + 0.5, linewidth=0.6, linestyle=":", color="#9CA3AF")
    ax.vlines(
        [x - 0.5 for x in positions],
        ymin=-0.5,
        ymax=len(ALL_POCKETS) - 0.5,
        linewidth=0.25,
        color="#D1D5DB",
    )
    for pocket in ALL_POCKETS:
        item = physical_occupancy.get(pocket)
        if not item:
            continue
        row, x = pocket_to_row[pocket], item["residue_number"]
        fill, text_color = _occupancy_color(item)
        ax.add_patch(
            plt.Rectangle(
                (x - 0.5, row - 0.5),
                1,
                1,
                facecolor=fill,
                edgecolor="#111827",
                linewidth=1.0,
                alpha=0.95,
            )
        )
        ax.text(
            x,
            row,
            item["aa"],
            ha="center",
            va="center",
            fontsize=9,
            fontweight="bold",
            color=text_color,
        )
    hydrophobe_y = len(ALL_POCKETS) + 0.68
    for residue in group:
        aa = three_to_one_safe(residue.get_resname()).upper()
        if aa in NES_HYDROPHOBICS:
            ax.plot(
                residue_id_int(residue),
                hydrophobe_y,
                marker="s",
                markersize=5,
                color="#2563EB",
            )
        elif aa in RELAXED_AT:
            ax.plot(
                residue_id_int(residue),
                hydrophobe_y,
                marker="s",
                markersize=5,
                color="#F59E0B",
            )
    density_y = len(ALL_POCKETS) + 1.15
    ys = [groove_counts.get(pos, 0) for pos in positions]
    ax.fill_between(
        positions,
        [density_y] * len(positions),
        [density_y + y * 0.12 for y in ys],
        color="#93C5FD",
        alpha=0.45,
    )
    support_y = len(ALL_POCKETS) + 1.70
    for pos in support_hits:
        ax.plot(pos, support_y, marker="|", markersize=11, color="#111827")
    ax.set_xlim(xmin - 0.7, xmax + 0.7)
    ax.set_ylim(-0.6, len(ALL_POCKETS) + 2.35)
    ax.set_yticks(list(range(len(ALL_POCKETS))))
    ax.set_yticklabels(ALL_POCKETS)
    ax.set_xlabel("Contributing-chain amino-acid position")
    direction = candidate.get("Structural_Orientation", "unclear").title()
    ax.set_title(f"{title}\nStructural direction: {direction}", fontsize=10, wrap=True)
    ax.set_xticks(positions)
    ax.set_xticklabels(
        [
            f"{three_to_one_safe(r.get_resname())}{residue_id_int(r)}"
            for r in group
        ],
        rotation=90,
        fontsize=8,
    )
    legend = ("blue box = strict hydrophobic Phi occupant\n"
              "orange box = A/T occupant\n"
              "red box = non-hydrophobic physical occupant\n"
              "small blue/orange square = Phi or A/T residue in window\n"
              "shaded band = CRM1 groove-contact density\n"
              "tick = near homologous CRM1 polar-contact site")
    ax.text(xmax + 0.9, len(ALL_POCKETS) - 0.1, legend, va="top", fontsize=8)
    fig.tight_layout()
    fig.savefig(out_png_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def save_pocket_schematic_png(out_png_path: str, candidate: Dict[str, Any], title: str) -> None:
    occupancy = candidate.get("physical_occupancy", {})
    fig, ax = plt.subplots(figsize=(11.5, 4.15))
    ax.set_xlim(-0.65, 4.65); ax.set_ylim(-2.1, 1.45); ax.axis("off")
    for idx, pocket in enumerate(ALL_POCKETS):
        item = occupancy.get(pocket)
        fill, text_color = _occupancy_color(item)
        label = f"{item['aa']}{item['residue_number']}" if item else "empty"
        distance = f"{item['distance_A']:.2f} A" if item else ""
        role = (
            "class anchor"
            if item and item.get("classification_eligible")
            else ("physical only" if item else "")
        )
        ax.add_patch(
            plt.Rectangle(
                (idx - 0.42, 0.05),
                0.84,
                0.92,
                facecolor=fill,
                edgecolor="#111827",
                linewidth=1.5,
            )
        )
        ax.text(idx, 1.18, pocket, ha="center", va="center", fontsize=12, fontweight="bold")
        ax.text(
            idx, 0.58, label,
            ha="center", va="center", fontsize=13,
            fontweight="bold", color=text_color,
        )
        ax.text(idx, 0.24, distance, ha="center", va="center", fontsize=8, color=text_color)
        ax.text(idx, -0.22, role, ha="center", va="center", fontsize=9)
    direction = candidate.get("Structural_Orientation", "unclear")
    xy, xytext = (
        ((4.25, -0.65), (-0.25, -0.65))
        if direction != "reverse"
        else ((-0.25, -0.65), (4.25, -0.65))
    )
    ax.annotate(
        "",
        xy=xy,
        xytext=xytext,
        arrowprops=dict(arrowstyle="->", linewidth=2.0, color="#111827"),
    )
    ax.text(
        2.0,
        -0.91,
        f"{direction.title()} structural pocket path: "
        f"{candidate.get('Physical_Pocket_Occupancy', '')}",
        ha="center",
        va="center",
        fontsize=10,
    )
    ax.text(
        2.0,
        -1.35,
        "Classification anchors: "
        + str(candidate.get("Classification_Pocket_Engagement", "")),
        ha="center",
        va="center",
        fontsize=10,
        fontweight="bold",
    )
    ax.text(
        2.0,
        -1.72,
        "Red occupants support physical direction but are excluded from "
        "hydrophobic pocket scoring.",
        ha="center",
        va="center",
        fontsize=9,
    )
    ax.set_title(title, fontsize=12, pad=10)
    fig.tight_layout(); fig.savefig(out_png_path, dpi=180, bbox_inches="tight"); plt.close(fig)


# -----------------------------------------------------------------------------
# Output helpers
# -----------------------------------------------------------------------------

def _candidate_to_flat(candidate: Optional[Dict[str, Any]]) -> Dict[str, Any]:
    if not candidate:
        return {}
    return {
        k: v
        for k, v in candidate.items()
        if k
        not in {
            "group",
            "anchors_in_window",
            "physical_occupancy",
            "classification_occupancy",
        }
    }


def _reference_tables(reference: ReferenceGeometry) -> Tuple[pd.DataFrame, pd.DataFrame]:
    pocket_rows = []
    for p in ALL_POCKETS:
        pocket_rows.append({
            "Pocket": p,
            "Reference_Anchor": reference.anchor_labels[p],
            "Center_X": reference.pocket_centers[p][0],
            "Center_Y": reference.pocket_centers[p][1],
            "Center_Z": reference.pocket_centers[p][2],
            "Pocket_Lining_Residues": ", ".join(reference.pocket_lining_labels[p]),
            "Reference_Structure": reference.source,
        })
    support_rows = []
    for record in reference.support_contact_details:
        row = dict(record)
        number = row.get("crm1_residue")
        row["reference_author_number"] = number
        row["reference_polymer_position"] = reference.author_to_polymer_position.get(number)
        support_rows.append(row)
    if not support_rows:
        for number, label in reference.support_sites.items():
            support_rows.append({
                "crm1_residue": number,
                "crm1_resname": label[0],
                "reference_author_number": number,
                "reference_polymer_position": reference.author_to_polymer_position.get(number),
            })
    return pd.DataFrame(pocket_rows), pd.DataFrame(support_rows)

_MODEL_INDEX_FROM_NAME = re.compile(r"(?:^|[_-])model[_-]?(\d+)", re.IGNORECASE)


def model_index_from_source(source: str, default: int = 0) -> int:
    """Extract model number from a CIF filename or folder label."""
    base = os.path.splitext(os.path.basename(str(source)))[0]
    match = _MODEL_INDEX_FROM_NAME.search(base)
    return int(match.group(1)) if match else int(default)


def compact_protein_label(source: str, max_length: int = 32) -> str:
    """Convert AF3 filenames/folder names to a short protein label."""
    raw = os.path.splitext(os.path.basename(str(source).rstrip("\\/")))[0]
    raw = re.sub(r"\[\d+\]$", "", raw)
    raw = re.sub(r"^fold[_-]+", "", raw, flags=re.IGNORECASE)
    raw = re.split(
        r"(?:^|[_-])model[_-]?\d+", raw, maxsplit=1, flags=re.IGNORECASE
    )[0]

    previous = None
    while raw and raw != previous:
        previous = raw
        raw = re.sub(
            r"(?:[_-](?:human[_-]?)?(?:6cit|h?crm1)|[_-]human|[_-]6cit|[_-]h?crm1|[_-]rangtp|[_-]ranbp1)$",
            "",
            raw,
            flags=re.IGNORECASE,
        )

    cleaned = re.sub(r"[^A-Za-z0-9]+", "_", raw).strip("_")
    cleaned = (cleaned or "PROTEIN").upper()
    if len(cleaned) > max_length:
        digest = hashlib.sha1(cleaned.encode("utf-8")).hexdigest()[:8].upper()
        cleaned = f"{cleaned[:max_length - 9]}_{digest}"
    return cleaned

PERMODEL_DISPLAY_FIELDS = [
    "Contributor_Chain",
    "Scanned_Chains",
    "NES_Sequence",
    "NES_Residue_Range",
    "Pocket_Engagement",
    "Classification_Pocket_Engagement",
    "NES_Class",
    "Extended_Reason",
    "Classification_Spacing_Physical",
    "Classification_Spacing_Oriented",
    "Classification_Orientation",
    "Structural_Orientation",
    "Structural_Orientation_Confidence",
    "Pockets_Unoccupied",
    "Geometry_Score",
    "Length",
    "Avg_pLDDT",
    "CRM1_Residue_Contacts",
    "Atom_Atom_Contacts",
    "Length_Score",
    "pLDDT_Score",
    "Contact_Score",
    "Exposure_Score",
    "HBond_Score",
    "Pocket_Count",
    "Pocket_Score",
    "Structure_Score",
    "Base_Score",
    "HBond_to_E529",
    "HBond_to_K537",
    "HBond_to_K560",
    "HBond_to_T564",
    "HBond_to_K568",
    "HBond_to_E575",
    "Reference_Groove_RMSD_A",
]


def permodel_display_dataframe(per_model_full: pd.DataFrame) -> pd.DataFrame:
    """
    Return the manuscript-facing PerModel table.

    The full internal dataframe is retained for consensus and
    Pocket_resolved_residue_map construction. Only the explicitly requested
    non-redundant fields are exported to PerModel.
    """
    columns = ["File"]
    for model_index in range(5):
        columns.extend(
            f"Model_{model_index}_{field}"
            for field in PERMODEL_DISPLAY_FIELDS
        )
    return per_model_full.reindex(columns=columns)


def canonical_file_label(source: str) -> str:
    protein = compact_protein_label(source)
    if protein in {"6CIT", "CRM1_RANGTP_RANBP1", "CRM1"}:
        return "6CIT_Scaffold_Control"
    return f"{protein}_Human_6CIT"

def compact_model_stem(source: str, model_index: Optional[int] = None) -> str:
    """Return a compact identifier such as MAP2_model_0."""
    index = model_index_from_source(source) if model_index is None else int(model_index)
    return f"{compact_protein_label(source)}_model_{index}"

def _permodel_subheader_width(header: str) -> float:
    """Bounded widths for the reduced two-level PerModel table."""
    key = str(header or "")
    short_key = re.sub(r"^Model_[0-4]_", "", key)

    if short_key == "NES_Sequence":
        return 31
    if short_key == "NES_Residue_Range":
        return 20
    if short_key == "Pocket_Engagement":
        return 42
    if short_key == "Structural_Orientation":
        return 22
    if short_key in {"Contributor_Chain", "Scanned_Chains"}:
        return 18
    if short_key == "Pockets_Unoccupied":
        return 21
    if short_key in {
        "Structural_Orientation_Confidence",
        "Geometry_Score",
        "Avg_pLDDT",
        "Reference_Groove_RMSD_A",
    }:
        return 19
    if short_key in {
        "Length", "CRM1_Residue_Contacts", "Atom_Atom_Contacts", "Length_Score", "pLDDT_Score",
        "Contact_Score", "Exposure_Score", "HBond_Score", "Pocket_Count",
        "Pocket_Score", "Structure_Score", "Base_Score",
    }:
        return 16
    if short_key.startswith("HBond_to_"):
        return 18
    return 18

def _format_permodel_sheet_openpyxl(ws) -> None:
    """
    Convert the flat Model_i_parameter header into a two-level comparison layout:
      Row 1: merged Model_0 ... Model_4 group headers
      Row 2: parameter names
    Alternating model blocks receive faint blue/grey fills.
    """
    from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
    from openpyxl.utils import get_column_letter

    if ws.max_row < 1 or ws.max_column < 1:
        return

    # Preserve the existing flat headers, then add a model-group row above them.
    ws.insert_rows(1)
    max_col = ws.max_column
    max_row = ws.max_row

    thin = Side(style="thin", color="D6DCE4")
    group_edge = Side(style="medium", color="9EADBA")
    blue_header = PatternFill("solid", fgColor="D9EAF7")
    grey_header = PatternFill("solid", fgColor="E7E6E6")
    blue_body = PatternFill("solid", fgColor="F4F9FC")
    grey_body = PatternFill("solid", fgColor="F6F6F6")
    protein_header = PatternFill("solid", fgColor="1F4E78")

    groups = []
    current_group = None
    group_start = None

    for col in range(1, max_col + 1):
        raw_header = ws.cell(2, col).value
        text = "" if raw_header is None else str(raw_header)
        match = re.match(r"^(Model_[0-4])_(.+)$", text)
        if match:
            group = match.group(1)
            subheader = match.group(2)
        else:
            group = "Protein"
            subheader = text

        # Keep the complete Model_i_parameter header in row 2, matching the
        # requested comparison layout. The parsed subheader is used only for
        # group detection and width selection.

        if group != current_group:
            if current_group is not None:
                groups.append((current_group, group_start, col - 1))
            current_group = group
            group_start = col
    if current_group is not None:
        groups.append((current_group, group_start, max_col))

    for group, start_col, end_col in groups:
        if group == "Protein":
            ws.cell(1, start_col).value = ""
            top_fill = protein_header
            body_fill = PatternFill(fill_type=None)
            top_font = Font(bold=True, color="FFFFFF", size=11)
        else:
            model_index = int(group.split("_")[1])
            use_blue = model_index % 2 == 0
            top_fill = blue_header if use_blue else grey_header
            body_fill = blue_body if use_blue else grey_body
            top_font = Font(bold=True, color="1F1F1F", size=11)
            ws.cell(1, start_col).value = group
            if end_col > start_col:
                ws.merge_cells(start_row=1, start_column=start_col, end_row=1, end_column=end_col)

        # Group header and subheader styling.
        for col in range(start_col, end_col + 1):
            top_cell = ws.cell(1, col)
            top_cell.fill = top_fill
            top_cell.font = top_font
            top_cell.alignment = Alignment(horizontal="center", vertical="center")

            sub_cell = ws.cell(2, col)
            sub_cell.fill = top_fill
            sub_cell.font = Font(bold=True, color="1F1F1F", size=9)
            sub_cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            sub_cell.border = Border(top=thin, bottom=thin, left=thin, right=thin)

            # Faint alternating fill down the full model block.
            if group != "Protein":
                for row in range(3, max_row + 1):
                    cell = ws.cell(row, col)
                    cell.fill = body_fill
                    cell.alignment = Alignment(vertical="top", wrap_text=True)
                    cell.border = Border(bottom=Side(style="hair", color="E8EDF2"))

            ws.column_dimensions[get_column_letter(col)].width = (
                27 if group == "Protein" else _permodel_subheader_width(sub_cell.value)
            )

        # Strong vertical boundaries around each model block.
        for row in range(1, max_row + 1):
            left_cell = ws.cell(row, start_col)
            right_cell = ws.cell(row, end_col)
            left_cell.border = Border(
                left=group_edge,
                right=left_cell.border.right,
                top=left_cell.border.top,
                bottom=left_cell.border.bottom,
            )
            right_cell.border = Border(
                left=right_cell.border.left,
                right=group_edge,
                top=right_cell.border.top,
                bottom=right_cell.border.bottom,
            )

    # Protein column remains visually distinct and readable.
    for row in range(3, max_row + 1):
        cell = ws.cell(row, 1)
        cell.font = Font(bold=True, color="1F1F1F")
        cell.alignment = Alignment(vertical="top")
        cell.border = Border(bottom=Side(style="hair", color="E8EDF2"))

    ws.row_dimensions[1].height = 24
    ws.row_dimensions[2].height = 46
    ws.freeze_panes = "B3"
    ws.auto_filter.ref = f"A2:{get_column_letter(max_col)}{max_row}"
    ws.sheet_view.showGridLines = False
    ws.sheet_view.zoomScale = 75


def _format_standard_sheet_openpyxl(ws) -> None:
    """Apply a restrained header style to non-PerModel sheets."""
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter

    if ws.max_row < 1 or ws.max_column < 1:
        return
    header_fill = PatternFill("solid", fgColor="1F4E78")
    for col in range(1, ws.max_column + 1):
        cell = ws.cell(1, col)
        cell.fill = header_fill
        cell.font = Font(bold=True, color="FFFFFF")
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        header = str(cell.value or "")
        width = 18
        if "Sequence" in header:
            width = 32
        elif "Reason" in header or "Occupancy" in header or "Engagement" in header:
            width = 38
        elif header in {"File", "ModelPath"}:
            width = 28 if header == "File" else 44
        ws.column_dimensions[get_column_letter(col)].width = width
    ws.row_dimensions[1].height = 34
    ws.freeze_panes = "A2"
    ws.sheet_view.showGridLines = False


def _format_output_workbook(path: str) -> None:
    from openpyxl import load_workbook

    workbook = load_workbook(path)
    for worksheet in workbook.worksheets:
        if worksheet.title == "PerModel" or worksheet.title.endswith("_PerModel"):
            _format_permodel_sheet_openpyxl(worksheet)
        else:
            _format_standard_sheet_openpyxl(worksheet)
    workbook.save(path)


def safe_to_excel_multi(
    dfs: Dict[str, pd.DataFrame],
    out_path: str,
    retries: int = 6,
    delay: float = 2.0,
) -> None:
    """Write all output sheets atomically, retrying transient file-lock errors."""
    base, ext = os.path.splitext(out_path)
    tmp_path = base + ".__tmp__" + (ext or ".xlsx")
    last_error = None
    for _ in range(retries):
        try:
            with pd.ExcelWriter(tmp_path, engine="openpyxl") as writer:
                for sheet_name, dataframe in dfs.items():
                    dataframe.to_excel(writer, sheet_name=sheet_name[:31], index=False)
            _format_output_workbook(tmp_path)
            if os.path.exists(out_path):
                os.remove(out_path)
            os.replace(tmp_path, out_path)
            return
        except Exception as error:
            last_error = error
            time.sleep(delay)
    raise last_error


# -----------------------------------------------------------------------------
# Batch mode and consensus
# -----------------------------------------------------------------------------

# Publication-safe AF3 model discovery. Only canonical model_0.cif ...
# model_4.cif files are accepted. Windows duplicate suffixes such as
# model_0[1].cif are also accepted. Template/reference directories are ignored.
_MODEL_FILE_RE = re.compile(
    r"(?:^|_)model_([0-4])(?:\[\d+\])?\.cif$",
    re.IGNORECASE,
)
_TEMPLATE_DIR_NAMES = {"template", "templates"}


def model_index_from_filename(filename: str) -> Optional[int]:
    match = _MODEL_FILE_RE.search(os.path.basename(str(filename)))
    return int(match.group(1)) if match else None


def is_target_model_cif(filename: str) -> bool:
    return model_index_from_filename(filename) is not None


def pick_model_file(model_files: Sequence[str], model_index: int) -> Optional[str]:
    matches = [
        f for f in model_files
        if model_index_from_filename(f) == int(model_index)
    ]
    return sorted(matches, key=str.lower)[0] if matches else None


def discover_model_folders(root_folder: str) -> List[str]:
    """Return folders containing canonical AF3 model_0...model_4 CIFs.

    Directories named template/templates are pruned from recursive traversal.
    The selected root itself is accepted if it directly contains target models.
    """
    folders: List[str] = []
    for current_root, dirs, files in os.walk(root_folder):
        dirs[:] = [
            d for d in dirs
            if d.strip().lower() not in _TEMPLATE_DIR_NAMES
        ]
        if os.path.basename(current_root).strip().lower() in _TEMPLATE_DIR_NAMES:
            continue
        if any(is_target_model_cif(filename) for filename in files):
            folders.append(os.path.abspath(current_root))
    return sorted(set(folders), key=str.lower)


def parse_range_str(value: str) -> Optional[Tuple[int, int]]:
    if not isinstance(value, str) or "-" not in value:
        return None
    try:
        start, end = value.split("-", 1)
        return int(start), int(end)
    except Exception:
        return None


def same_cluster_sets(a: set, b: set) -> bool:
    if not a or not b:
        return False
    shared = len(a & b)
    return shared >= REPRO_MIN_SHARED and shared / min(len(a), len(b)) >= REPRO_OVERLAP_FRAC


def _consensus_cluster_numeric_stats(
    row: pd.Series, models: List[int], field: str
) -> Dict[str, Optional[float]]:
    """
    Descriptive statistics across models contributing to the selected consensus
    NES-region cluster. These values are diagnostic only and do NOT affect the
    existing NES score, clustering, classification, or representative selection.

    SD uses sample standard deviation (ddof=1) when at least two contributing
    models have a numeric value. CV is SD / mean and is blank when mean is zero.
    """
    values: List[float] = []
    for mi in models:
        value = row.get(f"Model_{mi}_{field}")
        try:
            if value is not None and not pd.isna(value):
                values.append(float(value))
        except Exception:
            continue

    if not values:
        return {"N": 0, "Mean": None, "SD": None, "CV": None, "Min": None, "Max": None}

    series = pd.Series(values, dtype=float)
    mean = float(series.mean())
    sd = float(series.std(ddof=1)) if len(values) >= 2 else None
    cv = (sd / mean) if (sd is not None and mean != 0) else None
    return {
        "N": int(len(values)),
        "Mean": mean,
        "SD": sd,
        "CV": cv,
        "Min": float(series.min()),
        "Max": float(series.max()),
    }


def build_consensus_df(
    per_model_df: pd.DataFrame, support_labels: List[str]
) -> pd.DataFrame:
    """Build five-sample consensus calls and add reproducibility to base score."""
    rows = []
    for _, row in per_model_df.iterrows():
        candidates = []
        for i in range(5):
            sequence = row.get(f"Model_{i}_NES_Sequence", "")
            range_text = row.get(f"Model_{i}_NES_Residue_Range", "")
            contributor = row.get(f"Model_{i}_Contributor_Chain", "")
            parsed = parse_range_str(range_text)
            if not sequence or parsed is None or not contributor:
                continue
            start, end = parsed
            base = row.get(f"Model_{i}_Base_Score", 0.0)
            try:
                base = float(base) if not pd.isna(base) else 0.0
            except Exception:
                base = 0.0
            candidates.append({
                "model": i,
                "contributor": str(contributor),
                "sequence": sequence,
                "range": range_text,
                "indices": set(range(start, end + 1)),
                "base": base,
                "start": start,
                "end": end,
            })

        if not candidates:
            rows.append({
                "File": row.get("File", ""),
                "Consensus_Sequence": "",
                "Consensus_Total_Score": 0.0,
            })
            continue

        clusters: List[List[int]] = []
        representatives: List[int] = []
        for idx, candidate in enumerate(candidates):
            placed = False
            for cluster_idx, representative_idx in enumerate(representatives):
                representative = candidates[representative_idx]
                if (
                    candidate["contributor"] == representative["contributor"]
                    and same_cluster_sets(
                        candidate["indices"], representative["indices"]
                    )
                ):
                    clusters[cluster_idx].append(idx)
                    placed = True
                    break
            if not placed:
                clusters.append([idx])
                representatives.append(idx)

        best = None
        for cluster in clusters:
            representative_idx = max(
                cluster, key=lambda k: candidates[k]["base"]
            )
            representative = candidates[representative_idx]
            models = sorted(candidates[k]["model"] for k in cluster)
            reproducibility = min(len(models), 5)
            total = representative["base"] + reproducibility
            key = (
                total,
                len(models),
                representative["base"],
                representative["end"] - representative["start"] + 1,
            )
            if best is None or key > best[0]:
                best = (key, representative, models)

        _, representative, models = best
        m = representative["model"]
        out = {
            "File": row.get("File", ""),
            "Consensus_Model_Indices": ", ".join(map(str, models)),
            "Consensus_Contributor_Chain": representative["contributor"],
            "Consensus_Scanned_Chains": row.get(f"Model_{m}_Scanned_Chains"),
            "Consensus_Sequence": representative["sequence"],
            "Consensus_Residue_Range": representative["range"],
            "Reproducibility_Count": len(models),
            "Reproducibility_Score": min(len(models), 5),
            "Consensus_Base_Score": representative["base"],
            "Consensus_Total_Score": representative["base"] + min(len(models), 5),
            "Consensus_Representative_Model_Index": m,
        }
        for suffix in [
            "Pocket_Engagement", "Classification_Pocket_Engagement",
            "Physical_Pocket_Occupancy", "Physical_Pockets_Unoccupied",
            "Nonhydrophobic_Pocket_Occupancy", "Relaxed_AT_Pocket_Occupancy",
            "Structural_Orientation", "Structural_Orientation_Method",
            "Structural_Orientation_Confidence", "Structural_Orientation_Reason",
            "Pockets_Unoccupied", "Geometry_Score", "Length", "Avg_pLDDT",
            "CRM1_Residue_Contacts", "Atom_Atom_Contacts", "Length_Score",
            "pLDDT_Score", "Contact_Score", "Exposure_Score", "HBond_Score",
            "Pocket_Count", "Pocket_Score", "Structure_Score",
            "Classification_Pocket_Engagement", "NES_Class", "Extended_Reason",
            "Classification_Spacing_Physical", "Classification_Spacing_Oriented",
            "Classification_Orientation",
        ]:
            out[f"Consensus_{suffix}"] = row.get(f"Model_{m}_{suffix}")

        # v27.3 diagnostic stability metrics. Only models belonging to the
        # selected same-region consensus cluster are summarized. Exact pocket
        # anchors are deliberately NOT required to match.
        for field, label in [
            ("Avg_pLDDT", "Cluster_pLDDT"),
            ("CRM1_Residue_Contacts", "Cluster_CRM1_Residue_Contacts"),
            ("Atom_Atom_Contacts", "Cluster_Atom_Atom_Contacts"),
        ]:
            stats = _consensus_cluster_numeric_stats(row, models, field)
            for stat_name, stat_value in stats.items():
                out[f"Consensus_{label}_{stat_name}"] = stat_value

        # Classification consensus is the modal class among models contributing
        # to the selected NES consensus cluster; ties favor the representative.
        cluster_classes = [row.get(f"Model_{mi}_NES_Class") for mi in models]
        cluster_classes = [c for c in cluster_classes if isinstance(c, str) and c]
        if cluster_classes:
            counts = Counter(cluster_classes)
            rep_class = row.get(f"Model_{m}_NES_Class")
            best_n = max(counts.values())
            tied = [c for c,n in counts.items() if n == best_n]
            consensus_class = rep_class if rep_class in tied else sorted(tied)[0]
            out["Consensus_NES_Class"] = consensus_class
            reasons = [
                row.get(f"Model_{mi}_Extended_Reason")
                for mi in models
                if row.get(f"Model_{mi}_NES_Class") == consensus_class
            ]
            reasons = [r for r in reasons if isinstance(r, str) and r]
            out["Consensus_Extended_Reason"] = (
                Counter(reasons).most_common(1)[0][0] if reasons else ""
            )

        for pocket in ALL_POCKETS:
            for suffix in [
                "Physical_Residue", "Physical_AA", "Physical_Residue_Number",
                "Physical_Distance_A", "Physical_Type", "Classification_Eligible",
            ]:
                out[f"Consensus_{pocket}_{suffix}"] = row.get(
                    f"Model_{m}_{pocket}_{suffix}"
                )
        for label in support_labels:
            out[f"Consensus_HBond_to_{label}"] = row.get(
                f"Model_{m}_HBond_to_{label}", 0
            )
        out["Consensus_Reference_Groove_RMSD_A"] = row.get(
            f"Model_{m}_Reference_Groove_RMSD_A"
        )
        rows.append(out)
    return pd.DataFrame(rows)

def split_consensus_outputs(
    consensus_full: pd.DataFrame,
    support_labels: List[str],
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    scoring_columns = [
        "File",
        "Consensus_Sequence",
        "Consensus_Residue_Range",
        "Consensus_Base_Score",
        "Reproducibility_Score",
        "Consensus_Total_Score",
        "Consensus_Model_Indices",
        "Reproducibility_Count",
        "Consensus_Contributor_Chain",
        "Consensus_Scanned_Chains",
        "Consensus_Pocket_Engagement",
        "Consensus_Classification_Pocket_Engagement",
        "Consensus_NES_Class",
        "Consensus_Extended_Reason",
        "Consensus_Classification_Spacing_Physical",
        "Consensus_Classification_Spacing_Oriented",
        "Consensus_Classification_Orientation",
        "Consensus_Pockets_Unoccupied",
        "Consensus_Geometry_Score",
        "Consensus_Length",
        "Consensus_Avg_pLDDT",
        "Consensus_CRM1_Residue_Contacts",
        "Consensus_Atom_Atom_Contacts",
        "Consensus_Cluster_pLDDT_N",
        "Consensus_Cluster_pLDDT_Mean",
        "Consensus_Cluster_pLDDT_SD",
        "Consensus_Cluster_pLDDT_Min",
        "Consensus_Cluster_pLDDT_Max",
        "Consensus_Cluster_CRM1_Residue_Contacts_N",
        "Consensus_Cluster_CRM1_Residue_Contacts_Mean",
        "Consensus_Cluster_CRM1_Residue_Contacts_SD",
        "Consensus_Cluster_CRM1_Residue_Contacts_CV",
        "Consensus_Cluster_CRM1_Residue_Contacts_Min",
        "Consensus_Cluster_CRM1_Residue_Contacts_Max",
        "Consensus_Cluster_Atom_Atom_Contacts_N",
        "Consensus_Cluster_Atom_Atom_Contacts_Mean",
        "Consensus_Cluster_Atom_Atom_Contacts_SD",
        "Consensus_Cluster_Atom_Atom_Contacts_CV",
        "Consensus_Cluster_Atom_Atom_Contacts_Min",
        "Consensus_Cluster_Atom_Atom_Contacts_Max",
        "Consensus_Length_Score",
        "Consensus_pLDDT_Score",
        "Consensus_Contact_Score",
        "Consensus_Exposure_Score",
        "Consensus_HBond_Score",
        "Consensus_Pocket_Count",
        "Consensus_Pocket_Score",
        "Consensus_Structure_Score",
    ] + [f"Consensus_HBond_to_{label}" for label in support_labels] + [
        "Consensus_Reference_Groove_RMSD_A"
    ]
    consensus_scoring = consensus_full.reindex(columns=scoring_columns)

    pocket_rows: List[Dict[str, Any]] = []
    for _, row in consensus_full.iterrows():
        sequence = row.get("Consensus_Sequence")
        has_consensus = isinstance(sequence, str) and bool(sequence.strip())
        shared = {
            "File": row.get("File"),
            "Consensus_Contributor_Chain": row.get("Consensus_Contributor_Chain"),
            "Consensus_Scanned_Chains": row.get("Consensus_Scanned_Chains"),
            "Consensus_Model_Indices": row.get("Consensus_Model_Indices"),
            "Pocket_Map_Model_Index": row.get("Consensus_Representative_Model_Index"),
            "Consensus_Sequence": sequence,
            "Consensus_Residue_Range": row.get("Consensus_Residue_Range"),
            "Reproducibility_Count": row.get("Reproducibility_Count"),
            "Consensus_Total_Score": row.get("Consensus_Total_Score"),
            "Classification_Pocket_Engagement": row.get(
                "Consensus_Classification_Pocket_Engagement"
            ),
            "Physical_Pocket_Occupancy": row.get(
                "Consensus_Physical_Pocket_Occupancy"
            ),
            "Physical_Pockets_Unoccupied": row.get(
                "Consensus_Physical_Pockets_Unoccupied"
            ),
            "Nonhydrophobic_Pocket_Occupancy": row.get(
                "Consensus_Nonhydrophobic_Pocket_Occupancy"
            ),
            "Relaxed_AT_Pocket_Occupancy": row.get(
                "Consensus_Relaxed_AT_Pocket_Occupancy"
            ),
            "Structural_Orientation": row.get("Consensus_Structural_Orientation"),
            "Structural_Orientation_Method": row.get(
                "Consensus_Structural_Orientation_Method"
            ),
            "Structural_Orientation_Confidence": row.get(
                "Consensus_Structural_Orientation_Confidence"
            ),
            "Structural_Orientation_Reason": row.get(
                "Consensus_Structural_Orientation_Reason"
            ),
        }
        if not has_consensus:
            pocket_rows.append({
                **shared,
                "Map_Status": "No consensus NES",
                "Pocket": None,
                "Physical_Residue": None,
                "Physical_AA": None,
                "Physical_Residue_Number": None,
                "Physical_Distance_A": None,
                "Physical_Type": None,
                "Classification_Eligible": None,
            })
            continue
        for pocket in ALL_POCKETS:
            residue = row.get(f"Consensus_{pocket}_Physical_Residue")
            occupied = not pd.isna(residue) and residue not in (None, "")
            physical_type = row.get(f"Consensus_{pocket}_Physical_Type")
            pocket_rows.append({
                **shared,
                "Map_Status": "Occupied" if occupied else "Unoccupied",
                "Pocket": pocket,
                "Physical_Residue": residue if occupied else None,
                "Physical_AA": row.get(
                    f"Consensus_{pocket}_Physical_AA"
                ) if occupied else None,
                "Physical_Residue_Number": row.get(
                    f"Consensus_{pocket}_Physical_Residue_Number"
                ) if occupied else None,
                "Physical_Distance_A": row.get(
                    f"Consensus_{pocket}_Physical_Distance_A"
                ) if occupied else None,
                "Physical_Type": (
                    physical_type
                    if occupied and not pd.isna(physical_type)
                    else "Unoccupied"
                ),
                "Classification_Eligible": row.get(
                    f"Consensus_{pocket}_Classification_Eligible"
                ) if occupied else False,
            })

    pocket_columns = [
        "File", "Consensus_Contributor_Chain", "Consensus_Scanned_Chains",
        "Consensus_Model_Indices", "Pocket_Map_Model_Index",
        "Consensus_Sequence", "Consensus_Residue_Range",
        "Reproducibility_Count", "Consensus_Total_Score", "Map_Status",
        "Classification_Pocket_Engagement", "Physical_Pocket_Occupancy",
        "Physical_Pockets_Unoccupied", "Nonhydrophobic_Pocket_Occupancy",
        "Relaxed_AT_Pocket_Occupancy", "Structural_Orientation",
        "Structural_Orientation_Method", "Structural_Orientation_Confidence",
        "Structural_Orientation_Reason", "Pocket", "Physical_Residue",
        "Physical_AA", "Physical_Residue_Number", "Physical_Distance_A",
        "Physical_Type", "Classification_Eligible",
    ]
    return consensus_scoring, pd.DataFrame(pocket_rows, columns=pocket_columns)

def suggested_chunksize(n_items: int, n_workers: int) -> int:
    return max(1, math.ceil(n_items / max(n_workers * 6, 1)))



# -----------------------------------------------------------------------------
# Unified scaffold detection and mixed-batch orchestration (v3.0)
# -----------------------------------------------------------------------------

SCAFFOLD_6CIT = "6CIT"
SCAFFOLD_HCRM1 = "hCRM1"
DEFAULT_REFERENCE_6CIT_FILENAME = "6CIT.cif"
DEFAULT_REFERENCE_3GJX_FILENAME = "3GJX.cif"
DEFAULT_UNIFIED_WORKBOOK = "NES_CRM1_AIO_Results.xlsx"
DEFAULT_UNIFIED_PLOTS_DIR = "NES_CRM1_groove_plots"

MODEL_EXPORT_KEYS = [
    "Contributor_Chain", "Scanned_Chains", "NES_Sequence", "NES_Residue_Range",
    "Pocket_Engagement", "Classification_Pocket_Engagement", "NES_Class",
    "Extended_Reason", "Classification_Spacing_Physical",
    "Classification_Spacing_Oriented", "Classification_Orientation",
    "Physical_Pocket_Occupancy", "Physical_Pockets_Unoccupied",
    "Nonhydrophobic_Pocket_Occupancy", "Relaxed_AT_Pocket_Occupancy",
    "Structural_Orientation", "Structural_Orientation_Method",
    "Structural_Orientation_Confidence", "Structural_Orientation_Reason",
    "Pockets_Unoccupied", "ClosestPocketPerHydrophobe", "Geometry_Score",
    "Length", "Avg_pLDDT", "CRM1_Residue_Contacts", "Atom_Atom_Contacts",
    "Length_Score", "pLDDT_Score", "Contact_Score", "Exposure_Score",
    "HBond_Score", "Pocket_Count", "Pocket_Score", "Structure_Score", "Base_Score",
]


def _sequence_identity(reference_sequence: str, target_sequence: str) -> float:
    if not reference_sequence or not target_sequence:
        return 0.0
    try:
        alignment = _ALIGNER.align(reference_sequence, target_sequence)[0]
    except Exception:
        return 0.0
    matched = 0
    identical = 0
    for (rs, re), (ts, te) in zip(alignment.aligned[0], alignment.aligned[1]):
        for i, j in zip(range(rs, re), range(ts, te)):
            matched += 1
            identical += int(reference_sequence[i] == target_sequence[j])
    return identical / matched if matched else 0.0


def _protein_chain_ids(model) -> List[str]:
    ids = []
    for chain in model:
        if aa_residues(chain):
            ids.append(chain.id)
    return ids


def detect_scaffold(
    cif_path: str,
    references: Optional[Dict[str, ReferenceGeometry]] = None,
    override: str = "auto",
) -> Dict[str, Any]:
    """Detect CRM1* versus native hCRM1 for one AF3 model.

    The study-design chain count is the primary discriminator: four protein
    chains for CRM1* (Ran/RanBP1/CRM1/cargo) and three for native hCRM1
    (Ran/CRM1/cargo).  The expected receptor chain is then checked against the
    corresponding reference CRM1 sequence when that reference is available.
    Expensive cross-reference alignment is performed only when the primary call
    fails verification or the chain count is atypical.
    """
    override_norm = str(override or "auto").strip().lower()
    if override_norm not in {"auto", "6cit", "hcrm1"}:
        raise ValueError("--scaffold must be auto, 6CIT, or hCRM1")

    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("detect", cif_path)
    model = next(structure.get_models(), None)
    if model is None:
        raise ValueError(f"No structural model found in {cif_path}.")
    chains = _protein_chain_ids(model)
    n = len(chains)

    if override_norm == "6cit":
        return {
            "scaffold": SCAFFOLD_6CIT, "chain_count": n, "chains": chains,
            "reason": "manual override", "verified": "C" in chains,
            "sequence_identity": {},
        }
    if override_norm == "hcrm1":
        return {
            "scaffold": SCAFFOLD_HCRM1, "chain_count": n, "chains": chains,
            "reason": "manual override", "verified": "B" in chains,
            "sequence_identity": {},
        }

    primary = SCAFFOLD_6CIT if n == 4 else (SCAFFOLD_HCRM1 if n == 3 else None)
    identities: Dict[str, float] = {}

    def identity_for(scaffold: str) -> Optional[float]:
        if scaffold in identities:
            return identities[scaffold]
        if not references:
            return None
        ref = references.get(scaffold)
        chain_id = "C" if scaffold == SCAFFOLD_6CIT else "B"
        if ref is None or chain_id not in model:
            return None
        seq, _ = sequence_and_residues(model[chain_id])
        value = _sequence_identity(ref.crm1_sequence, seq)
        identities[scaffold] = value
        return value

    if primary:
        expected_chain = "C" if primary == SCAFFOLD_6CIT else "B"
        if expected_chain not in chains:
            return {
                "scaffold": None, "chain_count": n, "chains": chains,
                "reason": f"{n}-chain model lacks expected {primary} CRM1 chain {expected_chain}",
                "verified": False, "sequence_identity": identities,
            }

        own = identity_for(primary)
        if own is None:
            return {
                "scaffold": primary, "chain_count": n, "chains": chains,
                "reason": f"{n} protein chains + expected CRM1 chain {expected_chain}; reference-sequence check unavailable",
                "verified": True, "sequence_identity": identities,
            }
        if own >= 0.70:
            return {
                "scaffold": primary, "chain_count": n, "chains": chains,
                "reason": f"{n} protein chains + expected CRM1 chain {expected_chain} + CRM1 sequence verification",
                "verified": True, "sequence_identity": identities,
            }

        other_name = SCAFFOLD_HCRM1 if primary == SCAFFOLD_6CIT else SCAFFOLD_6CIT
        other = identity_for(other_name)
        if other is not None and other > own + 0.10:
            reason = f"chain-count call {primary} conflicts with CRM1 reference identity"
        else:
            reason = f"chain-count call {primary} has low CRM1 reference identity ({own:.3f})"
        return {
            "scaffold": None, "chain_count": n, "chains": chains,
            "reason": reason, "verified": False, "sequence_identity": identities,
        }

    # Atypical chain counts can occur with additional modeled partners.  In
    # that case compare the two expected receptor positions and require a clear
    # sequence-identity winner rather than guessing from chain number alone.
    i6 = identity_for(SCAFFOLD_6CIT)
    ih = identity_for(SCAFFOLD_HCRM1)
    ranked = [(name, val) for name, val in ((SCAFFOLD_6CIT, i6), (SCAFFOLD_HCRM1, ih)) if val is not None]
    ranked.sort(key=lambda kv: kv[1], reverse=True)
    if ranked and ranked[0][1] >= 0.70 and (len(ranked) == 1 or ranked[0][1] >= ranked[1][1] + 0.10):
        return {
            "scaffold": ranked[0][0], "chain_count": n, "chains": chains,
            "reason": "atypical chain count resolved by CRM1 reference identity",
            "verified": True, "sequence_identity": identities,
        }
    return {
        "scaffold": None, "chain_count": n, "chains": chains,
        "reason": "ambiguous scaffold; use --scaffold override if appropriate",
        "verified": False, "sequence_identity": identities,
    }

def discover_model_cifs(root_folder: str) -> List[str]:
    """Recursively discover canonical AF3 model_0...model_4 CIF files."""
    paths: List[str] = []
    for current_root, dirs, files in os.walk(root_folder):
        dirs[:] = [d for d in dirs if d.strip().lower() not in _TEMPLATE_DIR_NAMES]
        if os.path.basename(current_root).strip().lower() in _TEMPLATE_DIR_NAMES:
            continue
        for filename in files:
            if is_target_model_cif(filename):
                paths.append(os.path.abspath(os.path.join(current_root, filename)))
    return sorted(set(paths), key=str.lower)


def infer_protein_key(cif_path: str, root_folder: Optional[str] = None) -> str:
    parent = os.path.dirname(os.path.abspath(cif_path))
    source = parent
    if root_folder and os.path.abspath(parent) == os.path.abspath(root_folder):
        source = os.path.basename(cif_path)
    return compact_protein_label(source)


def prediction_group(cif_path: str, root_folder: str) -> Dict[str, str]:
    """Identity = relative parent directory plus exact terminal-model prefix.

    Never group by the shortened biological display label. Distinct AF3 jobs
    in one flat directory are separated by their filename prefix as well.
    """
    parent = os.path.relpath(os.path.dirname(os.path.abspath(cif_path)),
                             os.path.abspath(root_folder)).replace(os.sep, "/")
    filename = os.path.basename(cif_path)
    match = _MODEL_FILE_RE.search(filename)
    if match is None:
        raise ValueError(f"Not a supported AF3 model filename: {filename}")
    prefix = filename[:match.start()]
    key = json.dumps([parent, prefix], ensure_ascii=False, separators=(",", ":"))
    group_id = hashlib.sha256(key.encode("utf-8")).hexdigest()[:24]
    return {"group_key": key, "group_id": group_id,
            "group_folder": parent, "group_prefix": prefix}


def _file_sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _file_label(protein: str, scaffold: str) -> str:
    suffix = "6CIT" if scaffold == SCAFFOLD_6CIT else "hCRM1"
    return f"{protein}_Human_{suffix}"


def _analyze_detected_model(
    cif_path: str,
    scaffold: str,
    reference: ReferenceGeometry,
) -> Dict[str, Any]:
    if scaffold == SCAFFOLD_6CIT:
        return analyze_model(
            cif_path, reference, crm1_chain_id="C",
            exclude_chains=("A", "B", "C"), scan_chains=None,
        )
    return analyze_model(
        cif_path, reference, crm1_chain_id="B",
        exclude_chains=("A", "B"), scan_chains=("C",),
    )


def _selected_to_model_fields(
    result: Optional[Dict[str, Any]],
    reference: ReferenceGeometry,
) -> Dict[str, Any]:
    selected = _candidate_to_flat(result.get("selected")) if result else {}
    fields: Dict[str, Any] = {}
    for key in MODEL_EXPORT_KEYS:
        fields[key] = selected.get(key)
    for pocket in ALL_POCKETS:
        for suffix in [
            "Physical_Residue", "Physical_AA", "Physical_Residue_Number",
            "Physical_Distance_A", "Physical_Type", "Classification_Eligible",
        ]:
            fields[f"{pocket}_{suffix}"] = selected.get(f"{pocket}_{suffix}")
    for label in reference.support_sites.values():
        fields[f"HBond_to_{label}"] = selected.get(f"HBond_to_{label}", 0)
    fields["Reference_Groove_RMSD_A"] = (
        round(result["fit_rmsd_A"], 4) if result else None
    )
    return fields


def _process_cif_task(task: Tuple[Any, ...]) -> Dict[str, Any]:
    (cif_path, root_folder, references, scaffold_override, plots_dir) = task
    model_index = model_index_from_filename(os.path.basename(cif_path))
    protein = infer_protein_key(cif_path, root_folder)
    out: Dict[str, Any] = {
        "path": cif_path, "protein": protein, "model_index": model_index,
        **prediction_group(cif_path, root_folder),
        "scaffold": None, "detection": None, "error": None, "fields": {},
        "plot_file": None, "schematic_file": None, "plot_error": None,
    }
    try:
        detection = detect_scaffold(cif_path, references, scaffold_override)
        out["detection"] = detection
        scaffold = detection.get("scaffold")
        out["scaffold"] = scaffold
        if scaffold is None:
            raise ValueError(detection.get("reason", "ambiguous scaffold"))
        reference = references.get(scaffold)
        if reference is None:
            needed = DEFAULT_REFERENCE_6CIT_FILENAME if scaffold == SCAFFOLD_6CIT else DEFAULT_REFERENCE_3GJX_FILENAME
            raise FileNotFoundError(f"{scaffold} model detected but reference {needed} is unavailable")
        result = _analyze_detected_model(cif_path, scaffold, reference)
        out["fields"] = _selected_to_model_fields(result, reference)

        if plots_dir and result.get("selected"):
            protein_dir = os.path.join(plots_dir, scaffold, f"{protein}__{out['group_id']}")
            os.makedirs(protein_dir, exist_ok=True)
            idx = model_index if model_index is not None else 0
            file_token = hashlib.sha256(os.path.basename(cif_path).encode("utf-8")).hexdigest()[:12]
            plot_name = f"model_{idx}_{file_token}_selected.png"
            schematic_name = f"model_{idx}_{file_token}_selected_schematic.png"
            plot_path = os.path.join(protein_dir, plot_name)
            schematic_path = os.path.join(protein_dir, schematic_name)
            save_groove_map_png(
                plot_path, result["selected"], result["groove_by_number"],
                result["support_sites"],
                title=f"{protein} | {scaffold} | model {idx}",
            )
            out["plot_file"] = os.path.relpath(plot_path, plots_dir)
            save_pocket_schematic_png(
                schematic_path, result["selected"],
                title=f"{protein} | {scaffold} | model {idx} | physical versus class occupancy",
            )
            out["schematic_file"] = os.path.relpath(schematic_path, plots_dir)
    except Exception as exc:
        # A rendering failure must not remove successfully computed science.
        key = "plot_error" if out["fields"] else "error"
        out[key] = f"{type(exc).__name__}: {exc}"
    return out


def _assemble_permodel(results: List[Dict[str, Any]], scaffold: str) -> pd.DataFrame:
    groups: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for item in results:
        item.setdefault("used_in_permodel", False)
        item.setdefault("duplicate_note", None)
        if item.get("scaffold") == scaffold:
            groups[item["group_key"]].append(item)
    counts = Counter(items[0]["protein"] for items in groups.values())
    rows = []
    for key, items in sorted(groups.items()):
        items = sorted(items, key=lambda x: (x["path"].lower(), x["path"]))
        first = items[0]
        protein = first["protein"]
        label = protein if counts[protein] == 1 else f"{protein}__{first['group_id']}"
        file_label = _file_label(label, scaffold)
        for item in items:
            item["group_file_label"] = file_label
        by_index = defaultdict(list)
        for item in items:
            idx = item.get("model_index")
            if idx is None or not 0 <= int(idx) <= 4:
                item["duplicate_note"] = "Model index outside 0-4; not used in consensus"
            else:
                by_index[int(idx)].append(item)
        # Conflicting duplicate indices must not create chimeric groups.
        # Exact-byte copies can be safely deduplicated; ambiguous groups are
        # withheld in their entirety, with every file still in Run_Log.
        conflict = []
        for idx, copies in by_index.items():
            if len(copies) > 1:
                try:
                    hashes = {_file_sha256(x["path"]) for x in copies}
                    if len(hashes) != 1:
                        conflict.append(idx)
                except OSError:
                    conflict.append(idx)
        if conflict:
            for item in items:
                item["duplicate_note"] = f"Group withheld: conflicting/unverified duplicate indices {sorted(conflict)}; separate prediction jobs before rerunning"
            continue
        row = {"File": file_label}
        for idx, copies in sorted(by_index.items()):
            good = [x for x in copies if not x.get("error")]
            if not good:
                for item in copies:
                    item["duplicate_note"] = "Analysis failed; not used in consensus"
                continue
            item = good[0]
            for duplicate in copies:
                if duplicate is not item:
                    duplicate["duplicate_note"] = f"Byte-identical copy of {item['path']}; not counted twice"
            item["used_in_permodel"] = True
            prefix = f"Model_{idx}_"
            row[prefix + "File"] = os.path.basename(item["path"])
            row[prefix + "ModelPath"] = item["path"]
            row[prefix + "Plot_File"] = item.get("plot_file")
            row[prefix + "Schematic_File"] = item.get("schematic_file")
            for field, value in item.get("fields", {}).items():
                row[prefix + field] = value
        if any(x.get("used_in_permodel") for x in items):
            rows.append(row)
    return pd.DataFrame(rows)


def _group_metadata(results, scaffold):
    metadata = {}
    for item in results:
        if item.get("scaffold") != scaffold or not item.get("group_file_label"):
            continue
        key = item["group_file_label"]
        row = metadata.setdefault(key, {
            "File": key, "Protein_ID": item["protein"],
            "Prediction_Group_ID": item["group_id"],
            "Prediction_Group_Folder": item["group_folder"],
            "Prediction_Group_Prefix": item["group_prefix"],
            "Scaffold": scaffold, "Discovered_Models": 0, "Retained_Models": 0,
            "Analysis_Errors": 0,
        })
        row["Discovered_Models"] += 1
        row["Retained_Models"] += int(bool(item.get("used_in_permodel")))
        row["Analysis_Errors"] += int(bool(item.get("error")))
    for row in metadata.values():
        n = row["Retained_Models"]
        row["Group_Status"] = "Complete" if n == 5 else "Incomplete" if n else "Withheld / failed"
    return pd.DataFrame(list(metadata.values()))


def _attach_group_metadata(frame, metadata):
    if frame.empty or metadata.empty:
        return frame
    return frame.merge(metadata, on="File", how="left", validate="many_to_one", sort=False)


def _display_permodel_generic(per_model_full: pd.DataFrame) -> pd.DataFrame:
    fields = [x for x in PERMODEL_DISPLAY_FIELDS if x != "Reference_Groove_RMSD_A"]
    fields.append("Reference_Groove_RMSD_A")
    columns = ["File"]
    for model_index in range(5):
        columns.extend(f"Model_{model_index}_{field}" for field in fields)
    return per_model_full.reindex(columns=columns)


def _rename_rmsd_columns(df: pd.DataFrame, scaffold: str) -> pd.DataFrame:
    if df.empty:
        return df
    label = "6CIT_Groove_RMSD_A" if scaffold == SCAFFOLD_6CIT else "3GJX_Groove_RMSD_A"
    mapping = {}
    for c in df.columns:
        if "Reference_Groove_RMSD_A" in c:
            mapping[c] = c.replace("Reference_Groove_RMSD_A", label)
    return df.rename(columns=mapping)


def _cross_scaffold_table(cons6: pd.DataFrame, consh: pd.DataFrame) -> pd.DataFrame:
    fields = ["Consensus_Sequence", "Consensus_Residue_Range", "Consensus_Total_Score",
              "Consensus_NES_Class", "Consensus_Classification_Pocket_Engagement",
              "Consensus_Structural_Orientation", "Reproducibility_Count"]
    def entries(df, scaffold):
        out = defaultdict(list)
        for _, row in df.iterrows():
            protein = row.get("Protein_ID", str(row["File"]).removesuffix(f"_Human_{scaffold}"))
            record = {f"{scaffold}_{field}": row.get(field) for field in fields}
            record[f"{scaffold}_Prediction_Group_ID"] = row.get("Prediction_Group_ID")
            record[f"{scaffold}_File"] = row.get("File")
            out[protein].append(record)
        return out
    a, b = entries(cons6, SCAFFOLD_6CIT), entries(consh, SCAFFOLD_HCRM1)
    rows = []
    for protein in sorted(set(a) | set(b)):
        left, right = a[protein], b[protein]
        if len(left) == len(right) == 1:
            rows.append({"Protein": protein, "Pairing_Status": "Tentative: unique legacy protein label; verify experimental pairing", **left[0], **right[0]})
        else:
            status = "Unpaired: multiple prediction groups; explicit pairing required" if len(left)>1 or len(right)>1 else "Unpaired: other scaffold absent"
            rows.extend({"Protein": protein, "Pairing_Status": status, **record} for record in left+right)
    out = pd.DataFrame(rows)
    if out.empty: return out
    def parse_rng(v):
        r=parse_range_str(v) if isinstance(v,str) else None
        return set(range(r[0],r[1]+1)) if r else set()
    same=[]; overlap=[]
    for _,r in out.iterrows():
        x=parse_rng(r.get("6CIT_Consensus_Residue_Range")); y=parse_rng(r.get("hCRM1_Consensus_Residue_Range"))
        inter=len(x&y)
        same.append(bool(x and y and x==y))
        overlap.append(inter/min(len(x),len(y)) if x and y else 0.0)
    out["Exact_Range_Match"]=same
    out["Residue_Overlap_Fraction"]=overlap
    return out


def run_unified_batch(
    root_folder: str,
    output_excel: str,
    references: Dict[str, ReferenceGeometry],
    plots_dir: Optional[str],
    scaffold_override: str = "auto",
    workers: Optional[int] = None,
    cpu_fraction: float = 0.75,
    maxtasksperchild: int = 50,
) -> None:
    cifs = discover_model_cifs(root_folder)
    if not cifs:
        safe_to_excel_multi({"Run_Log": pd.DataFrame([{"Status": "No AF3 model_0...model_4 CIF files found"}])}, output_excel)
        print(f"WARNING: no model CIFs found; wrote {output_excel}")
        return
    if plots_dir:
        os.makedirs(plots_dir, exist_ok=True)

    tasks=[(p,root_folder,references,scaffold_override,plots_dir) for p in cifs]
    cpu_count=mp.cpu_count()
    n_workers=min(workers,cpu_count) if workers and workers>0 else max(1,int(cpu_fraction*cpu_count))
    n_workers=min(n_workers,len(tasks))
    print(f"INFO: {len(tasks)} CIFs | workers={n_workers}")
    if n_workers == 1:
        results=[]
        for i,t in enumerate(tasks,1):
            results.append(_process_cif_task(t))
            if i%25==0 or i==len(tasks): print(f"... processed {i}/{len(tasks)} models")
    else:
        results=[]
        chunk=suggested_chunksize(len(tasks),n_workers)
        with mp.get_context("spawn").Pool(n_workers,maxtasksperchild=maxtasksperchild) as pool:
            for i,item in enumerate(pool.imap_unordered(_process_cif_task,tasks,chunksize=chunk),1):
                results.append(item)
                if i%25==0 or i==len(tasks): print(f"... processed {i}/{len(tasks)} models")
    results=sorted(results,key=lambda x:str(x.get("path","")).lower())

    frames: Dict[str,pd.DataFrame]={}
    consensus_by_scaffold={}
    group_tables=[]
    for scaffold in (SCAFFOLD_6CIT,SCAFFOLD_HCRM1):
        ref=references.get(scaffold)
        full=_assemble_permodel(results,scaffold)
        labels=list(ref.support_sites.values()) if ref else ["E529","K537","K560","T564","K568","E575"]
        if full.empty:
            per=pd.DataFrame(); cons=pd.DataFrame(); pmap=pd.DataFrame()
        else:
            cons_full=build_consensus_df(full,labels)
            cons,pmap=split_consensus_outputs(cons_full,labels)
            per=_display_permodel_generic(full)
        metadata = _group_metadata(results, scaffold)
        if not metadata.empty:
            group_tables.append(metadata)
        per = _attach_group_metadata(per, metadata)
        cons = _attach_group_metadata(cons, metadata)
        pmap = _attach_group_metadata(pmap, metadata)
        consensus_by_scaffold[scaffold]=cons
        prefix="6CIT" if scaffold==SCAFFOLD_6CIT else "hCRM1"
        frames[f"{prefix}_PerModel"]=_rename_rmsd_columns(per,scaffold)
        frames[f"{prefix}_Consensus"]=_rename_rmsd_columns(cons,scaffold)
        frames[f"{prefix}_PocketMap"]=pmap
        if ref:
            pocket_df,support_df=_reference_tables(ref)
            frames[f"{prefix}_Pockets"]=pocket_df
            frames[f"{prefix}_PolarContacts"]=support_df

    frames["Cross_Scaffold"]=_cross_scaffold_table(
        consensus_by_scaffold.get(SCAFFOLD_6CIT,pd.DataFrame()),
        consensus_by_scaffold.get(SCAFFOLD_HCRM1,pd.DataFrame()),
    )
    frames["Prediction_Groups"] = pd.concat(group_tables, ignore_index=True) if group_tables else pd.DataFrame()
    log_rows=[]
    for item in results:
        d=item.get("detection") or {}
        log_rows.append({
            "Protein": item.get("protein"), "Model_Index": item.get("model_index"),
            "Prediction_Group_ID": item.get("group_id"),
            "Prediction_Group_Folder": item.get("group_folder"),
            "Prediction_Group_Prefix": item.get("group_prefix"),
            "Group_File_Label": item.get("group_file_label"),
            "Scaffold": item.get("scaffold"), "File": item.get("path"),
            "Chain_Count": d.get("chain_count"), "Chains": ",".join(d.get("chains",[]) or []),
            "Detection_Reason": d.get("reason"), "Verified": d.get("verified"),
            "6CIT_CRM1_Identity": (d.get("sequence_identity") or {}).get(SCAFFOLD_6CIT),
            "hCRM1_CRM1_Identity": (d.get("sequence_identity") or {}).get(SCAFFOLD_HCRM1),
            "Groove_Plot": item.get("plot_file"), "Schematic": item.get("schematic_file"),
            "Used_In_PerModel": item.get("used_in_permodel", False),
            "Duplicate_or_Exclusion_Note": item.get("duplicate_note"),
            "Error": item.get("error"), "Plot_Error": item.get("plot_error"),
        })
    frames["Run_Log"]=pd.DataFrame(log_rows)
    safe_to_excel_multi(frames,output_excel)
    retained = sum(bool(item.get("used_in_permodel")) for item in results)
    print(f"INFO: discovered={len(results)} retained={retained} excluded={len(results)-retained}")
    plot_errors = sum(bool(item.get("plot_error")) for item in results)
    if plot_errors:
        print(f"WARNING: {plot_errors} model(s) have plot errors; see Run_Log.")
    if retained != len(results):
        print("WARNING: some input models were excluded; see Run_Log and Prediction_Groups.")
    print(f"INFO: saved {output_excel}")
    if plots_dir: print(f"INFO: groove plots saved under {plots_dir}")


def _derive_available_references(reference_6cit: Optional[str], reference_3gjx: Optional[str]) -> Dict[str,ReferenceGeometry]:
    refs: Dict[str,ReferenceGeometry]={}
    if reference_6cit and os.path.exists(reference_6cit):
        refs[SCAFFOLD_6CIT]=derive_6cit_reference(reference_6cit)
    if reference_3gjx and os.path.exists(reference_3gjx):
        refs[SCAFFOLD_HCRM1]=derive_3gjx_reference(reference_3gjx)
    return refs


def _script_directory() -> str:
    return os.path.dirname(os.path.abspath(__file__))


def _resolve_reference(explicit: Optional[str], filename: str) -> Optional[str]:
    if explicit:
        return os.path.abspath(explicit)
    candidate=os.path.join(_script_directory(),filename)
    return candidate if os.path.exists(candidate) else None


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser=argparse.ArgumentParser(
        description=(
            "Unified CRM1/NES analysis for mixed AlphaFold 3 CRM1* (6CIT) and native hCRM1 models. "
            "Scaffold is auto-detected per CIF from chain count and verified against CRM1 reference sequence."
        )
    )
    source=parser.add_mutually_exclusive_group(required=False)
    source.add_argument("--root-folder",help="Root folder; 6CIT and hCRM1 model folders/files may be mixed")
    source.add_argument("--input-cif",help="Analyze one AF3 CIF")
    parser.add_argument("--reference-6cit",default=None,help="6CIT CIF (defaults to 6CIT.cif beside script)")
    parser.add_argument("--reference-3gjx",default=None,help="3GJX CIF (defaults to 3GJX.cif beside script)")
    parser.add_argument("--output",default=None,help="Output Excel workbook")
    parser.add_argument("--plots-dir",default=None,help="Groove-plot output directory")
    parser.add_argument("--scaffold",choices=["auto","6CIT","hCRM1"],default="auto",help="Auto-detect or force one scaffold")
    parser.add_argument("--workers",type=int,default=None)
    parser.add_argument("--cpu-fraction",type=float,default=0.75)
    parser.add_argument("--maxtasksperchild",type=int,default=50)
    parser.add_argument("--version",action="version",version=f"%(prog)s {__version__}")
    return parser.parse_args(argv)


def _interactive_root() -> str:
    try:
        from tkinter import Tk, filedialog
        root=Tk(); root.withdraw(); root.attributes("-topmost",True)
        folder=filedialog.askdirectory(title="Select folder containing AF3 CRM1 cargo models")
        root.destroy()
        return folder
    except Exception as exc:
        raise SystemExit(f"No --root-folder supplied and GUI folder chooser failed: {exc}")


def main(argv: Optional[Sequence[str]] = None) -> None:
    validate_release_configuration()
    args=parse_args(argv)
    root_folder=args.root_folder
    temp_single_root=None
    if not root_folder and not args.input_cif:
        root_folder=_interactive_root()
        if not root_folder: raise SystemExit("No input folder selected.")
    if args.input_cif:
        # Direct single-CIF mode always analyzes exactly the requested file, even
        # when its filename follows the canonical AF3 model_0...model_4 pattern.
        input_cif=os.path.abspath(args.input_cif)
        root_folder=os.path.dirname(input_cif) or os.getcwd()
        ref6=_resolve_reference(args.reference_6cit,DEFAULT_REFERENCE_6CIT_FILENAME)
        refh=_resolve_reference(args.reference_3gjx,DEFAULT_REFERENCE_3GJX_FILENAME)
        refs=_derive_available_references(ref6,refh)
        if not refs:
            raise SystemExit(
                "No reference structures found. Place 6CIT.cif and/or 3GJX.cif "
                "beside the script or pass --reference-6cit/--reference-3gjx."
            )
        detection=detect_scaffold(input_cif,refs,args.scaffold)
        scaffold=detection.get("scaffold")
        if not scaffold:
            raise SystemExit(detection.get("reason","Unable to determine scaffold"))
        ref=refs.get(scaffold)
        if ref is None:
            raise SystemExit(f"Reference structure for {scaffold} is not available")
        result=_analyze_detected_model(input_cif,scaffold,ref)
        out=args.output or os.path.join(root_folder,"NES_CRM1_single_model.xlsx")
        plotdir=args.plots_dir or os.path.join(root_folder,DEFAULT_UNIFIED_PLOTS_DIR)
        os.makedirs(plotdir,exist_ok=True)
        protein=compact_protein_label(input_cif)
        model_index=model_index_from_filename(os.path.basename(input_cif))
        idx=int(model_index) if model_index is not None and 0 <= int(model_index) <= 4 else 0
        fields=_selected_to_model_fields(result,ref)
        row={"File":_file_label(protein,scaffold)}
        for k,v in fields.items(): row[f"Model_{idx}_{k}"]=v
        if result.get("selected"):
            pdir=os.path.join(plotdir,scaffold,protein); os.makedirs(pdir,exist_ok=True)
            save_groove_map_png(
                os.path.join(pdir,f"{protein}_{scaffold}_model_{idx}_selected.png"),
                result["selected"],result["groove_by_number"],result["support_sites"],
                f"{protein} | {scaffold} | model {idx}",
            )
            save_pocket_schematic_png(
                os.path.join(pdir,f"{protein}_{scaffold}_model_{idx}_selected_schematic.png"),
                result["selected"],
                f"{protein} | {scaffold} | model {idx}",
            )
        full=pd.DataFrame([row]); labels=list(ref.support_sites.values())
        cons_full=build_consensus_df(full,labels); cons,pmap=split_consensus_outputs(cons_full,labels)
        safe_to_excel_multi(
            {
                f"{scaffold}_PerModel":_rename_rmsd_columns(_display_permodel_generic(full),scaffold),
                f"{scaffold}_Consensus":_rename_rmsd_columns(cons,scaffold),
                f"{scaffold}_PocketMap":pmap,
            },
            out,
        )
        print(f"INFO: detected scaffold {scaffold} ({detection.get('reason')})")
        print(f"INFO: saved {out}")
        print(f"INFO: groove plots saved under {plotdir}")
        return

    root_folder=os.path.abspath(root_folder)
    reference_6cit=_resolve_reference(args.reference_6cit,DEFAULT_REFERENCE_6CIT_FILENAME)
    reference_3gjx=_resolve_reference(args.reference_3gjx,DEFAULT_REFERENCE_3GJX_FILENAME)
    references=_derive_available_references(reference_6cit,reference_3gjx)
    if not references:
        raise SystemExit("No reference structures found. Place 6CIT.cif and/or 3GJX.cif beside the script or pass --reference-6cit/--reference-3gjx.")
    output=args.output or os.path.join(root_folder,DEFAULT_UNIFIED_WORKBOOK)
    plots=args.plots_dir or os.path.join(root_folder,DEFAULT_UNIFIED_PLOTS_DIR)
    print(f"INFO: {PROGRAM_NAME} {__version__} | scoring schema {SCORING_SCHEMA_VERSION} | classification schema {CLASSIFICATION_SCHEMA_VERSION}")
    print("INFO: loaded references: "+", ".join(sorted(references)))
    run_unified_batch(root_folder,output,references,plots,args.scaffold,args.workers,args.cpu_fraction,args.maxtasksperchild)


if __name__ == "__main__":
    mp.freeze_support()
    main()
