"""Presentation-only renderer ported from the approved RC1.5 schematic.

Reads RC1.4 candidate fields without modifying any values.
"""
from typing import Any, Dict
from . import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as _engine

from .p0_policy import is_supplemental_display_p0

plt = _engine.plt
ALL_POCKETS = _engine.ALL_POCKETS
_occupancy_color = _engine._occupancy_color


def display_pocket_item(candidate, pocket):
    """Read the engine's classification register, not a new geometric rule.

    A classification assignment takes precedence over the legacy proximity map.
    The latter is shown only as a non-anchor proximity observation. Neither is
    modified in the candidate or workbook. Older display fixtures without the
    register retain their existing eligibility flags.
    """
    physical = candidate.get("physical_occupancy", {}).get(pocket)
    register = candidate.get("classification_occupancy")
    if register is None:
        return physical
    assigned = register.get(pocket)
    if assigned:
        return dict(assigned, classification_eligible=True,
                    occupancy_type="Relaxed A/T" if assigned["aa"] in {"A", "T"}
                    else "Strict hydrophobic Phi")
    return dict(physical, classification_eligible=False) if physical else None


def pocket_box_style(item, pocket, supplemental):
    """Shared visual mapping only; never modifies the assigned pocket data."""
    is_non_anchor = bool(item and not item.get("classification_eligible"))
    fill, text_color = _occupancy_color(item)
    if is_non_anchor:
        fill, text_color = "none", "#64748B"
    if pocket == "P0" and supplemental:
        fill, text_color = "#BBDCF4", "#173D63"
    return (fill, text_color,
            "#94A3B8" if is_non_anchor else "#111827",
            "--" if is_non_anchor else "-")


def save_pocket_schematic_png(out_png_path: str, candidate: Dict[str, Any], title: str) -> None:
    occupancy = candidate.get("physical_occupancy", {})
    fig, ax = plt.subplots(figsize=(11.5, 4.15))
    ax.set_xlim(-0.65, 4.65); ax.set_ylim(-2.1, 1.45); ax.axis("off")
    supplemental = is_supplemental_display_p0(candidate)
    for idx, pocket in enumerate(ALL_POCKETS):
        item = display_pocket_item(candidate, pocket)
        is_anchor = bool(item and item.get("classification_eligible"))
        fill, text_color, edge, linestyle = pocket_box_style(item, pocket, supplemental)
        weak_p0 = pocket == "P0" and supplemental
        label = f"{item['aa']}{item['residue_number']}" if item else "empty"
        distance = f"{item['distance_A']:.2f} Å" if item else ""
        role = (
            "class anchor"
            if is_anchor
            else ("non-anchor" if item else "")
        )
        if weak_p0:
            role = "supplemental P0"
        ax.add_patch(
            plt.Rectangle(
                (idx - 0.42, 0.05),
                0.84,
                0.92,
                facecolor=fill,
                edgecolor=edge,
                linestyle=linestyle,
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
        f"{direction.title()} reference-pocket proximity map: "
        f"{candidate.get('Physical_Pocket_Occupancy', '')}",
        ha="center",
        va="center",
        fontsize=10,
    )
    register = str(candidate.get("Classification_Pocket_Engagement", ""))
    if supplemental:
        register = " | ".join(x for x in register.split(" | ") if not x.startswith("P0:"))
    ax.text(
        2.0,
        -1.35,
        ("Class-defining core: " if supplemental else "Classification anchors: ") + register,
        ha="center",
        va="center",
        fontsize=10,
        fontweight="bold",
    )
    ax.text(
        2.0,
        -1.72,
        "Distances (Å): residue side-chain centroid to pocket centroid "
        "(Cα if no side-chain atoms).",
        ha="center",
        va="center",
        fontsize=9,
    )
    ax.set_title(title, fontsize=12, pad=10)
    fig.tight_layout(); fig.savefig(out_png_path, dpi=180, bbox_inches="tight"); plt.close(fig)
