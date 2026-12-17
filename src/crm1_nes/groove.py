"""Groove map presentation, preserving the RC1.4 contact and position calculations."""
from typing import Any, Dict
from . import NES_CRM1_AIO_v3_0_RC1_4_Manuscript as _engine
from .p0_policy import is_supplemental_display_p0
from .schematic import pocket_box_style, display_pocket_item

# Reuse the original constants and contact helpers, without replacing them.
plt = _engine.plt
ALL_POCKETS = _engine.ALL_POCKETS
residue_id_int = _engine.residue_id_int
atom_distance = _engine.atom_distance
heavy_atoms = _engine.heavy_atoms
GROOVE_CUTOFF = _engine.GROOVE_CUTOFF
SUPPORT_CUTOFF = _engine.SUPPORT_CUTOFF
three_to_one_safe = _engine.three_to_one_safe
NES_HYDROPHOBICS = _engine.NES_HYDROPHOBICS
RELAXED_AT = _engine.RELAXED_AT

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
    supplemental = is_supplemental_display_p0(candidate)
    for pocket in ALL_POCKETS:
        item = display_pocket_item(candidate, pocket)
        if not item:
            continue
        row, x = pocket_to_row[pocket], item["residue_number"]
        fill, text_color, edge, linestyle = pocket_box_style(item, pocket, supplemental)
        ax.add_patch(
            plt.Rectangle(
                (x - 0.5, row - 0.5),
                1,
                1,
                facecolor=fill,
                edgecolor=edge,
                linestyle=linestyle,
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
    legend = ("blue box = canonical hydrophobic anchor\n"
              "orange box = relaxed A/T anchor\n"
              "light blue box = supplemental P0 (≥1.5 Å)\n"
              "dashed gray box = proximal non-anchor\n"
              "small blue/orange square = Phi or A/T residue in window\n"
              "shaded band = CRM1 groove-contact density\n"
              "tick = near homologous CRM1 polar-contact site")
    ax.text(xmax + 0.9, len(ALL_POCKETS) - 0.1, legend, va="top", fontsize=8)
    fig.tight_layout()
    fig.savefig(out_png_path, dpi=180, bbox_inches="tight")
    plt.close(fig)

