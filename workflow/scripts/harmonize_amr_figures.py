#!/usr/bin/env python3
"""Figure export for HarmonizeAMR.

Figure module version: 2.5.0 (2026-09-10)

This module contains rendering code only. Figure-specific data preparation
(class grouping, determinant rows and AMR profile matrices) lives in
``harmonize_amr_figure_data.py`` and is called explicitly by
``harmonize_amr.py`` before this renderer is invoked.

The module creates the two existing combined figures plus one additional
multi-page PDF, ``amr_by_antibiotic_class.pdf``. Each page of that PDF contains
only one antibiotic class with a PDF-oriented layout that keeps panel titles,
source labels, scales, and profile labels separated for easier reading.

Version: 2.5.0
"""

import logging
import os
import tempfile
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple


# Keep this version independent from the core integration version.  It allows
# figure-only changes to be tracked without implying a change to the biological
# integration algorithm in ``integrate_amr_hits.py``.
FIGURE_MODULE_VERSION = "2.5.0"
FIGURE_MODULE_RELEASE_DATE = "2026-09-10"
__version__ = FIGURE_MODULE_VERSION


class FigureExportError(RuntimeError):
    """Raised when the optional figure export cannot be created safely."""


WEBP_MAX_DIMENSION = 16383


# =============================================================================
# SAVE A MATPLOTLIB FIGURE ATOMICALLY, DOWNSCALING OVERSIZED WEBP PREVIEWS
# =============================================================================
# Purpose:
#     Save a matplotlib figure atomically, downscaling oversized WebP previews.
#
#     PDF remains the publication-quality output.  WebP is an HTML/report
#     preview and must never invalidate a successful HarmonizeAMR analysis
#     merely because the overview exceeds libwebp's 16,383-pixel dimension
#     limit.
#
#     Writes each matplotlib artifact through a temporary file. WebP previews
#     are downscaled when needed to respect encoder dimension limits without
#     affecting publication-quality PDF output.
#
# Inputs:
#     fig (object): input used by this operation.
#     path (Path): filesystem path operated on by the function.
#     force (bool): whether an existing output may be replaced.
#     dpi (int): input used by this operation.
#
# Returns:
#     None.
#
# Module boundary:
#     Rendering-only layer; it consumes prepared figure data and must not
#     reinterpret the underlying AMR biology.
# =============================================================================
def save_figure_atomic(fig: object, path: Path, force: bool, dpi: int = 150) -> None:
    """Save a matplotlib figure atomically, downscaling oversized WebP previews.

    PDF remains the publication-quality output.  WebP is an HTML/report preview
    and must never invalidate a successful HarmonizeAMR analysis merely because
    the overview exceeds libwebp's 16,383-pixel dimension limit.
    """

    if path.exists() and not force:
        raise FigureExportError(
            f"Output already exists: {path}; use --force to replace it"
        )

    path.parent.mkdir(parents=True, exist_ok=True)
    suffix = (path.suffix or ".png").lower()
    save_dpi = dpi
    save_bbox: Optional[str] = "tight"

    if suffix == ".webp":
        width_in, height_in = fig.get_size_inches()
        width_px = int(round(float(width_in) * dpi))
        height_px = int(round(float(height_in) * dpi))
        safe_limit = WEBP_MAX_DIMENSION - 256
        if width_px > safe_limit or height_px > safe_limit:
            safe_dpi = int(min(
                safe_limit / max(float(width_in), 1e-9),
                safe_limit / max(float(height_in), 1e-9),
            ))
            save_dpi = max(1, min(dpi, safe_dpi))
            save_bbox = None
            logging.warning(
                "WebP preview '%s' would be %d x %d pixels at %d dpi; "
                "reducing preview resolution to %d dpi. PDF output is unaffected.",
                path.name, width_px, height_px, dpi, save_dpi,
            )

    with tempfile.NamedTemporaryFile(
        dir=path.parent, suffix=suffix, delete=False
    ) as handle:
        temp_path = Path(handle.name)

    save_options: Dict[str, object] = {}
    if suffix == ".webp":
        save_options["pil_kwargs"] = {"lossless": True, "method": 6}

    try:
        fig.savefig(
            temp_path,
            dpi=save_dpi,
            bbox_inches=save_bbox,
            facecolor="white",
            **save_options,
        )
        os.replace(temp_path, path)
    except Exception as exc:
        temp_path.unlink(missing_ok=True)
        if suffix == ".webp" and (
            "webp limit" in str(exc).lower()
            or "encoding error 5" in str(exc).lower()
            or "16383" in str(exc)
        ):
            # A tight bounding box or backend-specific padding can still make
            # the encoded canvas larger than estimated. Retry once at a more
            # conservative resolution with no tight-bbox expansion.
            retry_dpi = max(1, int(save_dpi * 0.90))
            with tempfile.NamedTemporaryFile(
                dir=path.parent, suffix=suffix, delete=False
            ) as retry_handle:
                retry_path = Path(retry_handle.name)
            try:
                fig.savefig(
                    retry_path, dpi=retry_dpi, bbox_inches=None,
                    facecolor="white", **save_options,
                )
                os.replace(retry_path, path)
                logging.warning(
                    "WebP preview '%s' required a second downscale to %d dpi.",
                    path.name, retry_dpi,
                )
                return
            except Exception as retry_exc:
                retry_path.unlink(missing_ok=True)
                raise FigureExportError(
                    f"Failed to save WebP preview '{path.name}' even after safe downscaling: {retry_exc}"
                ) from retry_exc
        raise FigureExportError(f"Failed to save figure '{path.name}': {exc}") from exc


# =============================================================================
# RETURN FILE EXTENSIONS FOR THE TWO SINGLE-PAGE COMBINED FIGURES
# =============================================================================
# Purpose:
#     Return file extensions for the two single-page combined figures.
#
#     Translates the configured figure-format mode into the exact extensions
#     generated for single-page figures.
#
# Inputs:
#     figure_format (str): configured set of figure file formats.
#
# Returns:
#     List[str].
#
# Module boundary:
#     Rendering-only layer; it consumes prepared figure data and must not
#     reinterpret the underlying AMR biology.
# =============================================================================
def figure_extensions(figure_format: str) -> List[str]:
    """Return file extensions for the two single-page combined figures."""

    if figure_format == "pdf":
        return ["pdf"]
    if figure_format == "webp-pdf":
        return ["pdf", "webp"]
    if figure_format == "webp-pdf-png":
        return ["pdf", "webp", "png"]
    raise FigureExportError(f"Unsupported figure format: {figure_format}")


# =============================================================================
# RETURN AN EXPLICIT, PUBLICATION-SAFE PAGE FOR AN ALL-NEGATIVE COHORT
# =============================================================================
# Purpose:
#     Return an explicit, publication-safe page for an all-negative cohort.
#
#     Ensures an all-negative cohort still produces an explicit auditable figure
#     rather than an empty or failed artifact.
#
# Inputs:
#     title (str): input used by this operation.
#     sample_count (int): input used by this operation.
#
# Returns:
#     object.
#
# Module boundary:
#     Rendering-only layer; it consumes prepared figure data and must not
#     reinterpret the underlying AMR biology.
# =============================================================================
def build_empty_result_figure(title: str, sample_count: int) -> object:
    """Return an explicit, publication-safe page for an all-negative cohort."""

    import matplotlib.pyplot as plt

    fig, axis = plt.subplots(figsize=(8.2, 4.8), facecolor="white")
    axis.axis("off")
    axis.text(
        0.5,
        0.58,
        "No AMR determinants detected",
        ha="center",
        va="center",
        fontsize=18,
        fontweight="bold",
        color="#302A25",
        transform=axis.transAxes,
    )
    axis.text(
        0.5,
        0.43,
        f"Validated cohort: {sample_count} sample{'s' if sample_count != 1 else ''}",
        ha="center",
        va="center",
        fontsize=11,
        color="#6E6257",
        transform=axis.transAxes,
    )
    axis.text(
        0.5,
        0.32,
        "The figure is intentionally nonempty so a zero-hit analysis remains auditable.",
        ha="center",
        va="center",
        fontsize=9,
        color="#6E6257",
        transform=axis.transAxes,
    )
    fig.suptitle(
        title,
        x=0.06,
        y=0.94,
        ha="left",
        fontsize=14,
        fontweight="bold",
        color="#302A25",
    )
    fig.subplots_adjust(left=0.06, right=0.94, top=0.86, bottom=0.10)
    return fig

# =============================================================================
# CREATE AN UPSET-LIKE VIEW OF ALL OBSERVED DATABASE SUPPORT PATTERNS
# =============================================================================
# Purpose:
#     Create an UpSet-like view of all observed database support patterns.
#
#     The upper panel gives counts across all integrated AMR determinants
#     (interval loci plus integrated variants). The lower membership panel shows
#     which sources form each pattern. No observed pattern is truncated. The
#     layout is intentionally a little more compact than the original so the
#     database/source labels do not dominate the page.
#
#     Renders source-combination counts and source membership for every observed
#     support pattern using the already computed reporting summary.
#
# Inputs:
#     pattern_rows (Sequence[Mapping[str, object]]): input used by this
#         operation.
#     all_sources (Sequence[str]): input used by this operation.
#     output_dir (Path): destination directory for generated artifacts.
#     figure_format (str): configured set of figure file formats.
#     force (bool): whether an existing output may be replaced.
#
# Returns:
#     List[str].
#
# Module boundary:
#     Rendering-only layer; it consumes prepared figure data and must not
#     reinterpret the underlying AMR biology.
# =============================================================================
def plot_support_patterns(
    pattern_rows: Sequence[Mapping[str, object]],
    all_sources: Sequence[str],
    output_dir: Path,
    figure_format: str,
    force: bool,
) -> List[str]:
    """Create an UpSet-like view of all observed database support patterns.

    The upper panel gives counts across all integrated AMR determinants
    (interval loci plus integrated variants). The lower membership panel shows
    which sources form each pattern. No observed pattern is truncated.
    The layout is intentionally a little more compact than the original so the
    database/source labels do not dominate the page.
    """

    import matplotlib.pyplot as plt

    patterns = [str(row["supporting_sources"]) for row in pattern_rows]
    counts = [int(row["integrated_determinant_count"]) for row in pattern_rows]
    sources = list(all_sources)

    def _build_support_patterns_figure(show_title: bool) -> object:
        """Construct one in-memory support-pattern figure for a requested title mode.

        The caller rebuilds the figure per output extension so WebP previews can
        omit the overall title while PDF/PNG retain publication context.
        """
        width = max(8.2, 0.50 * len(patterns) + 2.4)
        height = max(4.4, 2.9 + 0.24 * len(sources))

        fig = plt.figure(figsize=(width, height), facecolor="white")
        grid = fig.add_gridspec(
            2,
            1,
            height_ratios=[2.6, max(1.10, 0.24 * len(sources))],
            hspace=0.02,
        )
        bar_ax = fig.add_subplot(grid[0])
        matrix_ax = fig.add_subplot(grid[1], sharex=bar_ax)
        x_values = list(range(len(patterns)))

        bar_ax.bar(x_values, counts, color="#E97718", width=0.70)
        bar_ax.set_ylabel("Integrated AMR determinants", fontsize=8)
        if show_title:
            bar_ax.set_title(
                "Database support for integrated AMR determinants",
                loc="left",
                fontweight="bold",
                fontsize=10,
                pad=5,
            )
        bar_ax.grid(axis="y", color="#DED4C8", linewidth=0.6, alpha=0.8)
        # Explicitly remove any shared-x tick labels from the top bar panel.
        bar_ax.tick_params(axis="x", bottom=False, labelbottom=False, length=0)
        bar_ax.tick_params(axis="y", labelsize=7, length=0)
        for side in ("top", "right"):
            bar_ax.spines[side].set_visible(False)
        if len(patterns) <= 45:
            for x_value, count in zip(x_values, counts):
                bar_ax.text(
                    x_value,
                    count,
                    str(count),
                    ha="center",
                    va="bottom",
                    fontsize=6.0,
                    color="#4A4034",
                )

        for x_value, pattern in enumerate(patterns):
            members = {part.strip() for part in pattern.split("|") if part.strip()}
            member_rows = [index for index, source in enumerate(sources) if source in members]
            if member_rows:
                matrix_ax.plot(
                    [x_value, x_value],
                    [min(member_rows), max(member_rows)],
                    color="#887662",
                    linewidth=1.1,
                )
            for source_index, source in enumerate(sources):
                active = source in members
                matrix_ax.scatter(
                    x_value,
                    source_index,
                    s=24 if active else 9,
                    color="#493F35" if active else "#DED4C8",
                    zorder=3,
                )

        matrix_ax.set_yticks(range(len(sources)))
        matrix_ax.set_yticklabels(sources, fontsize=6.4)
        matrix_ax.set_xticks(x_values)
        matrix_ax.set_xticklabels(
            [str(row["pattern_id"]) for row in pattern_rows],
            rotation=90,
            fontsize=6.2,
        )
        matrix_ax.set_xlabel("Observed support pattern", fontsize=8, labelpad=4)
        matrix_ax.invert_yaxis()
        for side in ("top", "right", "left"):
            matrix_ax.spines[side].set_visible(False)
        matrix_ax.tick_params(axis="y", length=0)
        matrix_ax.tick_params(axis="x", length=0, pad=1)
        matrix_ax.grid(axis="x", color="#F0E9E1", linewidth=0.4)

        longest_source = max((len(source) for source in sources), default=0)
        left_margin = min(0.30, max(0.14, (1.05 + 0.052 * longest_source) / width))
        bottom_margin = min(0.24, max(0.13, 1.10 / height))
        fig.subplots_adjust(
            left=left_margin,
            right=0.992,
            top=0.945 if show_title else 0.985,
            bottom=bottom_margin,
        )
        return fig

    created: List[str] = []
    for extension in figure_extensions(figure_format):
        show_title = extension.lower() != "webp"
        fig = _build_support_patterns_figure(show_title=show_title)
        path = output_dir / f"database_support_patterns.{extension}"
        save_figure_atomic(fig, path, force, dpi=150 if extension == "png" else 120)
        created.append(path.name)
        plt.close(fig)
    return created

# =============================================================================
# CREATE A ONE-PAGE OVERVIEW USING UNIQUE AMR PROFILES AS COLUMNS
# =============================================================================
# Purpose:
#     Create a one-page overview using unique AMR profiles as columns.
#
#     Samples with identical displayed determinant presence/absence patterns are
#     represented by one profile column. A bar aligned above each profile shows
#     how many samples it represents. This keeps the figure readable for large
#     cohorts while retaining every sample quantitatively and with profile IDs
#     retained in ``integrated_loci.tsv``.
#
#     Renders determinant prevalence, database support and AMR profile
#     presence/absence in one aligned cohort overview.
#
# Inputs:
#     row_entries (Sequence[Mapping[str, object]]): prepared figure row
#         structures.
#     profiles (Sequence[Mapping[str, object]]): prepared AMR profile
#         records.
#     sample_names (Sequence[str]): validated cohort sample identifiers.
#     all_sources (Sequence[str]): input used by this operation.
#     output_dir (Path): destination directory for generated artifacts.
#     figure_format (str): configured set of figure file formats.
#     force (bool): whether an existing output may be replaced.
#
# Returns:
#     List[str].
#
# Module boundary:
#     Rendering-only layer; it consumes prepared figure data and must not
#     reinterpret the underlying AMR biology.
# =============================================================================
def plot_amr_profile_overview(
    row_entries: Sequence[Mapping[str, object]],
    profiles: Sequence[Mapping[str, object]],
    sample_names: Sequence[str],
    all_sources: Sequence[str],
    output_dir: Path,
    figure_format: str,
    force: bool,
) -> List[str]:
    """Create a one-page overview using unique AMR profiles as columns.

    Samples with identical displayed determinant presence/absence patterns are
    represented by one profile column. A bar aligned above each profile shows
    how many samples it represents. This keeps the figure readable for large
    cohorts while retaining every sample quantitatively and with profile IDs retained in ``integrated_loci.tsv``.
    """

    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap
    from matplotlib.ticker import MaxNLocator

    samples = list(sample_names)
    sources = list(all_sources)
    row_entries = list(row_entries)
    profiles = list(profiles)
    if not row_entries or not profiles:
        created: List[str] = []
        for extension in figure_extensions(figure_format):
            fig = build_empty_result_figure(
                "AMR profile overview", len(samples)
            )
            path = output_dir / f"amr_profile_overview.{extension}"
            save_figure_atomic(
                fig, path, force, dpi=150 if extension == "png" else 120
            )
            created.append(path.name)
            plt.close(fig)
        return created

    source_index = {source: index for index, source in enumerate(sources)}
    row_heights = np.array(
        [0.44 if row["kind"] == "class" else 1.0 for row in row_entries],
        dtype=float,
    )
    row_edges = np.concatenate(([0.0], np.cumsum(row_heights)))
    row_centers = (row_edges[:-1] + row_edges[1:]) / 2
    total_height = float(row_edges[-1])
    row_count = len(row_entries)

    positive_counts = np.zeros(row_count, dtype=float)
    source_support = np.full((row_count, len(sources)), np.nan, dtype=float)
    profile_presence = np.full((row_count, len(profiles)), np.nan, dtype=float)
    labels: List[str] = []
    class_rows: List[int] = []
    determinant_number = 0
    for row_number, row in enumerate(row_entries):
        if row["kind"] == "class":
            labels.append(str(row["label"]))
            class_rows.append(row_number)
            continue
        labels.append("  " + str(row["determinant"]))
        positive_counts[row_number] = len(set(row["samples"]).intersection(samples))
        profile_presence[row_number, :] = [
            int(profile["vector"][determinant_number]) for profile in profiles
        ]
        locus_count = max(1, int(row["locus_count"]))
        source_support[row_number, :] = 0
        for source, count in row["source_counts"].items():
            if source in source_index:
                source_support[row_number, source_index[source]] = int(count) / locus_count
        determinant_number += 1

    # Keep the left bar plot and the database-support heatmap slightly narrower
    # so the profile panel gets more horizontal space without widening the full
    # figure excessively.
    count_width = 4.9
    source_width = max(3.1, 0.34 * len(sources) + 0.7)
    profile_width = max(8.6, 0.33 * len(profiles) + 1.1)
    figure_width = count_width + source_width + profile_width
    figure_height = max(10.0, 3.8 + 0.25 * total_height)
    fig = plt.figure(figsize=(figure_width, figure_height), facecolor="white")
    grid = fig.add_gridspec(
        2,
        3,
        # Give the profile-count bar plot a little more vertical space so the
        # bars are easier to read.
        height_ratios=[1.60, max(6.0, total_height)],
        width_ratios=[count_width, source_width, profile_width],
        hspace=0.055,
        wspace=0.045,
    )
    blank_count_ax = fig.add_subplot(grid[0, 0])
    blank_source_ax = fig.add_subplot(grid[0, 1])
    profile_count_ax = fig.add_subplot(grid[0, 2])
    count_ax = fig.add_subplot(grid[1, 0])
    source_ax = fig.add_subplot(grid[1, 1], sharey=count_ax)
    profile_ax = fig.add_subplot(grid[1, 2], sharey=count_ax, sharex=profile_count_ax)
    blank_count_ax.axis("off")
    blank_source_ax.axis("off")

    profile_centers = np.arange(len(profiles)) + 0.5
    profile_sizes = np.array([int(profile["sample_count"]) for profile in profiles])
    profile_count_ax.bar(
        profile_centers,
        profile_sizes,
        width=0.82,
        color="#8B7965",
        edgecolor="none",
    )
    profile_count_ax.set_xlim(0, len(profiles))
    profile_count_ax.set_ylim(0, max(profile_sizes) * 1.24)
    profile_count_ax.set_ylabel("Samples", fontsize=8)
    profile_count_ax.set_title("Samples per profile", fontweight="bold", fontsize=10)
    profile_count_ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    profile_count_ax.tick_params(axis="x", bottom=False, labelbottom=False)
    profile_count_ax.tick_params(axis="y", labelsize=7, length=0)
    profile_count_ax.grid(axis="y", color="#E5DDD4", linewidth=0.5, alpha=0.75)
    for center, value in zip(profile_centers, profile_sizes):
        profile_count_ax.text(
            center,
            value + max(profile_sizes) * 0.025,
            str(int(value)),
            ha="center",
            va="bottom",
            fontsize=6.5,
            color="#4A4034",
        )
    for side in ("top", "right", "left"):
        profile_count_ax.spines[side].set_visible(False)

    bar_heights = np.array(
        [0 if row["kind"] == "class" else 0.70 for row in row_entries]
    )
    count_ax.barh(
        row_centers,
        positive_counts,
        height=bar_heights,
        color="#E97718",
        edgecolor="none",
    )
    count_ax.set_yticks(row_centers)
    count_ax.set_yticklabels(labels, fontsize=8.0)
    count_ax.set_ylim(total_height, 0)
    count_axis_limit = max(1.0, float(np.nanmax(positive_counts))) + 0.35
    count_ax.set_xlim(0, count_axis_limit)
    count_ax.set_xlabel("Positive samples (n)", fontsize=9)
    count_ax.set_title("Gene distribution", loc="left", fontweight="bold", fontsize=11)
    count_ax.grid(axis="x", color="#E5DDD4", linewidth=0.55, alpha=0.85)
    count_ax.tick_params(axis="both", labelsize=8, length=0)
    count_ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    for row_number, value in enumerate(positive_counts):
        if value:
            count_ax.text(
                value + max(0.08, len(samples) * 0.0015),
                row_centers[row_number],
                str(int(value)),
                va="center",
                ha="left",
                fontsize=7.2,
                color="#4A4034",
            )
    for row_number in class_rows:
        tick = count_ax.get_yticklabels()[row_number]
        tick.set_fontweight("bold")
        tick.set_color("#A94C08")
        tick.set_fontsize(8.3)

    database_cmap = LinearSegmentedColormap.from_list(
        "harmonize_amr_profile_database_support",
        ["#FFFFFF", "#D9CABB", "#8B7965", "#4A4034"],
    )
    database_mesh = source_ax.pcolormesh(
        np.arange(len(sources) + 1),
        row_edges,
        np.ma.masked_invalid(source_support),
        cmap=database_cmap,
        vmin=0,
        vmax=1,
        shading="flat",
    )
    source_ax.set_xlim(0, len(sources))
    source_ax.set_ylim(total_height, 0)
    source_ax.set_xticks(np.arange(len(sources)) + 0.5)
    source_ax.set_xticklabels(sources, rotation=58, ha="right", fontsize=7.2)
    source_ax.tick_params(axis="y", left=False, labelleft=False)
    source_ax.tick_params(axis="x", length=0)
    source_ax.set_title("Database support", fontweight="bold", fontsize=11)
    database_colorbar_axis = source_ax.inset_axes([0.0, -0.175, 1.0, 0.018])
    database_colorbar = fig.colorbar(
        database_mesh,
        cax=database_colorbar_axis,
        orientation="horizontal",
    )
    database_colorbar.set_ticks([0, 0.5, 1])
    database_colorbar.set_ticklabels(["None", "Some loci", "All loci"])
    database_colorbar.ax.tick_params(labelsize=6.8, length=0)
    database_colorbar.set_label("Share of loci supported", fontsize=8)

    presence_cmap = ListedColormap(["#FFFFFF", "#E97718"])
    presence_norm = BoundaryNorm([-0.5, 0.5, 1.5], presence_cmap.N)
    profile_ax.pcolormesh(
        np.arange(len(profiles) + 1),
        row_edges,
        np.ma.masked_invalid(profile_presence),
        cmap=presence_cmap,
        norm=presence_norm,
        shading="flat",
    )
    profile_ax.set_xlim(0, len(profiles))
    profile_ax.set_ylim(total_height, 0)
    profile_ax.set_xticks(profile_centers)
    profile_ax.set_xticklabels(
        [str(profile["profile_id"]) for profile in profiles],
        rotation=90,
        ha="center",
        va="top",
        fontsize=8.0,
    )
    profile_ax.set_xlabel("AMR profile", fontsize=9)
    profile_ax.tick_params(axis="x", length=0, pad=2)
    profile_ax.tick_params(axis="y", left=False, labelleft=False)
    profile_ax.set_title(
        f"Observed profiles (n={len(profiles)})",
        fontweight="bold",
        fontsize=11,
    )

    for axis in (count_ax, source_ax, profile_ax):
        for row_number in class_rows:
            axis.axhspan(
                row_edges[row_number],
                row_edges[row_number + 1],
                color="white",
                zorder=4,
            )
        for side in ("top", "right", "left"):
            axis.spines[side].set_visible(False)
    source_ax.spines["bottom"].set_visible(False)
    profile_ax.spines["bottom"].set_visible(False)

    # The user requested that the overall title and descriptive subtitle be
    # omitted from this figure. The panel titles remain because they provide
    # the local context needed to interpret each subplot.
    bottom_margin = min(0.25, max(0.18, 2.45 / figure_height))
    fig.subplots_adjust(
        left=min(0.31, max(0.18, 4.35 / figure_width)),
        right=0.995,
        top=0.965,
        bottom=bottom_margin,
    )

    fig.canvas.draw()
    panel_boxes = [axis.get_position() for axis in (count_ax, source_ax, profile_ax)]
    if (
        max(box.y0 for box in panel_boxes) - min(box.y0 for box in panel_boxes) > 1e-4
        or max(box.y1 for box in panel_boxes) - min(box.y1 for box in panel_boxes) > 1e-4
    ):
        plt.close(fig)
        raise FigureExportError("AMR profile figure panels are not vertically aligned")

    created: List[str] = []
    for extension in figure_extensions(figure_format):
        path = output_dir / f"amr_profile_overview.{extension}"
        save_figure_atomic(fig, path, force, dpi=190 if extension in {"png", "webp"} else 150)
        created.append(path.name)
    plt.close(fig)
    return created


# =============================================================================
# RETURN ONE DETERMINANT BLOCK PER ANTIBIOTIC-CLASS MEMBERSHIP
# =============================================================================
# Purpose:
#     Return one determinant block per antibiotic-class membership.
#
#     The all-class overview contains each determinant exactly once.  A
#     determinant may nevertheless belong to several antibiotic classes.  For
#     the dedicated class PDF, the same determinant row is therefore referenced
#     on every relevant class page while keeping the *same* ``_profile_index``.
#     This does not create extra biological detections or alter AMR profile
#     vectors.
#
#     Reuses determinant rows on every relevant class page of the detailed PDF
#     without creating new detections or changing the global profile index.
#
# Inputs:
#     row_entries (Sequence[Mapping[str, object]]): prepared figure row
#         structures.
#
# Returns:
#     List[Tuple[str, List[Dict[str, object]]]].
#
# Module boundary:
#     Rendering-only layer; it consumes prepared figure data and must not
#     reinterpret the underlying AMR biology.
# =============================================================================
def split_rows_by_antibiotic_class(
    row_entries: Sequence[Mapping[str, object]],
) -> List[Tuple[str, List[Dict[str, object]]]]:
    """Return one determinant block per antibiotic-class membership.

    The all-class overview contains each determinant exactly once.  A determinant
    may nevertheless belong to several antibiotic classes.  For the dedicated
    class PDF, the same determinant row is therefore referenced on every
    relevant class page while keeping the *same* ``_profile_index``.  This does
    not create extra biological detections or alter AMR profile vectors.
    """

    determinant_rows: List[Dict[str, object]] = []
    determinant_index = 0
    for entry in row_entries:
        if entry.get("kind") != "determinant":
            continue
        copied = dict(entry)
        copied["_profile_index"] = determinant_index
        determinant_rows.append(copied)
        determinant_index += 1

    by_class: Dict[str, List[Dict[str, object]]] = {}
    first_seen: Dict[str, int] = {}

    for row_number, row in enumerate(determinant_rows):
        memberships = row.get("classes") or ()
        if isinstance(memberships, str):
            memberships = tuple(
                part.strip() for part in memberships.split(";") if part.strip()
            )
        memberships = tuple(memberships) or (str(row.get("class", "No class annotation")) or "No class annotation",)

        for class_name in memberships:
            class_name = str(class_name).strip() or "No class annotation"
            by_class.setdefault(class_name, []).append(dict(row))
            first_seen.setdefault(class_name, row_number)

    def class_rank(name: str) -> int:
        """Return the renderer's stable ordering rank for antibiotic-class pages.

        This ordering affects page presentation only; class membership was already
        determined upstream in ``harmonize_amr_figure_data.py``.
        """
        normalized = name.casefold()
        if "beta-lactam" in normalized:
            return 10
        if "aminoglycoside" in normalized:
            return 20
        if "streptothricin" in normalized:
            return 25
        if any(term in normalized for term in (
            "macrolide", "lincosamide", "streptogramin", "oxazolidinone",
            "phenicol", "pleuromutilin",
        )):
            return 30
        if "fluoroquinolone" in normalized:
            return 40
        if normalized == "quinolone" or "quinolone" in normalized:
            return 41
        if "tetracycline" in normalized:
            return 50
        if "glycopeptide" in normalized:
            return 60
        if "nitroimidazole" in normalized:
            return 70
        if "fusidane" in normalized:
            return 80
        if name == "No class annotation":
            return 1000
        return 900

    pages: List[Tuple[str, List[Dict[str, object]]]] = []
    for class_name in sorted(
        by_class,
        key=lambda name: (class_rank(name), first_seen[name], name.casefold()),
    ):
        pages.append((class_name, by_class[class_name]))
    return pages

# =============================================================================
# RELEVANT PROFILES FOR CLASS
# =============================================================================
# Purpose:
#     Return global AMR profiles that contain at least one determinant on a
#     page.
#
#     Profiles with no determinant from the current antibiotic class would
#     create completely empty columns. Omitting those columns makes the class
#     pages much easier to read while keeping the original global profile IDs
#     and sample counts for every profile that is shown.
#
#     Restricts a class-specific page to global profiles that contain at least
#     one determinant shown on that page.
#
# Inputs:
#     class_rows (Sequence[Mapping[str, object]]): input used by this
#         operation.
#     profiles (Sequence[Mapping[str, object]]): prepared AMR profile
#         records.
#
# Returns:
#     List[Mapping[str, object]].
#
# Module boundary:
#     Rendering-only layer; it consumes prepared figure data and must not
#     reinterpret the underlying AMR biology.
# =============================================================================
def relevant_profiles_for_class(
    class_rows: Sequence[Mapping[str, object]],
    profiles: Sequence[Mapping[str, object]],
) -> List[Mapping[str, object]]:
    """Return global AMR profiles that contain at least one determinant on a page.

    Profiles with no determinant from the current antibiotic class would create
    completely empty columns. Omitting those columns makes the class pages much
    easier to read while keeping the original global profile IDs and sample
    counts for every profile that is shown.
    """

    determinant_indexes = [int(row["_profile_index"]) for row in class_rows]
    selected: List[Mapping[str, object]] = []

    for profile in profiles:
        vector = profile.get("vector", ())
        if any(index < len(vector) and int(vector[index]) for index in determinant_indexes):
            selected.append(profile)

    return selected


# =============================================================================
# BUILD ONE CLEAN PDF PAGE FOR A SINGLE ANTIBIOTIC CLASS
# =============================================================================
# Purpose:
#     Build one clean PDF page for a single antibiotic class.
#
#     The detailed PDF intentionally uses more whitespace than the compact HTML
#     overview. Each panel has its own space, database names stay on one line, a
#     compact horizontal support scale sits below the database labels, and the
#     AMR-profile matrix is separated from the profile-count bar plot.
#
#     The only page-level text is the antibiotic-class title. Dataset counts are
#     already visible in the panels and are therefore not repeated underneath
#     the title.
#
#     Constructs one class-specific publication page from prepared rows and
#     existing global profiles; no biological regrouping occurs in the renderer.
#
# Inputs:
#     class_name (str): input used by this operation.
#     class_rows (Sequence[Mapping[str, object]]): input used by this
#         operation.
#     profiles (Sequence[Mapping[str, object]]): prepared AMR profile
#         records.
#     sample_names (Sequence[str]): validated cohort sample identifiers.
#     all_sources (Sequence[str]): input used by this operation.
#
# Returns:
#     implicit/unspecified.
#
# Module boundary:
#     Rendering-only layer; it consumes prepared figure data and must not
#     reinterpret the underlying AMR biology.
# =============================================================================
def _build_antibiotic_class_page(
    class_name: str,
    class_rows: Sequence[Mapping[str, object]],
    profiles: Sequence[Mapping[str, object]],
    sample_names: Sequence[str],
    all_sources: Sequence[str],
):
    """Build one clean PDF page for a single antibiotic class.

    The detailed PDF intentionally uses more whitespace than the compact HTML
    overview. Each panel has its own space, database names stay on one line, a
    compact horizontal support scale sits below the database labels, and the
    AMR-profile matrix is separated from the profile-count bar plot.

    The only page-level text is the antibiotic-class title. Dataset counts are
    already visible in the panels and are therefore not repeated underneath the
    title.
    """

    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap
    from matplotlib.ticker import MaxNLocator

    rows = list(class_rows)
    sources = list(all_sources)
    samples = list(sample_names)
    class_profiles = relevant_profiles_for_class(rows, profiles)

    if not rows:
        return None

    source_index = {source: index for index, source in enumerate(sources)}
    row_count = len(rows)
    row_edges = np.arange(row_count + 1, dtype=float)
    row_centers = np.arange(row_count, dtype=float) + 0.5

    positive_counts = np.zeros(row_count, dtype=int)
    source_support = np.zeros((row_count, len(sources)), dtype=float)
    profile_presence = np.zeros((row_count, len(class_profiles)), dtype=float)
    labels: List[str] = []

    for row_number, row in enumerate(rows):
        labels.append(str(row.get("determinant", "")))
        positive_counts[row_number] = len(set(row.get("samples", ())).intersection(samples))

        locus_count = max(1, int(row.get("locus_count", 0)))
        for source, count in row.get("source_counts", {}).items():
            if source in source_index:
                source_support[row_number, source_index[source]] = int(count) / locus_count

        global_index = int(row["_profile_index"])
        for profile_index, profile in enumerate(class_profiles):
            vector = profile.get("vector", ())
            if global_index < len(vector):
                profile_presence[row_number, profile_index] = int(vector[global_index])

    # Use a more compact page width than the all-class overview. Database labels
    # remain unwrapped and rotated, while extra vertical space makes the page
    # easier to scan in a PDF reader.
    count_width = 4.6
    source_width = max(3.5, 0.28 * len(sources) + 1.10)
    profile_width = max(7.2, 0.225 * max(1, len(class_profiles)) + 1.10)
    figure_width = count_width + source_width + profile_width
    figure_height = max(10.0, 6.4 + 0.60 * row_count)

    fig = plt.figure(figsize=(figure_width, figure_height), facecolor="white")
    grid = fig.add_gridspec(
        2,
        3,
        height_ratios=[1.22, max(5.2, 1.05 * float(row_count))],
        width_ratios=[count_width, source_width, profile_width],
        hspace=0.27,
        wspace=0.115,
    )

    blank_count_ax = fig.add_subplot(grid[0, 0])
    blank_source_ax = fig.add_subplot(grid[0, 1])
    profile_count_ax = fig.add_subplot(grid[0, 2])
    count_ax = fig.add_subplot(grid[1, 0])
    source_ax = fig.add_subplot(grid[1, 1], sharey=count_ax)
    profile_ax = fig.add_subplot(grid[1, 2], sharey=count_ax, sharex=profile_count_ax)
    blank_count_ax.axis("off")
    blank_source_ax.axis("off")

    # Top-right panel: sample count represented by each relevant global profile.
    if class_profiles:
        profile_centers = np.arange(len(class_profiles)) + 0.5
        profile_sizes = np.asarray(
            [int(profile.get("sample_count", 0)) for profile in class_profiles],
            dtype=int,
        )
        profile_count_ax.bar(
            profile_centers,
            profile_sizes,
            width=0.80,
            color="#8B7965",
            edgecolor="none",
        )
        maximum_profile_size = max(1, int(profile_sizes.max()))
        profile_count_ax.set_xlim(0, len(class_profiles))
        profile_count_ax.set_ylim(0, maximum_profile_size * 1.30)
        profile_count_ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))
        profile_count_ax.set_ylabel("Samples", fontsize=9)
        profile_count_ax.set_title(
            "Samples per profile",
            fontweight="bold",
            fontsize=11,
            pad=9,
        )
        profile_count_ax.tick_params(axis="x", bottom=False, labelbottom=False)
        profile_count_ax.tick_params(axis="y", labelsize=8, length=0)
        profile_count_ax.grid(axis="y", color="#E5DDD4", linewidth=0.55, alpha=0.75)

        value_fontsize = 6.3 if len(class_profiles) > 24 else 7.0
        for center, value in zip(profile_centers, profile_sizes):
            profile_count_ax.text(
                center,
                value + max(0.10, maximum_profile_size * 0.025),
                str(int(value)),
                ha="center",
                va="bottom",
                fontsize=value_fontsize,
                color="#4A4034",
            )
    else:
        profile_centers = np.asarray([], dtype=float)
        profile_count_ax.text(
            0.5,
            0.5,
            "No positive AMR profiles for this class",
            ha="center",
            va="center",
            transform=profile_count_ax.transAxes,
            fontsize=9,
            color="#6E6257",
        )
        profile_count_ax.set_xticks([])
        profile_count_ax.set_yticks([])

    for side in ("top", "right", "left", "bottom"):
        profile_count_ax.spines[side].set_visible(False)

    # Left panel: prevalence as whole-number positive sample counts. Reserve
    # explicit headroom to keep the value labels inside this panel instead of
    # letting them run into the database-support panel.
    count_ax.barh(
        row_centers,
        positive_counts,
        height=0.66,
        color="#E97718",
        edgecolor="none",
    )
    count_ax.set_yticks(row_centers)
    count_ax.set_yticklabels(labels, fontsize=9.0)
    count_ax.set_ylim(row_count, 0)
    maximum_positive = max(1, int(positive_counts.max()))
    count_headroom = max(3.0, maximum_positive * 0.09)
    count_axis_limit = maximum_positive + count_headroom
    count_ax.set_xlim(0, count_axis_limit)
    count_ax.set_xlabel("Positive samples (n)", fontsize=9, labelpad=7)
    count_ax.set_title(
        "Gene distribution",
        loc="left",
        fontweight="bold",
        fontsize=11,
        pad=10,
    )
    count_ax.grid(axis="x", color="#E5DDD4", linewidth=0.55, alpha=0.85)
    count_ax.tick_params(axis="both", labelsize=8, length=0)
    count_ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=7))
    value_offset = max(0.35, maximum_positive * 0.012)
    for row_number, value in enumerate(positive_counts):
        if value:
            count_ax.text(
                value + value_offset,
                row_centers[row_number],
                str(int(value)),
                va="center",
                ha="left",
                fontsize=7.6,
                color="#4A4034",
            )

    # Middle panel: fraction of integrated determinant occurrences supported
    # by every source/database.
    database_cmap = LinearSegmentedColormap.from_list(
        "harmonize_amr_class_database_support",
        ["#FFFFFF", "#D9CABB", "#8B7965", "#4A4034"],
    )
    database_mesh = source_ax.pcolormesh(
        np.arange(len(sources) + 1),
        row_edges,
        source_support,
        cmap=database_cmap,
        vmin=0,
        vmax=1,
        shading="flat",
    )
    source_ax.set_xlim(0, max(1, len(sources)))
    source_ax.set_ylim(row_count, 0)
    source_ax.set_xticks(np.arange(len(sources)) + 0.5)

    # Keep every database/source name on one line. A slightly steeper rotation
    # and a somewhat wider source panel preserve readability without wrapping.
    source_ax.set_xticklabels(
        sources,
        rotation=62,
        ha="right",
        rotation_mode="anchor",
        fontsize=6.9,
    )
    source_ax.tick_params(axis="y", left=False, labelleft=False)
    source_ax.tick_params(axis="x", length=0, pad=4)
    source_ax.set_title(
        "Database support",
        fontweight="bold",
        fontsize=11,
        pad=10,
    )

    # The database-support scale is added after the final panel positions are
    # known. It is deliberately compact and centered below the rotated source
    # labels instead of occupying the right side or the full panel width.


    # Right panel: only global profiles containing at least one determinant from
    # this antibiotic class are shown; original global profile IDs are retained.
    presence_cmap = ListedColormap(["#FFFFFF", "#E97718"])
    presence_norm = BoundaryNorm([-0.5, 0.5, 1.5], presence_cmap.N)
    if class_profiles:
        profile_ax.pcolormesh(
            np.arange(len(class_profiles) + 1),
            row_edges,
            profile_presence,
            cmap=presence_cmap,
            norm=presence_norm,
            shading="flat",
        )
        profile_ax.set_xlim(0, len(class_profiles))
        profile_ax.set_xticks(profile_centers)
        profile_ax.set_xticklabels(
            [str(profile.get("profile_id", "")) for profile in class_profiles],
            rotation=90,
            ha="center",
            va="top",
            fontsize=7.8,
        )
    else:
        profile_ax.set_xlim(0, 1)
        profile_ax.set_xticks([])
    profile_ax.set_ylim(row_count, 0)
    profile_ax.set_xlabel("AMR profile", fontsize=9, labelpad=7)
    profile_ax.tick_params(axis="x", length=0, pad=4)
    profile_ax.tick_params(axis="y", left=False, labelleft=False)
    profile_ax.set_title(
        f"AMR profiles (n={len(class_profiles)})",
        fontweight="bold",
        fontsize=11,
        pad=10,
    )

    for axis in (count_ax, source_ax, profile_ax):
        for side in ("top", "right", "left"):
            axis.spines[side].set_visible(False)
    source_ax.spines["bottom"].set_visible(False)
    profile_ax.spines["bottom"].set_visible(False)

    # Page-level heading only: no dataset-description/subtitle is placed below
    # the antibiotic-class title.
    title_fontsize = 14 if len(class_name) > 42 else 15
    fig.suptitle(
        class_name,
        x=0.018,
        y=0.982,
        ha="left",
        fontsize=title_fontsize,
        fontweight="bold",
        color="#302A25",
    )

    # Long determinant names need a little more left margin. Database names are
    # never wrapped. Reserve extra bottom space for their rotated labels plus a
    # small centered support scale underneath.
    longest_label = max((len(label) for label in labels), default=0)
    label_margin_inches = min(4.8, max(3.3, 2.55 + 0.052 * longest_label))
    bottom_margin = min(0.31, max(0.22, 2.70 / figure_height))
    fig.subplots_adjust(
        left=min(0.30, label_margin_inches / figure_width),
        right=0.985,
        top=0.905,
        bottom=bottom_margin,
    )

    # Draw once to obtain the final source-panel position, then place a compact
    # horizontal color scale below the database labels. Keeping it to 38% of
    # the source-panel width makes it visually light rather than a wide bar.
    fig.canvas.draw()
    source_box = source_ax.get_position()
    scale_width = source_box.width * 0.38
    scale_height = max(0.007, 0.075 / figure_height)
    scale_x = source_box.x0 + (source_box.width - scale_width) / 2.0
    scale_y = max(0.035, source_box.y0 - min(0.145, 1.55 / figure_height))
    database_colorbar_axis = fig.add_axes(
        [scale_x, scale_y, scale_width, scale_height]
    )
    database_colorbar = fig.colorbar(
        database_mesh,
        cax=database_colorbar_axis,
        orientation="horizontal",
    )
    database_colorbar.set_ticks([0, 0.5, 1])
    database_colorbar.set_ticklabels(["0%", "50%", "100%"] )
    database_colorbar.ax.tick_params(
        labelsize=6.3,
        length=1.8,
        width=0.45,
        pad=1.2,
    )
    database_colorbar.outline.set_linewidth(0.45)

    fig.canvas.draw()
    panel_boxes = [axis.get_position() for axis in (count_ax, source_ax, profile_ax)]
    if (
        max(box.y0 for box in panel_boxes) - min(box.y0 for box in panel_boxes) > 1e-4
        or max(box.y1 for box in panel_boxes) - min(box.y1 for box in panel_boxes) > 1e-4
    ):
        plt.close(fig)
        raise FigureExportError(
            f"Antibiotic-class figure panels are not vertically aligned: {class_name}"
        )

    return fig

# =============================================================================
# WRITE ONE MULTI-PAGE PDF WITH EXACTLY ONE ANTIBIOTIC CLASS PER PAGE
# =============================================================================
# Purpose:
#     Write one multi-page PDF with exactly one antibiotic class per page.
#
#     This is an additional detailed view. It does not replace the compact
#     ``amr_profile_overview`` figure used by the HTML report. The multi-page
#     PDF is intended for zoomable inspection and therefore uses larger labels
#     and a dynamically scaled page size.
#
#     Writes one PDF containing one page per antibiotic class using atomic
#     publication of the finished document.
#
# Inputs:
#     row_entries (Sequence[Mapping[str, object]]): prepared figure row
#         structures.
#     profiles (Sequence[Mapping[str, object]]): prepared AMR profile
#         records.
#     sample_names (Sequence[str]): validated cohort sample identifiers.
#     all_sources (Sequence[str]): input used by this operation.
#     output_dir (Path): destination directory for generated artifacts.
#     force (bool): whether an existing output may be replaced.
#
# Returns:
#     List[str].
#
# Module boundary:
#     Rendering-only layer; it consumes prepared figure data and must not
#     reinterpret the underlying AMR biology.
# =============================================================================
def plot_antibiotic_class_multipage_pdf(
    row_entries: Sequence[Mapping[str, object]],
    profiles: Sequence[Mapping[str, object]],
    sample_names: Sequence[str],
    all_sources: Sequence[str],
    output_dir: Path,
    force: bool,
) -> List[str]:
    """Write one multi-page PDF with exactly one antibiotic class per page.

    This is an additional detailed view. It does not replace the compact
    ``amr_profile_overview`` figure used by the HTML report. The multi-page PDF
    is intended for zoomable inspection and therefore uses larger labels and a
    dynamically scaled page size.
    """

    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages

    class_pages = split_rows_by_antibiotic_class(row_entries)

    output_dir.mkdir(parents=True, exist_ok=True)
    path = output_dir / "amr_by_antibiotic_class.pdf"
    if path.exists() and not force:
        raise FigureExportError(f"Output already exists: {path}; use --force to replace it")

    with tempfile.NamedTemporaryFile(dir=output_dir, suffix=".pdf", delete=False) as handle:
        temp_path = Path(handle.name)

    pdf = None
    try:
        pdf = PdfPages(temp_path)
        pdf_metadata = pdf.infodict()
        pdf_metadata["Title"] = "HarmonizeAMR results by antibiotic class"
        pdf_metadata["Creator"] = f"HarmonizeAMR figure module v{__version__}"
        pdf_metadata["Subject"] = (
            "One antibiotic class per page; generated by the optional "
            f"HarmonizeAMR figure module v{__version__}."
        )
        if not class_pages:
            fig = build_empty_result_figure(
                "AMR results by antibiotic class", len(sample_names)
            )
            pdf.savefig(fig, dpi=150, facecolor="white")
            plt.close(fig)
        for class_name, class_rows in class_pages:
            fig = _build_antibiotic_class_page(
                class_name,
                class_rows,
                profiles,
                sample_names,
                all_sources,
            )
            if fig is None:
                continue
            pdf.savefig(fig, dpi=150, facecolor="white")
            plt.close(fig)
        pdf.close()
        pdf = None
        os.replace(temp_path, path)
    except Exception:
        if pdf is not None:
            pdf.close()
        temp_path.unlink(missing_ok=True)
        raise

    return [path.name]


# =============================================================================
# CREATE THE COMPACT FIGURES PLUS THE DETAILED ANTIBIOTIC-CLASS PDF
# =============================================================================
# Purpose:
#     Create the compact figures plus the detailed antibiotic-class PDF.
#
#     Outputs are:
#
#     * ``database_support_patterns`` in the requested single-page formats; *
#     ``amr_profile_overview`` in the requested single-page formats; *
#     ``amr_by_antibiotic_class.pdf`` with one antibiotic class per PDF page.
#
#     No individual caller/database figures or method heatmaps are produced.
#
#     Public rendering entrypoint called by harmonize_amr.py after
#     harmonize_amr_figure_data.py has prepared all presentation data.
#
# Inputs:
#     figure_format (str): configured set of figure file formats.
#     pattern_rows (Sequence[Mapping[str, object]]): input used by this
#         operation.
#     all_sources (Sequence[str]): input used by this operation.
#     row_entries (Sequence[Mapping[str, object]]): prepared figure row
#         structures.
#     profiles (Sequence[Mapping[str, object]]): prepared AMR profile
#         records.
#     sample_names (Sequence[str]): validated cohort sample identifiers.
#     output_dir (Path): destination directory for generated artifacts.
#     force (bool): whether an existing output may be replaced.
#
# Returns:
#     List[str].
#
# Module boundary:
#     Rendering-only layer; it consumes prepared figure data and must not
#     reinterpret the underlying AMR biology.
# =============================================================================
def create_combined_figures(
    figure_format: str,
    pattern_rows: Sequence[Mapping[str, object]],
    all_sources: Sequence[str],
    row_entries: Sequence[Mapping[str, object]],
    profiles: Sequence[Mapping[str, object]],
    sample_names: Sequence[str],
    output_dir: Path,
    force: bool,
    show_classes_in_overview: bool = False,
) -> List[str]:
    """Create the compact figures plus the detailed antibiotic-class PDF.

    Outputs are:

    * ``database_support_patterns`` in the requested single-page formats;
    * ``amr_profile_overview`` in the requested single-page formats;
    * ``amr_by_antibiotic_class.pdf`` with one antibiotic class per PDF page.

    No individual caller/database figures or method heatmaps are produced.
    """

    logging.getLogger(__name__).info(
        "AMR figure module version=%s release_date=%s",
        __version__,
        FIGURE_MODULE_RELEASE_DATE,
    )

    matplotlib_cache = Path(tempfile.gettempdir()) / "harmonize-amr-matplotlib-cache"
    matplotlib_cache.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(matplotlib_cache))
    logging.getLogger("matplotlib").setLevel(logging.WARNING)
    logging.getLogger("PIL").setLevel(logging.WARNING)
    try:
        import matplotlib

        matplotlib.use("Agg")
    except ImportError as exc:
        raise FigureExportError(
            "AMR figure export requires matplotlib. Install matplotlib or run the main script with --figures no."
        ) from exc

    created: List[str] = []
    created.extend(plot_support_patterns(pattern_rows, all_sources, output_dir, figure_format, force))

    # Class memberships are always retained in the prepared figure data because
    # the class-specific PDF depends on them.  The compact overview hides the
    # class-heading rows by default and shows them only when explicitly requested.
    overview_rows = (
        list(row_entries)
        if show_classes_in_overview
        else [row for row in row_entries if row.get("kind") != "class"]
    )
    created.extend(
        plot_amr_profile_overview(
            overview_rows,
            profiles,
            sample_names,
            all_sources,
            output_dir,
            figure_format,
            force,
        )
    )
    created.extend(
        plot_antibiotic_class_multipage_pdf(
            row_entries,
            profiles,
            sample_names,
            all_sources,
            output_dir,
            force,
        )
    )
    return created
