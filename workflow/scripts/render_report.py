#!/usr/bin/env python3
"""Render an interactive static HTML report for HarmonizeAMR outputs."""

from __future__ import annotations

import argparse
import csv
import html
import json
import os
import tempfile
from pathlib import Path
from string import Template


def read_tsv(path: Path):
    if not path.is_file():
        return []

    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def esc(value):
    return html.escape(str(value or ""), quote=True)


def human_size(size: int) -> str:
    value = float(size)
    for unit in ("B", "KB", "MB", "GB"):
        if value < 1024 or unit == "GB":
            if unit == "B":
                return f"{int(value)} {unit}"
            return f"{value:.1f} {unit}"
        value /= 1024
    return f"{value:.1f} GB"


def json_for_script(value) -> str:
    return json.dumps(value, ensure_ascii=False).replace("</", "<\\/")


COLUMN_LABELS = {
    "sample": "Sample",
    "locus_id": "Locus ID",
    "variant_id": "Variant ID",
    "contig": "Contig",
    "start": "Start",
    "end": "End",
    "representative_determinant": "Representative determinant",
    "representative_class": "Resistance class",
    "annotation_status": "Annotation status",
    "reported_determinants": "Reported determinants",
    "reported_classes": "Reported classes",
    "supporting_sources": "Supporting sources",
    "gene": "Gene",
    "canonical_variant": "Canonical variant",
    "variant_type": "Variant type",
    "variant_region": "Variant region",
    "genomic_start": "Genomic start",
    "genomic_end": "Genomic end",
    "resistance_class": "Resistance class",
    "resistance_phenotype": "Resistance phenotype",
    "combination_context": "Combination context",
    "combination_status": "Combination status",
    "agreement_status": "Agreement status",
    "type": "Type",
    "component": "Software / database",
    "version": "Version",
    }


def column_config(columns):
    return [
        {"field": column, "label": COLUMN_LABELS.get(column, column.replace("_", " ").title())}
        for column in columns
    ]


def data_table(
    rows,
    columns,
    default_columns,
    table_id,
    search_placeholder,
    filter_field=None,
    filter_label="Filter",
):
    if not rows:
        return '<div class="empty-state">No records available.</div>'

    config = {
        "columns": column_config(columns),
        "defaultColumns": default_columns,
        "sampleField": "sample" if "sample" in columns else None,
        "filterField": filter_field,
        "filterLabel": filter_label,
        "pageSize": 50,
        "searchPlaceholder": search_placeholder,
    }

    return f"""
<div class="data-browser" id="{esc(table_id)}">
    <div class="table-toolbar">
        <label class="search-control">
            <span class="sr-only">{esc(search_placeholder)}</span>
            <svg viewBox="0 0 24 24" aria-hidden="true">
                <path d="m21 21-4.35-4.35m2.35-5.65a8 8 0 1 1-16 0 8 8 0 0 1 16 0Z"/>
            </svg>
            <input
                type="search"
                data-role="search"
                placeholder="{esc(search_placeholder)}"
                autocomplete="off"
            >
        </label>

        <label class="select-control sample-control">
            <span>Sample</span>
            <select data-role="sample-filter">
                <option value="">All samples</option>
            </select>
        </label>

        <label class="select-control value-filter-control" data-role="value-filter-control">
            <span>{esc(filter_label)}</span>
            <select data-role="value-filter">
                <option value="">All</option>
            </select>
        </label>

        <details class="column-picker">
            <summary>
                <svg viewBox="0 0 24 24" aria-hidden="true">
                    <path d="M4 5h16M4 12h16M4 19h16M8 5v14M16 5v14"/>
                </svg>
                Columns
            </summary>
            <div class="column-menu" data-role="column-menu"></div>
        </details>

        <button class="reset-button" type="button" data-role="reset">
            Reset
        </button>
    </div>

    <div class="table-meta">
        <span data-role="count"></span>
        <span class="table-hint">50 rows per page</span>
    </div>

    <div class="table-wrap">
        <table>
            <thead data-role="head"></thead>
            <tbody data-role="body"></tbody>
        </table>
    </div>

    <div class="pagination" aria-label="Table pagination">
        <button type="button" data-role="previous">Previous</button>
        <span data-role="page"></span>
        <button type="button" data-role="next">Next</button>
    </div>
</div>
<script type="application/json" id="{esc(table_id)}-data">{json_for_script(rows)}</script>
<script type="application/json" id="{esc(table_id)}-config">{json_for_script(config)}</script>
"""


DOWNLOAD_ICON = """
<svg viewBox="0 0 24 24" aria-hidden="true">
    <path d="M12 3v12m0 0 4-4m-4 4-4-4M5 20h14"/>
</svg>
""".strip()

FILE_ICON = """
<svg viewBox="0 0 24 24" aria-hidden="true">
    <path d="M7 3h7l5 5v13H7zM14 3v6h5"/>
</svg>
""".strip()


def figure_card(root: Path, image_name: str, title: str, caption: str) -> str:
    image_path = root / image_name
    if not image_path.is_file():
        return ""

    pdf_name = str(Path(image_name).with_suffix(".pdf"))
    pdf_path = root / pdf_name
    download_html = ""
    if pdf_path.is_file():
        download_html = (
            f'<a class="icon-button" href="{esc(pdf_name)}" download '
            f'aria-label="Download {esc(title)} as PDF" title="Download PDF">'
            f"{DOWNLOAD_ICON}</a>"
        )

    return f"""
<figure class="figure-card">
    <div class="figure-head">
        <div>
            <h3>{esc(title)}</h3>
            <p>{esc(caption)}</p>
        </div>
        {download_html}
    </div>
    <a class="figure-image-link" href="{esc(image_name)}" title="Open figure">
        <img src="{esc(image_name)}" alt="{esc(caption)}">
    </a>
</figure>
"""


def file_format(path: Path) -> str:
    suffix = path.suffix.lower().lstrip(".")
    return suffix.upper() if suffix else "FILE"


def file_entry(path: Path, href: str, label: str) -> str:
    size = human_size(path.stat().st_size) if path.is_file() else ""
    fmt = file_format(path)
    meta = " · ".join(value for value in (fmt, size) if value)
    return f"""
<div class="file-row">
    <div class="file-symbol">{FILE_ICON}</div>
    <div class="file-copy">
        <a class="file-name" href="{esc(href)}">{esc(label)}</a>
        <span>{esc(meta)}</span>
    </div>
    <a class="icon-button compact" href="{esc(href)}" download
       aria-label="Download {esc(label)}" title="Download">
        {DOWNLOAD_ICON}
    </a>
</div>
"""


def file_group(title: str, items) -> str:
    if not items:
        return ""
    return (
        '<section class="file-group">'
        f"<h3>{esc(title)}</h3>"
        '<div class="file-list">'
        + "".join(items)
        + "</div></section>"
    )


HTML_TEMPLATE = Template(r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>$title</title>
<style>
:root {
    --bg: #f5f6f5;
    --card: #ffffff;
    --ink: #26343b;
    --muted: #68777f;
    --line: #d9e0e2;
    --line-strong: #c6d0d4;
    --accent: #1e608c;
    --accent-dark: #27566d;
    --accent-mid: #6a8fa9;
    --accent-light: #9cb6cb;
    --accent-soft: #eef3f5;
    --soft: #f7f8f7;
    --shadow: 0 8px 24px rgba(51, 71, 80, 0.08);
    --shadow-soft: 0 3px 12px rgba(51, 71, 80, 0.05);
}

* { box-sizing: border-box; }
html { scroll-behavior: smooth; }
body {
    margin: 0;
    color: var(--ink);
    background: var(--bg);
    font: 15px/1.55 Inter, ui-sans-serif, -apple-system,
        BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    -webkit-font-smoothing: antialiased;
}

a { color: inherit; }
button, input, select { font: inherit; }
button, summary, select { cursor: pointer; }

.sr-only {
    position: absolute;
    width: 1px;
    height: 1px;
    padding: 0;
    margin: -1px;
    overflow: hidden;
    clip: rect(0, 0, 0, 0);
    white-space: nowrap;
    border: 0;
}

.page-shell {
    max-width: 1540px;
    margin: 0 auto;
    padding: 28px 34px 54px;
}

.report-header {
    color: var(--ink);
    background:
        linear-gradient(90deg, #1e608c 0%, #6a8fa9 52%, #9cb6cb 100%) top / 100% 5px no-repeat,
        var(--card);
    border: 1px solid var(--line-strong);
    border-radius: 18px;
    box-shadow: var(--shadow);
    overflow: hidden;
}

.header-top {
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 24px;
    padding: 18px 28px;
    border-bottom: 1px solid var(--line);
}

.brand {
    font-size: 14px;
    font-weight: 750;
    letter-spacing: 0.06em;
    text-transform: uppercase;
}

.primary-nav {
    display: flex;
    align-items: center;
    gap: 6px;
    flex-wrap: wrap;
}

.primary-nav a {
    padding: 7px 10px;
    color: #53646d;
    border-radius: 7px;
    font-size: 13px;
    font-weight: 650;
    text-decoration: none;
}

.primary-nav a:hover,
.primary-nav a:focus-visible {
    color: var(--accent-dark);
    background: var(--accent-soft);
    outline: none;
}

.header-main {
    padding: 30px 32px 32px;
}

h1 {
    max-width: 900px;
    margin: 0 0 10px;
    font-size: clamp(28px, 4vw, 40px);
    font-weight: 720;
    line-height: 1.14;
    letter-spacing: -0.025em;
}

.lead {
    max-width: 980px;
    margin: 0;
    color: var(--muted);
    font-size: 15px;
}

.section {
    scroll-margin-top: 18px;
}

.section-heading {
    display: flex;
    align-items: flex-end;
    justify-content: space-between;
    gap: 20px;
    margin: 34px 0 13px;
}

.section-heading h2 {
    margin: 0;
    font-size: 22px;
    line-height: 1.25;
    letter-spacing: -0.012em;
}

.section-heading p {
    max-width: 760px;
    margin: 4px 0 0;
    color: var(--muted);
    font-size: 13px;
}

.overview-panel {
    margin-top: 20px;
    padding: 18px 20px;
    background: var(--card);
    border: 1px solid var(--line-strong);
    border-radius: 14px;
    box-shadow: var(--shadow-soft);
}

.overview-title {
    margin: 0 0 14px;
    color: var(--ink);
    font-size: 16px;
    font-weight: 700;
    letter-spacing: -0.01em;
}

.overview-grid {
    display: grid;
    grid-template-columns: repeat(5, minmax(0, 1fr));
    gap: 12px 24px;
}

.metric {
    min-width: 0;
    normalize-space: nowrap;
}

.metric small {
    color: var(--muted);
    font-size: 11px;
    font-weight: 400;
}

.metric strong {
    display: inline;
    color: var(--accent-dark);
    font-size: 18px;
    font-weight: 700;
    font-variant-numeric: tabular-nums;
    line-height: 1.3;
}

.metric span {
    display: inline;
    margin-left: 6px;
    color: var(--muted);
    font-size: 12px;
    font-weight: 500;
    letter-spacing: 0;
    text-transform: none;
}

.metric-detail {
    display: block;
    margin: 3px 0 0;
    color: var(--muted);
    font-size: 11px;
    font-weight: 400;
    line-height: 1.35;
}

.figure-grid {
    display: flex;
    flex-direction: column;
    gap: 18px;
}

.figure-card {
    margin: 0;
    min-width: 0;
    background: var(--card);
    border: 1px solid var(--line);
    border-radius: 14px;
    box-shadow: var(--shadow-soft);
    overflow: hidden;
}

.figure-head {
    display: flex;
    align-items: flex-start;
    justify-content: space-between;
    gap: 14px;
    padding: 15px 16px 11px;
}

.figure-head h3 {
    margin: 0 0 3px;
    font-size: 14px;
}

.figure-head p {
    margin: 0;
    color: var(--muted);
    font-size: 12px;
}

.figure-image-link {
    display: block;
    padding: 0 12px 12px;
}

.figure-card img {
    display: block;
    width: auto;
    max-width: 100%;
    height: auto;
    margin: 0 auto;
    border: 1px solid #edf1f5;
    border-radius: 9px;
}

.icon-button {
    display: inline-flex;
    align-items: center;
    justify-content: center;
    flex: 0 0 auto;
    width: 34px;
    height: 34px;
    color: var(--accent-dark);
    background: var(--accent-soft);
    border: 1px solid #d5e0e5;
    border-radius: 8px;
    text-decoration: none;
    transition: background 0.15s ease, border-color 0.15s ease;
}

.icon-button:hover,
.icon-button:focus-visible {
    background: #e5edef;
    border-color: #b9cbd3;
    outline: none;
}

.icon-button svg {
    width: 17px;
    height: 17px;
    fill: none;
    stroke: currentColor;
    stroke-width: 1.8;
    stroke-linecap: round;
    stroke-linejoin: round;
}

.icon-button.compact {
    width: 30px;
    height: 30px;
}

.results-tabs {
    display: flex;
    gap: 4px;
    margin-bottom: 10px;
    padding: 4px;
    width: fit-content;
    background: #e9eef4;
    border-radius: 9px;
}

.tab-button {
    padding: 7px 13px;
    color: #516075;
    background: transparent;
    border: 0;
    border-radius: 7px;
    font-size: 13px;
    font-weight: 700;
}

.tab-button.active {
    color: var(--accent-dark);
    background: #ffffff;
    box-shadow: 0 1px 3px rgba(31, 48, 72, 0.11);
}

.tab-panel[hidden] { display: none; }

.data-browser {
    padding: 14px;
    background: var(--card);
    border: 1px solid var(--line);
    border-radius: 14px;
    box-shadow: var(--shadow-soft);
}

.table-toolbar {
    display: grid;
    grid-template-columns: minmax(240px, 1fr) minmax(140px, auto)
        minmax(150px, auto) auto auto;
    gap: 9px;
    align-items: end;
    margin-bottom: 12px;
}

.search-control {
    position: relative;
    display: block;
}
.search-control svg {
    position: absolute;
    left: 11px;
    top: 50%;
    width: 17px;
    height: 17px;
    transform: translateY(-50%);
    fill: none;
    stroke: #738096;
    stroke-width: 1.8;
    stroke-linecap: round;
}
.search-control input {
    width: 100%;
    height: 38px;
    padding: 7px 11px 7px 36px;
    color: var(--ink);
    background: #ffffff;
    border: 1px solid var(--line-strong);
    border-radius: 8px;
    outline: none;
}
.search-control input:focus {
    border-color: var(--accent-mid);
    box-shadow: 0 0 0 3px rgba(111, 145, 167, 0.14);
}

.select-control {
    display: flex;
    flex-direction: column;
    gap: 3px;
}
.select-control > span {
    color: var(--muted);
    font-size: 10px;
    font-weight: 750;
    letter-spacing: 0.045em;
    text-transform: uppercase;
}
.select-control select {
    height: 38px;
    min-width: 140px;
    padding: 6px 30px 6px 10px;
    color: var(--ink);
    background: #ffffff;
    border: 1px solid var(--line-strong);
    border-radius: 8px;
    outline: none;
}

.column-picker {
    position: relative;
}
.column-picker summary {
    display: inline-flex;
    align-items: center;
    gap: 7px;
    height: 38px;
    padding: 0 11px;
    color: var(--accent-dark);
    background: var(--accent-soft);
    border: 1px solid #d5e0e5;
    border-radius: 8px;
    font-size: 13px;
    font-weight: 700;
    list-style: none;
}
.column-picker summary::-webkit-details-marker { display: none; }
.column-picker summary svg {
    width: 16px;
    height: 16px;
    fill: none;
    stroke: currentColor;
    stroke-width: 1.7;
    stroke-linecap: round;
}
.column-menu {
    position: absolute;
    top: calc(100% + 7px);
    right: 0;
    z-index: 8;
    width: 260px;
    max-height: 360px;
    overflow: auto;
    padding: 8px;
    background: #ffffff;
    border: 1px solid var(--line-strong);
    border-radius: 10px;
    box-shadow: 0 14px 32px rgba(31, 48, 72, 0.16);
}
.column-option {
    display: flex;
    align-items: flex-start;
    gap: 8px;
    padding: 7px 8px;
    border-radius: 7px;
    font-size: 12px;
}
.column-option:hover { background: var(--soft); }
.column-option input { margin-top: 2px; accent-color: var(--accent); }

.reset-button {
    height: 38px;
    padding: 0 12px;
    color: #526176;
    background: #ffffff;
    border: 1px solid var(--line-strong);
    border-radius: 8px;
    font-size: 13px;
    font-weight: 700;
}
.reset-button:hover { background: var(--soft); }

.table-meta {
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 14px;
    margin: 0 2px 8px;
    color: var(--muted);
    font-size: 12px;
}

.table-wrap {
    max-height: 620px;
    overflow: auto;
    background: #ffffff;
    border: 1px solid var(--line-strong);
    border-radius: 10px;
}

table {
    width: 100%;
    border-spacing: 0;
    border-collapse: separate;
    font-size: 12px;
    line-height: 1.45;
}

th, td {
    padding: 9px 11px;
    border-bottom: 1px solid var(--line);
    text-align: left;
    vertical-align: top;
    white-space: nowrap;
}

th {
    position: sticky;
    top: 0;
    z-index: 2;
    color: #33425a;
    background: #eef2f3;
    border-bottom: 1px solid var(--line-strong);
    font-size: 10px;
    font-weight: 750;
    letter-spacing: 0.05em;
    text-transform: uppercase;
}

tbody tr:nth-child(even) { background: var(--soft); }
tbody tr:hover { background: var(--accent-soft); }
tbody tr:last-child td { border-bottom: 0; }

.pagination {
    display: flex;
    align-items: center;
    justify-content: flex-end;
    gap: 10px;
    margin-top: 10px;
    color: var(--muted);
    font-size: 12px;
}
.pagination button {
    padding: 6px 10px;
    color: var(--accent-dark);
    background: #ffffff;
    border: 1px solid var(--line-strong);
    border-radius: 7px;
    font-size: 12px;
    font-weight: 700;
}
.pagination button:disabled {
    cursor: default;
    color: #9aa5b4;
    background: #f3f5f8;
}

.file-browser {
    display: grid;
    grid-template-columns: repeat(2, minmax(0, 1fr));
    gap: 14px;
}

.file-group {
    min-width: 0;
    padding: 14px;
    background: var(--card);
    border: 1px solid var(--line);
    border-radius: 12px;
    box-shadow: var(--shadow-soft);
}

.file-group h3 {
    margin: 0 0 9px;
    color: #3a485d;
    font-size: 12px;
    letter-spacing: 0.04em;
    text-transform: uppercase;
}

.file-list {
    display: flex;
    flex-direction: column;
    gap: 2px;
}

.file-row {
    display: grid;
    grid-template-columns: 30px minmax(0, 1fr) 30px;
    align-items: center;
    gap: 8px;
    min-height: 48px;
    padding: 6px 4px;
    border-top: 1px solid #edf1f5;
}
.file-row:first-child { border-top: 0; }

.file-symbol {
    display: inline-flex;
    align-items: center;
    justify-content: center;
    width: 29px;
    height: 29px;
    color: #66758b;
    background: #f0f4f8;
    border-radius: 7px;
}
.file-symbol svg {
    width: 16px;
    height: 16px;
    fill: none;
    stroke: currentColor;
    stroke-width: 1.7;
    stroke-linecap: round;
    stroke-linejoin: round;
}

.file-copy {
    min-width: 0;
}
.file-name {
    display: block;
    overflow: hidden;
    color: var(--ink);
    font-size: 12px;
    font-weight: 700;
    text-decoration: none;
    text-overflow: ellipsis;
    white-space: nowrap;
}
.file-name:hover { color: var(--accent); }
.file-copy span {
    display: block;
    margin-top: 1px;
    color: var(--muted);
    font-size: 10px;
}

.empty-state {
    padding: 26px;
    color: var(--muted);
    background: var(--card);
    border: 1px dashed var(--line-strong);
    border-radius: 12px;
    text-align: center;
}

.footnote {
    margin-top: 34px;
    padding-top: 17px;
    color: var(--muted);
    border-top: 1px solid var(--line);
    font-size: 12px;
}

code {
    padding: 2px 5px;
    color: #34445a;
    background: #e8edf4;
    border-radius: 4px;
    font: 11px/1.5 ui-monospace, SFMono-Regular, Consolas, monospace;
}

@media (max-width: 1080px) {
    .overview-grid { grid-template-columns: repeat(3, minmax(0, 1fr)); }
    .table-toolbar {
        grid-template-columns: minmax(220px, 1fr) repeat(2, minmax(130px, auto));
    }
    .column-picker, .reset-button { align-self: end; }
}

@media (max-width: 780px) {
    .page-shell { padding: 16px 12px 34px; }
    .report-header { border-radius: 14px; }
    .header-top { align-items: flex-start; flex-direction: column; padding: 15px 18px; }
    .header-main { padding: 24px 20px 25px; }
    .primary-nav { gap: 2px; }
    .primary-nav a { padding: 6px 8px; }
    .overview-grid { grid-template-columns: repeat(2, minmax(0, 1fr)); }
    .metric:nth-child(2n) { border-right: 0; }
    .metric:nth-child(n+7) { border-bottom: 0; }
    .file-browser { grid-template-columns: 1fr; }
    .table-toolbar { grid-template-columns: 1fr 1fr; }
    .search-control { grid-column: 1 / -1; }
    .column-picker summary, .reset-button { width: 100%; justify-content: center; }
    .column-menu { left: 0; right: auto; }
}

@media (max-width: 520px) {
    .overview-grid { grid-template-columns: 1fr; }
    .metric { border-right: 0; }
    .metric:nth-child(n) { border-bottom: 1px solid var(--line); }
    .metric:last-child { border-bottom: 0; }
    .table-toolbar { grid-template-columns: 1fr; }
    .search-control { grid-column: auto; }
    .table-meta { align-items: flex-start; flex-direction: column; gap: 2px; }
    .pagination { justify-content: space-between; }
}
</style>
</head>
<body>
<main class="page-shell">
<header class="report-header">
    <div class="header-top">
        <div class="brand">HarmonizeAMR</div>
        <nav class="primary-nav" aria-label="Report navigation">
            <a href="#overview">Overview</a>
            <a href="#figures">Figures</a>
            <a href="#results">Results</a>
            <a href="#files">Files</a>
            <a href="#provenance">Software / databases</a>
        </nav>
    </div>
    <div class="header-main">
        <h1>$title</h1>
        <p class="lead">
            Integrated antimicrobial-resistance results with traceable
            caller and database evidence for loci and sequence variants.
        </p>
    </div>
</header>

<section class="section overview-panel" id="overview">
    <h2 class="overview-title">Run overview</h2>
    <div class="overview-grid">
        <div class="metric">
            <strong>$sample_count</strong><span>Samples</span>
            <div class="metric-detail">$profile_count AMR profiles</div>
        </div>
        <div class="metric">
            <strong>$determinant_count</strong><span>AMR determinants</span>
            <div class="metric-detail">$locus_count genes · $variant_count variants</div>
        </div>
        <div class="metric">
            <strong>$unique_determinant_count</strong><span>Unique AMR determinants</span>
            <div class="metric-detail">$unique_locus_count genes · $unique_variant_count variants</div>
        </div>
        <div class="metric">
            <strong>$call_count</strong><span>Gene and variant calls</span>
        </div>
        <div class="metric">
            <strong>$call_reduction</strong><span>Call reduction</span>
        </div>
    </div>
</section>

<section class="section" id="figures">
    <div class="section-heading">
        <div>
            <h2>Visual overview</h2>
            <p>Summary views of AMR profiles, determinant prevalence, and database support.</p>
        </div>
    </div>
    <div class="figure-grid">
        $figures_html
    </div>
</section>

<section class="section" id="results">
    <div class="section-heading">
        <div>
            <h2>Browse results</h2>
            <p>Search, filter, and select the columns required for review.</p>
        </div>
    </div>

    <div class="results-tabs" role="tablist" aria-label="Integrated results">
        <button class="tab-button active" type="button" role="tab"
                aria-selected="true" aria-controls="loci-panel" data-tab="loci-panel">
            Integrated loci
        </button>
        <button class="tab-button" type="button" role="tab"
                aria-selected="false" aria-controls="variants-panel" data-tab="variants-panel">
            Integrated variants
        </button>
    </div>

    <div class="tab-panel" id="loci-panel" role="tabpanel">
        $loci_table
    </div>
    <div class="tab-panel" id="variants-panel" role="tabpanel" hidden>
        $variants_table
    </div>
</section>

<section class="section" id="files">
    <div class="section-heading">
        <div>
            <h2>Files</h2>
            <p>Access the report workbook, summary figures, and original caller outputs.</p>
        </div>
    </div>
    <div class="file-browser">
        $files_html
    </div>
</section>

<section class="section" id="provenance">
    <div class="section-heading">
        <div>
            <h2>Software / databases</h2>
            <p>Software and database versions used in this analysis.</p>
        </div>
    </div>
    $versions_table
</section>

<p class="footnote">
    This HTML page presents HarmonizeAMR outputs without modifying the biological
    reconciliation. Source-level interval evidence is available in
    <code>evidence/locus_evidence.tsv</code>; sequence-variant evidence is available in
    <code>evidence/variant_evidence.tsv</code>.
</p>
</main>

<script>
(function () {
    "use strict";

    function parseJSON(id) {
        var node = document.getElementById(id);
        return node ? JSON.parse(node.textContent) : null;
    }

    function uniqueSorted(values) {
        var seen = new Set();
        values.forEach(function (value) {
            var text = String(value || "").trim();
            if (text) seen.add(text);
        });
        return Array.from(seen).sort(function (a, b) {
            return a.localeCompare(b, undefined, {numeric: true, sensitivity: "base"});
        });
    }

    function fillSelect(select, values, firstLabel) {
        select.textContent = "";
        var first = document.createElement("option");
        first.value = "";
        first.textContent = firstLabel;
        select.appendChild(first);

        values.forEach(function (value) {
            var option = document.createElement("option");
            option.value = value;
            option.textContent = value;
            select.appendChild(option);
        });
    }

    function initDataTable(id) {
        var root = document.getElementById(id);
        if (!root) return;

        var rows = parseJSON(id + "-data") || [];
        var config = parseJSON(id + "-config") || {};
        var columns = config.columns || [];
        var defaultColumns = config.defaultColumns || columns.map(function (c) { return c.field; });
        var pageSize = config.pageSize || 50;

        var search = root.querySelector('[data-role="search"]');
        var sampleFilter = root.querySelector('[data-role="sample-filter"]');
        var valueFilter = root.querySelector('[data-role="value-filter"]');
        var valueFilterControl = root.querySelector('[data-role="value-filter-control"]');
        var columnMenu = root.querySelector('[data-role="column-menu"]');
        var reset = root.querySelector('[data-role="reset"]');
        var count = root.querySelector('[data-role="count"]');
        var head = root.querySelector('[data-role="head"]');
        var body = root.querySelector('[data-role="body"]');
        var previous = root.querySelector('[data-role="previous"]');
        var next = root.querySelector('[data-role="next"]');
        var pageLabel = root.querySelector('[data-role="page"]');

        if (search && config.searchPlaceholder) {
            search.placeholder = config.searchPlaceholder;
        }

        if (config.sampleField) {
            fillSelect(
                sampleFilter,
                uniqueSorted(rows.map(function (row) { return row[config.sampleField]; })),
                "All samples"
            );
        } else {
            sampleFilter.closest("label").style.display = "none";
        }

        if (config.filterField) {
            fillSelect(
                valueFilter,
                uniqueSorted(rows.map(function (row) { return row[config.filterField]; })),
                "All"
            );
            var filterLabel = valueFilterControl.querySelector("span");
            if (filterLabel && config.filterLabel) filterLabel.textContent = config.filterLabel;
        } else {
            valueFilterControl.style.display = "none";
        }

        var state = {
            query: "",
            sample: "",
            filterValue: "",
            columns: new Set(defaultColumns),
            page: 1
        };

        function visibleColumns() {
            return columns.filter(function (column) {
                return state.columns.has(column.field);
            });
        }

        function rebuildColumnMenu() {
            columnMenu.textContent = "";
            columns.forEach(function (column) {
                var label = document.createElement("label");
                label.className = "column-option";

                var checkbox = document.createElement("input");
                checkbox.type = "checkbox";
                checkbox.checked = state.columns.has(column.field);
                checkbox.value = column.field;

                var text = document.createElement("span");
                text.textContent = column.label;

                checkbox.addEventListener("change", function () {
                    if (checkbox.checked) {
                        state.columns.add(column.field);
                    } else if (state.columns.size > 1) {
                        state.columns.delete(column.field);
                    } else {
                        checkbox.checked = true;
                        return;
                    }
                    state.page = 1;
                    render();
                });

                label.appendChild(checkbox);
                label.appendChild(text);
                columnMenu.appendChild(label);
            });
        }

        function matches(row) {
            if (state.sample && String(row[config.sampleField] || "") !== state.sample) {
                return false;
            }
            if (state.filterValue && String(row[config.filterField] || "") !== state.filterValue) {
                return false;
            }
            if (state.query) {
                var haystack = Object.keys(row).map(function (key) {
                    return String(row[key] || "");
                }).join(" ").toLowerCase();
                if (haystack.indexOf(state.query) === -1) return false;
            }
            return true;
        }

        function render() {
            var filtered = rows.filter(matches);
            var pageCount = Math.max(1, Math.ceil(filtered.length / pageSize));
            if (state.page > pageCount) state.page = pageCount;

            var start = (state.page - 1) * pageSize;
            var end = Math.min(start + pageSize, filtered.length);
            var pageRows = filtered.slice(start, end);
            var shownColumns = visibleColumns();

            head.textContent = "";
            var headerRow = document.createElement("tr");
            shownColumns.forEach(function (column) {
                var th = document.createElement("th");
                th.textContent = column.label;
                headerRow.appendChild(th);
            });
            head.appendChild(headerRow);

            body.textContent = "";
            if (!pageRows.length) {
                var emptyRow = document.createElement("tr");
                var emptyCell = document.createElement("td");
                emptyCell.colSpan = Math.max(1, shownColumns.length);
                emptyCell.textContent = "No matching records.";
                emptyCell.style.color = "#657187";
                emptyCell.style.textAlign = "center";
                emptyCell.style.padding = "24px";
                emptyRow.appendChild(emptyCell);
                body.appendChild(emptyRow);
            } else {
                pageRows.forEach(function (row) {
                    var tr = document.createElement("tr");
                    shownColumns.forEach(function (column) {
                        var td = document.createElement("td");
                        td.textContent = row[column.field] == null ? "" : String(row[column.field]);
                        tr.appendChild(td);
                    });
                    body.appendChild(tr);
                });
            }

            if (filtered.length) {
                count.textContent = "Showing " + (start + 1) + "-" + end + " of " +
                    filtered.length + " matching records (" + rows.length + " total)";
            } else {
                count.textContent = "0 matching records (" + rows.length + " total)";
            }
            pageLabel.textContent = "Page " + state.page + " of " + pageCount;
            previous.disabled = state.page <= 1;
            next.disabled = state.page >= pageCount;
        }

        search.addEventListener("input", function () {
            state.query = search.value.trim().toLowerCase();
            state.page = 1;
            render();
        });

        sampleFilter.addEventListener("change", function () {
            state.sample = sampleFilter.value;
            state.page = 1;
            render();
        });

        valueFilter.addEventListener("change", function () {
            state.filterValue = valueFilter.value;
            state.page = 1;
            render();
        });

        previous.addEventListener("click", function () {
            if (state.page > 1) {
                state.page -= 1;
                render();
                root.scrollIntoView({block: "nearest"});
            }
        });

        next.addEventListener("click", function () {
            state.page += 1;
            render();
            root.scrollIntoView({block: "nearest"});
        });

        reset.addEventListener("click", function () {
            state.query = "";
            state.sample = "";
            state.filterValue = "";
            state.columns = new Set(defaultColumns);
            state.page = 1;
            search.value = "";
            sampleFilter.value = "";
            valueFilter.value = "";
            rebuildColumnMenu();
            render();
        });

        rebuildColumnMenu();
        render();
    }

    document.querySelectorAll(".tab-button").forEach(function (button) {
        button.addEventListener("click", function () {
            document.querySelectorAll(".tab-button").forEach(function (item) {
                var active = item === button;
                item.classList.toggle("active", active);
                item.setAttribute("aria-selected", active ? "true" : "false");
            });
            document.querySelectorAll(".tab-panel").forEach(function (panel) {
                panel.hidden = panel.id !== button.dataset.tab;
            });
        });
    });

    ["loci-table", "variants-table", "versions-table"].forEach(initDataTable);
})();
</script>
</body>
</html>
""")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", required=True)
    parser.add_argument("--versions", required=True)
    parser.add_argument(
        "--samples",
        help="Input sample sheet used by the workflow",
    )
    parser.add_argument(
        "--raw-callsets",
        nargs="*",
        default=[],
        help="Cohort concatenations of native caller tables",
    )
    parser.add_argument(
        "--callsets",
        nargs="*",
        default=[],
        help="Normalized interval/locus caller tables",
    )
    parser.add_argument(
        "--variant-callsets",
        nargs="*",
        default=[],
        help="Normalized atomic-variant caller tables",
    )
    parser.add_argument(
        "--title",
        default="HarmonizeAMR resistance report",
    )
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    root = Path(args.results_dir)

    loci = read_tsv(root / "integrated_loci.tsv")
    variants = read_tsv(root / "integrated_variants.tsv")
    locus_evidence = read_tsv(root / "evidence" / "locus_evidence.tsv")
    variant_evidence = read_tsv(root / "evidence" / "variant_evidence.tsv")
    profile_rows = read_tsv(root / "amr_profiles.tsv")
    versions = read_tsv(Path(args.versions))

    samples = sorted(
        {row.get("sample", "") for row in loci if row.get("sample")}
        | {row.get("sample", "") for row in variants if row.get("sample")}
    )

    if args.samples and Path(args.samples).is_file():
        sample_rows = read_tsv(Path(args.samples))
        sheet_samples = [
            row.get("sample", "").strip()
            for row in sample_rows
            if row.get("sample", "").strip()
        ]
        if sheet_samples:
            samples = sorted(dict.fromkeys(sheet_samples))

    profiles = {
        row.get("profile_id", "")
        for row in profile_rows
        if row.get("profile_id")
    }

    locus_count = len(loci)
    variant_count = len(variants)
    integrated_determinants = locus_count + variant_count

    unique_locus_determinants = {
        row.get("representative_determinant", "").strip()
        for row in loci
        if row.get("representative_determinant", "").strip()
    }
    unique_variants = {
        row.get("canonical_variant", "").strip()
        for row in variants
        if row.get("canonical_variant", "").strip()
    }
    unique_determinants = len(unique_locus_determinants) + len(unique_variants)

    call_count = len(locus_evidence) + len(variant_evidence)
    call_reduction = (
        100.0 * (1.0 - (integrated_determinants / call_count))
        if call_count >= integrated_determinants and call_count > 0
        else None
    )
    call_reduction_text = (
        f"{call_reduction:.1f}%"
        if call_reduction is not None
        else "—"
    )

    figures = [
        figure_card(
            root,
            "figures/amr_profile_overview.webp",
            "AMR profile overview",
            "AMR profiles, determinant prevalence, and source support.",
        ),
        figure_card(
            root,
            "figures/database_support_patterns.webp",
            "Database support patterns",
            "Observed source combinations across integrated AMR determinants.",
        ),
    ]
    figures_html = "".join(item for item in figures if item)
    if not figures_html:
        figures_html = '<div class="empty-state">No summary figures are available for this run.</div>'

    locus_cols = [
        "sample",
        "locus_id",
        "contig",
        "start",
        "end",
        "representative_determinant",
        "representative_class",
        "supporting_sources",
        "annotation_status",
        "reported_determinants",
        "reported_classes",
    ]
    locus_default_cols = [
        "sample",
        "representative_determinant",
        "representative_class",
        "supporting_sources",
        "annotation_status",
        "reported_determinants",
    ]

    variant_cols = [
        "sample",
        "variant_id",
        "gene",
        "canonical_variant",
        "variant_type",
        "variant_region",
        "contig",
        "genomic_start",
        "genomic_end",
        "resistance_class",
        "resistance_phenotype",
        "combination_context",
        "combination_status",
        "agreement_status",
        "supporting_sources",
    ]
    variant_default_cols = [
        "sample",
        "canonical_variant",
        "variant_type",
        "resistance_class",
        "resistance_phenotype",
        "agreement_status",
        "supporting_sources",
    ]

    version_cols = [
        "type",
        "component",
        "version",
    ]

    loci_table = data_table(
        loci,
        locus_cols,
        locus_default_cols,
        "loci-table",
        "Search loci, determinants, classes, or sources",
        filter_field="representative_determinant",
        filter_label="Determinant",
    )
    variants_table = data_table(
        variants,
        variant_cols,
        variant_default_cols,
        "variants-table",
        "Search genes, variants, phenotypes, or sources",
        filter_field="canonical_variant",
        filter_label="Variant",
    )
    versions_table = data_table(
        versions,
        version_cols,
        version_cols,
        "versions-table",
        "Search software, databases, or versions",
    )

    file_groups = []

    report_items = []
    workbook_candidates = sorted(root.glob("*.xlsx"))
    if workbook_candidates:
        workbook = workbook_candidates[0]
        report_items.append(file_entry(workbook, workbook.name, "Excel workbook"))

    for filename, label in [
        ("figures/amr_profile_overview.pdf", "AMR profile overview (PDF)"),
        ("figures/database_support_patterns.pdf", "Database support patterns (PDF)"),
        ("figures/amr_by_antibiotic_class.pdf", "AMR by antibiotic class (PDF)"),
    ]:
        path = root / filename
        if path.is_file():
            report_items.append(file_entry(path, filename, label))
    file_groups.append(file_group("Workbook and figures", report_items))

    raw_items = []
    for callset in args.raw_callsets:
        callset_path = Path(callset)
        if callset_path.is_file():
            href = os.path.relpath(callset_path.resolve(), root.resolve())
            raw_items.append(
                file_entry(callset_path, href, "Raw callset · " + callset_path.stem)
            )
    file_groups.append(file_group("Raw callsets", raw_items))

    files_html = "".join(group for group in file_groups if group)
    if not files_html:
        files_html = '<div class="empty-state">No downloadable files are available.</div>'

    html_doc = HTML_TEMPLATE.substitute(
        title=esc(args.title),
        sample_count=len(samples),
        determinant_count=integrated_determinants,
        locus_count=locus_count,
        variant_count=variant_count,
        unique_determinant_count=unique_determinants,
        unique_locus_count=len(unique_locus_determinants),
        unique_variant_count=len(unique_variants),
        call_count=call_count,
        call_reduction=esc(call_reduction_text),
        profile_count=len(profiles),
        figures_html=figures_html,
        loci_table=loci_table,
        variants_table=variants_table,
        files_html=files_html,
        versions_table=versions_table,
    )

    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.NamedTemporaryFile(
        "w",
        encoding="utf-8",
        dir=output_path.parent,
        delete=False,
    ) as handle:
        temporary_path = Path(handle.name)
        handle.write(html_doc)

    os.replace(temporary_path, output_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
