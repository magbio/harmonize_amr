#!/usr/bin/env python3
"""Render a lightweight static HTML index for HarmonizeAMR outputs."""
from __future__ import annotations
import argparse
import csv
import html
import os
import tempfile
from collections import Counter
from pathlib import Path


def read_tsv(path: Path):
    if not path.is_file():
        return []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def esc(value):
    return html.escape(str(value or ""))


def table(rows, columns, limit=80):
    if not rows:
        return '<p class="muted">No rows.</p>'
    body = []
    for row in rows[:limit]:
        body.append("<tr>" + "".join(f"<td>{esc(row.get(col, ''))}</td>" for col in columns) + "</tr>")
    note = f'<p class="muted">Showing first {min(len(rows), limit)} of {len(rows)} rows.</p>' if len(rows) > limit else ""
    return (
        '<div class="table-wrap"><table><thead><tr>'
        + "".join(f"<th>{esc(col)}</th>" for col in columns)
        + "</tr></thead><tbody>" + "".join(body) + "</tbody></table></div>" + note
    )


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results-dir", required=True)
    p.add_argument("--versions", required=True)
    # p.add_argument("--validation", help="Input and coordinate validation report")
    # p.add_argument("--variant-validation", help="Variant-callset validation report")
    p.add_argument("--samples", help="Input sample sheet used by the workflow")
    p.add_argument("--raw-callsets", nargs="*", default=[], help="Cohort concatenations of native caller tables")
    p.add_argument("--callsets", nargs="*", default=[], help="Normalized interval/locus caller tables")
    p.add_argument("--variant-callsets", nargs="*", default=[], help="Normalized atomic-variant caller tables")
    p.add_argument("--title", default="HarmonizeAMR resistance report")
    p.add_argument("--output", required=True)
    args = p.parse_args()

    root = Path(args.results_dir)
    loci = read_tsv(root / "integrated_loci.tsv")
    variants = read_tsv(root / "integrated_variants.tsv")
    support = read_tsv(root / "evidence" / "database_support.tsv")
    profile_rows = read_tsv(root / "amr_profiles.tsv")
    versions = read_tsv(Path(args.versions))
    # validation = read_tsv(Path(args.validation))
    # variant_validation = read_tsv(Path(args.variant_validation)) if args.variant_validation else []
    samples = sorted(
        {r.get("sample", "") for r in loci if r.get("sample")}
        | {r.get("sample", "") for r in variants if r.get("sample")}
    )
    if args.samples and Path(args.samples).is_file():
        sample_rows = read_tsv(Path(args.samples))
        sheet_samples = [row.get("sample", "").strip() for row in sample_rows if row.get("sample", "").strip()]
        if sheet_samples:
            samples = sorted(dict.fromkeys(sheet_samples))
    sources = set()
    for row in [*loci, *variants]:
        for source in (row.get("supporting_sources") or "").split(";"):
            if source.strip():
                sources.add(source.strip())
    profiles = {r.get("profile_id", "") for r in profile_rows if r.get("profile_id")}
    status = Counter(r.get("annotation_status", "") or "Unspecified" for r in loci)
    variant_status = Counter(r.get("agreement_status", "") or "Unspecified" for r in variants)

    downloads = []
    workbook_candidates = sorted(root.glob("*.xlsx"))
    download_specs = []
    if workbook_candidates:
        download_specs.append((workbook_candidates[0].name, "Excel workbook"))
    download_specs.extend([
        ("integrated_loci.tsv", "Integrated loci"),
        ("integrated_variants.tsv", "Integrated variants"),
        ("amr_profiles.tsv", "AMR profiles"),
        ("evidence/locus_evidence.tsv", "Locus source evidence"),
        ("evidence/variant_evidence.tsv", "Variant source evidence"),
        ("evidence/duplicated_hits.tsv", "Removed exact duplicates"),
        ("evidence/database_support.tsv", "Database support"),
        ("figures/database_support_patterns.pdf", "Database support figure (PDF)"),
        ("figures/amr_profile_overview.pdf", "AMR profile figure (PDF)"),
        ("figures/amr_by_antibiotic_class.pdf", "AMR by antibiotic class (PDF)"),
    ])
    for filename, label in download_specs:
        if (root / filename).is_file():
            downloads.append(f'<a class="download" href="{esc(filename)}">{esc(label)}</a>')
    for callset in args.raw_callsets:
        callset_path = Path(callset)
        if callset_path.is_file():
            href = os.path.relpath(callset_path.resolve(), root.resolve())
            label = "Raw callset: " + callset_path.stem
            downloads.append(f'<a class="download secondary" href="{esc(href)}">{esc(label)}</a>')
    # for callset in args.callsets:
    #     callset_path = Path(callset)
    #     if callset_path.is_file():
    #         href = os.path.relpath(callset_path.resolve(), root.resolve())
    #         label = "Locus callset: " + callset_path.stem
    #         downloads.append(f'<a class="download secondary" href="{esc(href)}">{esc(label)}</a>')
    # for callset in args.variant_callsets:
    #     callset_path = Path(callset)
    #     if callset_path.is_file():
    #         href = os.path.relpath(callset_path.resolve(), root.resolve())
    #         label = "Variant callset: " + callset_path.stem
    #         downloads.append(f'<a class="download secondary" href="{esc(href)}">{esc(label)}</a>')

    figures = []
    for filename, caption in [
        ("figures/amr_profile_overview.webp", "AMR profiles, determinant prevalence and source support"),
        ("figures/database_support_patterns.webp", "Observed source combinations across integrated AMR determinants"),
    ]:
        if (root / filename).is_file():
            figures.append(f'<figure><img src="{esc(filename)}" alt="{esc(caption)}"><figcaption>{esc(caption)}</figcaption></figure>')

    # pattern_rows = [r for r in support if r.get("summary_type") == "source_pattern"]
    locus_cols = ["sample", "locus_id", "contig", "start", "end", "representative_determinant", "representative_class", "annotation_status", "reported_determinants", "reported_classes", "supporting_sources"]
    variant_cols = [
        "sample", "variant_id", "gene", "canonical_variant",
        "variant_type", "variant_region", "contig", "genomic_start",
        "genomic_end", "resistance_class", "resistance_phenotype",
        "combination_context", "combination_status", "agreement_status",
        "supporting_sources",
    ]
    version_cols = [
        "type", "component", "version_or_database", "provenance_file", "sha256"
    ]
    # validation_cols = ["check_type", "item", "sample", "status", "records", "sha256", "details"]
    # variant_validation_cols = ["severity", "code", "file", "line", "sample", "source", "message"]

    status_html = "".join(f'<span class="pill">{esc(k)}: {v}</span>' for k, v in sorted(status.items()))
    variant_status_html = "".join(f'<span class="pill">Variants - {esc(k)}: {v}</span>' for k, v in sorted(variant_status.items()))
    html_doc = f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(args.title)}</title>
<style>
:root{{--bg:#f7f4ef;--card:#fff;--ink:#27231f;--muted:#6f675f;--line:#ddd4ca;--accent:#9a4d24;--soft:#f0e5d9}}
*{{box-sizing:border-box}} body{{margin:0;background:var(--bg);color:var(--ink);font:15px/1.5 system-ui,-apple-system,Segoe UI,sans-serif}}
main{{max-width:1480px;margin:auto;padding:30px}} h1{{font-size:30px;margin:0 0 5px}} h2{{margin-top:34px}} .lead{{color:var(--muted);max-width:900px}}
.cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:12px;margin:24px 0}} .card{{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:17px}}
.card strong{{display:block;font-size:28px}} .card span{{color:var(--muted)}} .downloads{{display:flex;flex-wrap:wrap;gap:9px}} .download{{background:var(--accent);color:#fff;text-decoration:none;padding:8px 11px;border-radius:8px}} .download.secondary{{background:#6f675f}}
figure{{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:12px;margin:18px 0}} figure img{{width:100%;height:auto;display:block}} figcaption{{color:var(--muted);padding-top:8px}}
.table-wrap{{overflow:auto;background:var(--card);border:1px solid var(--line);border-radius:10px}} table{{border-collapse:collapse;width:100%;font-size:13px}} th,td{{padding:8px 10px;border-bottom:1px solid var(--line);text-align:left;white-space:nowrap}} th{{position:sticky;top:0;background:var(--soft)}}
.pill{{display:inline-block;background:var(--soft);border:1px solid var(--line);border-radius:999px;padding:4px 9px;margin:3px 5px 3px 0}} .muted{{color:var(--muted)}} code{{background:var(--soft);padding:2px 5px;border-radius:4px}}
</style></head><body><main>
<h1>{esc(args.title)}</h1>
<p class="lead">Assembly-based antimicrobial-resistance reconciliation with separate gene/locus and sequence-variant result tables. Caller- and database-specific evidence remains traceable in the detailed outputs.</p>
<div class="cards">
<div class="card"><strong>{len(samples)}</strong><span>samples</span></div>
<div class="card"><strong>{len(loci)}</strong><span>integrated loci</span></div>
<div class="card"><strong>{len(variants)}</strong><span>integrated variants</span></div>
<div class="card"><strong>{len(sources)}</strong><span>evidence sources</span></div>
<div class="card"><strong>{len(profiles)}</strong><span>AMR profiles</span></div>
</div>
<div>{status_html}{variant_status_html}</div>
<h2>Downloads</h2><div class="downloads">{''.join(downloads)}</div>
<h2>Visual overview</h2>{''.join(figures) if figures else '<p class="muted">Figures were disabled for this run.</p>'}
    <h2>Integrated loci</h2>{table(loci, locus_cols, 100)}
    <h2>Integrated variants</h2>{table(variants, variant_cols, 100)}
    <h2>Software and database provenance</h2>{table(versions, version_cols, 200)}
<p class="muted">This HTML page is a presentation layer only. Biological reconciliation is performed by HarmonizeAMR; consult <code>evidence/locus_evidence.tsv</code> for interval-source provenance and <code>evidence/variant_evidence.tsv</code> for mutation-source provenance.</p>
</main></body></html>'''
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "w", encoding="utf-8", dir=out.parent, delete=False
    ) as handle:
        temporary = Path(handle.name)
        handle.write(html_doc)
    os.replace(temporary, out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
