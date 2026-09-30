#!/usr/bin/env python3
"""Styled Excel export for HarmonizeAMR.

This module contains only workbook-generation code. It is imported lazily by
``harmonize_amr.py`` when Excel output is enabled. Keeping it separate
means the core AMR integration can still run with ``--no-excel``.
"""

import os
import re
import tempfile
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple
from xml.sax.saxutils import escape, quoteattr


EXCEL_MODULE_VERSION = "2.5.0"


class ExcelExportError(RuntimeError):
    """Raised when the optional styled Excel export cannot be created safely."""

@dataclass(frozen=True)
class ExcelHyperlink:
    """Describe one internal workbook hyperlink."""

    cell: str
    location: str
    display: str


@dataclass
class ExcelWorksheet:
    """Hold the data and layout for one styled worksheet."""

    name: str
    rows: List[List[object]]
    column_widths: Dict[int, float]
    row_styles: Dict[int, int]
    column_styles: Dict[int, int]
    cell_styles: Dict[Tuple[int, int], int]
    merges: List[str]
    hyperlinks: List[ExcelHyperlink]
    row_heights: Dict[int, float]
    freeze_rows: int = 0
    freeze_columns: int = 0
    auto_filter: str = ""
    tab_color: str = "ED7414"

# =============================================================================
# CONVERT A ONE-BASED COLUMN NUMBER TO AN EXCEL COLUMN LABEL
# =============================================================================
# Purpose:
#     Convert a one-based column number to an Excel column label.
#
#     Utility for translating numeric worksheet positions to Excel A, B, ..., AA
#     notation used throughout XML generation.
#
# Inputs:
#     column (int): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def excel_column_name(column: int) -> str:
    """Convert a one-based column number to an Excel column label."""

    if column < 1:
        raise ValueError("Excel column numbers start at 1")
    label = ""
    while column:
        column, remainder = divmod(column - 1, 26)
        label = chr(65 + remainder) + label
    return label

# =============================================================================
# RETURN AN A1-STYLE CELL REFERENCE FOR ONE-BASED ROW AND COLUMN VALUES
# =============================================================================
# Purpose:
#     Return an A1-style cell reference for one-based row and column values.
#
#     Combines one-based row/column numbers into A1 references required by
#     worksheet XML, merges, hyperlinks and filters.
#
# Inputs:
#     row (int): input used by this operation.
#     column (int): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def excel_cell_reference(row: int, column: int) -> str:
    """Return an A1-style cell reference for one-based row and column values."""

    return f"{excel_column_name(column)}{row}"

# =============================================================================
# ESCAPE A VALUE FOR SAFE PLACEMENT IN XML TEXT CONTENT
# =============================================================================
# Purpose:
#     Escape a value for safe placement in XML text content.
#
#     Removes XML-invalid control characters, limits text to Excel cell length
#     and escapes markup characters before serialization.
#
# Inputs:
#     value (object): input value to validate, normalize or serialize.
#
# Returns:
#     str.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def xml_text(value: object) -> str:
    """Escape a value for safe placement in XML text content."""

    cleaned = re.sub(r"[\x00-\x08\x0B\x0C\x0E-\x1F]", "�", str(value))
    return escape(cleaned[:32767], {'"': "&quot;"})

# =============================================================================
# RETURN A FINITE NUMERIC VALUE FOR EXCEL OR ``NONE`` FOR NON-NUMBERS
# =============================================================================
# Purpose:
#     Return a finite numeric value for Excel or ``None`` for non-numbers.
#
#     Distinguishes real finite numeric values from booleans, infinities, NaN
#     and text so cells receive the correct XML type.
#
# Inputs:
#     value (object): input value to validate, normalize or serialize.
#
# Returns:
#     Optional[float].
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def finite_excel_number(value: object) -> Optional[float]:
    """Return a finite numeric value for Excel or ``None`` for non-numbers."""

    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        number = float(value)
        if number == number and abs(number) != float("inf"):
            return number
    return None

# =============================================================================
# SERIALIZE ONE WORKSHEET CELL USING INLINE STRINGS FOR SAFE OFFLINE USE
# =============================================================================
# Purpose:
#     Serialize one worksheet cell using inline strings for safe offline use.
#
#     Serializes one styled cell as either a numeric cell or inline string,
#     avoiding a shared-strings dependency.
#
# Inputs:
#     reference (str): input used by this operation.
#     value (object): input value to validate, normalize or serialize.
#     style (int): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def excel_cell_xml(reference: str, value: object, style: int) -> str:
    """Serialize one worksheet cell using inline strings for safe offline use."""

    numeric = finite_excel_number(value)
    if numeric is not None:
        rendered = str(int(numeric)) if numeric.is_integer() else format(numeric, ".15g")
        return f'<c r="{reference}" s="{style}"><v>{rendered}</v></c>'
    text_value = "" if value is None else str(value)
    preserve = ' xml:space="preserve"' if text_value[:1].isspace() or text_value[-1:].isspace() else ""
    return (
        f'<c r="{reference}" s="{style}" t="inlineStr"><is>'
        f'<t{preserve}>{xml_text(text_value)}</t></is></c>'
    )

# =============================================================================
# RETURN THE COMPACT HARMONIZEAMR COLOR AND NUMBER-FORMAT STYLE CATALOGUE
# =============================================================================
# Purpose:
#     Return the compact HarmonizeAMR color and number-format style catalogue.
#
#     Defines the fixed workbook style catalogue, including fonts, fills,
#     borders, wrapping and numeric formats.
#
# Returns:
#     str.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def excel_styles_xml() -> str:
    """Return the compact HarmonizeAMR color and number-format style catalogue."""

    return """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <numFmts count="5">
    <numFmt numFmtId="164" formatCode="0.0%"/>
    <numFmt numFmtId="165" formatCode="0.000"/>
    <numFmt numFmtId="166" formatCode="#,##0"/>
    <numFmt numFmtId="167" formatCode="0.0"/>
    <numFmt numFmtId="168" formatCode="0.00"/>
  </numFmts>
  <fonts count="9">
    <font><sz val="8"/><color rgb="FF463C32"/><name val="Arial"/><family val="2"/></font>
    <font><b/><sz val="20"/><color rgb="FFFFFFFF"/><name val="Arial"/><family val="2"/></font>
    <font><i/><sz val="10"/><color rgb="FF756A60"/><name val="Arial"/><family val="2"/></font>
    <font><b/><sz val="11"/><color rgb="FFFFFFFF"/><name val="Arial"/><family val="2"/></font>
    <font><b/><sz val="10"/><color rgb="FFFFFFFF"/><name val="Arial"/><family val="2"/></font>
    <font><b/><sz val="10"/><color rgb="FFC45108"/><name val="Arial"/><family val="2"/></font>
    <font><b/><sz val="10"/><color rgb="FF4A4034"/><name val="Arial"/><family val="2"/></font>
    <font><b/><u/><sz val="10"/><color rgb="FFC45108"/><name val="Arial"/><family val="2"/></font>
    <font><b/><u/><sz val="8"/><color rgb="FFC45108"/><name val="Arial"/><family val="2"/></font>
  </fonts>
  <fills count="8">
    <fill><patternFill patternType="none"/></fill>
    <fill><patternFill patternType="gray125"/></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FF4A4034"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFED7414"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FF8B7965"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFF7F2EC"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFFFF3DF"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFFCE6D6"/><bgColor indexed="64"/></patternFill></fill>
  </fills>
  <borders count="3">
    <border><left/><right/><top/><bottom/><diagonal/></border>
    <border><left style="thin"><color rgb="FFD9CBBB"/></left><right style="thin"><color rgb="FFD9CBBB"/></right><top style="thin"><color rgb="FFD9CBBB"/></top><bottom style="medium"><color rgb="FFED7414"/></bottom><diagonal/></border>
    <border><left/><right/><top/><bottom style="thin"><color rgb="FFE3D8CC"/></bottom><diagonal/></border>
  </borders>
  <cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>
  <cellXfs count="21">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>
    <xf numFmtId="0" fontId="1" fillId="2" borderId="0" xfId="0" applyFont="1" applyFill="1"><alignment vertical="center"/></xf>
    <xf numFmtId="0" fontId="2" fillId="5" borderId="0" xfId="0" applyFont="1" applyFill="1"><alignment vertical="center" wrapText="1"/></xf>
    <xf numFmtId="0" fontId="3" fillId="3" borderId="0" xfId="0" applyFont="1" applyFill="1"><alignment vertical="center"/></xf>
    <xf numFmtId="0" fontId="4" fillId="4" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>
    <xf numFmtId="0" fontId="0" fillId="0" borderId="2" xfId="0" applyBorder="1"><alignment vertical="center"/></xf>
    <xf numFmtId="0" fontId="5" fillId="5" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1"><alignment horizontal="center" vertical="center"/></xf>
    <xf numFmtId="166" fontId="6" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyBorder="1"><alignment horizontal="center" vertical="center"/></xf>
    <xf numFmtId="0" fontId="7" fillId="0" borderId="2" xfId="0" applyFont="1" applyBorder="1"><alignment vertical="center"/></xf>
    <xf numFmtId="0" fontId="0" fillId="6" borderId="1" xfId="0" applyFill="1" applyBorder="1"><alignment vertical="top" wrapText="1"/></xf>
    <xf numFmtId="164" fontId="0" fillId="0" borderId="2" xfId="0" applyNumberFormat="1" applyBorder="1"><alignment horizontal="right" vertical="center"/></xf>
    <xf numFmtId="165" fontId="0" fillId="0" borderId="2" xfId="0" applyNumberFormat="1" applyBorder="1"><alignment horizontal="right" vertical="center"/></xf>
    <xf numFmtId="166" fontId="0" fillId="0" borderId="2" xfId="0" applyNumberFormat="1" applyBorder="1"><alignment horizontal="right" vertical="center"/></xf>
    <xf numFmtId="0" fontId="2" fillId="0" borderId="0" xfId="0" applyFont="1"><alignment vertical="center" wrapText="1"/></xf>
    <xf numFmtId="0" fontId="5" fillId="6" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1"><alignment vertical="center" wrapText="1"/></xf>
    <xf numFmtId="167" fontId="0" fillId="0" borderId="2" xfId="0" applyNumberFormat="1" applyBorder="1"><alignment horizontal="right" vertical="center"/></xf>
    <xf numFmtId="0" fontId="0" fillId="0" borderId="2" xfId="0" applyBorder="1"><alignment vertical="top" wrapText="1"/></xf>
    <xf numFmtId="166" fontId="6" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1"><alignment horizontal="center" vertical="center"/></xf>
    <xf numFmtId="164" fontId="6" fillId="0" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1"><alignment horizontal="center" vertical="center"/></xf>
    <xf numFmtId="0" fontId="6" fillId="0" borderId="0" xfId="0" applyFont="1"><alignment horizontal="left" vertical="center"/></xf>
    <xf numFmtId="0" fontId="8" fillId="0" borderId="2" xfId="0" applyFont="1" applyBorder="1"><alignment vertical="center"/></xf>
  </cellXfs>
  <cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>
</styleSheet>"""

# =============================================================================
# SERIALIZE ONE WORKSHEET WITH STYLES, FILTERS, FROZEN PANES AND LINKS
# =============================================================================
# Purpose:
#     Serialize one worksheet with styles, filters, frozen panes and links.
#
#     Serializes an ExcelWorksheet model into worksheet XML including
#     dimensions, widths, row heights, panes, filters, merges and internal
#     hyperlinks.
#
# Inputs:
#     sheet (ExcelWorksheet): input used by this operation.
#     selected (bool): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def worksheet_xml(sheet: ExcelWorksheet, selected: bool) -> str:
    """Serialize one worksheet with styles, filters, frozen panes and links."""

    max_columns = max((len(row) for row in sheet.rows), default=1)
    max_rows = max(len(sheet.rows), 1)
    dimension = f"A1:{excel_cell_reference(max_rows, max_columns)}"
    view_attributes = ' workbookViewId="0"' + (' tabSelected="1"' if selected else "")
    pane = ""
    if sheet.freeze_rows or sheet.freeze_columns:
        pane_attributes = []
        if sheet.freeze_columns:
            pane_attributes.append(f'xSplit="{sheet.freeze_columns}"')
        if sheet.freeze_rows:
            pane_attributes.append(f'ySplit="{sheet.freeze_rows}"')
        pane_attributes.extend([
            f'topLeftCell="{excel_cell_reference(sheet.freeze_rows + 1, sheet.freeze_columns + 1)}"',
            'activePane="bottomRight"',
            'state="frozen"',
        ])
        pane = "<pane " + " ".join(pane_attributes) + "/>"

    columns = "".join(
        f'<col min="{index}" max="{index}" width="{width:.2f}" customWidth="1"/>'
        for index, width in sorted(sheet.column_widths.items())
    )
    row_xml: List[str] = []
    for row_index, row in enumerate(sheet.rows, start=1):
        row_style = sheet.row_styles.get(row_index)
        cell_parts = []
        for column_index, value in enumerate(row, start=1):
            style = sheet.cell_styles.get(
                (row_index, column_index),
                row_style if row_style is not None else sheet.column_styles.get(column_index, 5),
            )
            cell_parts.append(excel_cell_xml(excel_cell_reference(row_index, column_index), value, style))
        height = sheet.row_heights.get(row_index)
        height_attribute = f' ht="{height:.2f}" customHeight="1"' if height else ""
        row_xml.append(f'<row r="{row_index}"{height_attribute}>' + "".join(cell_parts) + "</row>")

    merges = ""
    if sheet.merges:
        merges = f'<mergeCells count="{len(sheet.merges)}">' + "".join(
            f'<mergeCell ref={quoteattr(reference)}/>' for reference in sheet.merges
        ) + "</mergeCells>"
    filters = f'<autoFilter ref={quoteattr(sheet.auto_filter)}/>' if sheet.auto_filter else ""
    links = ""
    if sheet.hyperlinks:
        links = "<hyperlinks>" + "".join(
            f'<hyperlink ref={quoteattr(link.cell)} location={quoteattr(link.location)} display={quoteattr(link.display)}/>'
            for link in sheet.hyperlinks
        ) + "</hyperlinks>"
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        f'<sheetPr><tabColor rgb="FF{sheet.tab_color}"/></sheetPr>'
        f'<dimension ref="{dimension}"/><sheetViews><sheetView{view_attributes}>{pane}</sheetView></sheetViews>'
        '<sheetFormatPr defaultRowHeight="15"/>'
        f'<cols>{columns}</cols><sheetData>{"".join(row_xml)}</sheetData>'
        f'{filters}{merges}{links}</worksheet>'
    )

# =============================================================================
# CREATE THE WORKBOOK MANIFEST WITH AN EXPLICIT SHEET ORDER
# =============================================================================
# Purpose:
#     Create the workbook manifest with an explicit sheet order.
#
#     Builds the workbook-level sheet manifest in the requested order.
#
# Inputs:
#     sheets (Sequence[ExcelWorksheet]): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def workbook_xml(sheets: Sequence[ExcelWorksheet]) -> str:
    """Create the workbook manifest with an explicit sheet order."""

    sheet_nodes = "".join(
        f'<sheet name={quoteattr(sheet.name)} sheetId="{index}" r:id="rId{index}"/>'
        for index, sheet in enumerate(sheets, start=1)
    )
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        '<bookViews><workbookView xWindow="0" yWindow="0" windowWidth="24000" windowHeight="14000"/></bookViews>'
        f'<sheets>{sheet_nodes}</sheets><calcPr calcId="191029" fullCalcOnLoad="1"/></workbook>'
    )

# =============================================================================
# CREATE RELATIONSHIPS FROM THE WORKBOOK TO SHEETS AND STYLES
# =============================================================================
# Purpose:
#     Create relationships from the workbook to sheets and styles.
#
#     Links workbook.xml to each worksheet XML part and the shared style
#     catalogue.
#
# Inputs:
#     sheet_count (int): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def workbook_relationships_xml(sheet_count: int) -> str:
    """Create relationships from the workbook to sheets and styles."""

    relationships = "".join(
        f'<Relationship Id="rId{index}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet{index}.xml"/>'
        for index in range(1, sheet_count + 1)
    )
    relationships += (
        f'<Relationship Id="rId{sheet_count + 1}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>'
    )
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        + relationships + '</Relationships>'
    )


# =============================================================================
# LIST THE XML PARTS CONTAINED IN THE XLSX PACKAGE
# =============================================================================
# Purpose:
#     List the XML parts contained in the XLSX package.
#
#     Declares MIME/content types for every XML part included in the generated
#     XLSX archive.
#
# Inputs:
#     sheets (Sequence[ExcelWorksheet]): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def content_types_xml(sheets: Sequence[ExcelWorksheet]) -> str:
    """List the XML parts contained in the XLSX package."""

    overrides = [
        '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>',
        '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>',
    ]
    overrides.extend(
        f'<Override PartName="/xl/worksheets/sheet{index}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
        for index in range(1, len(sheets) + 1)
    )
    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        + "".join(overrides) + '</Types>'
    )


# =============================================================================
# WRITE XLSX PACKAGE
# =============================================================================
# Purpose:
#     Write the styled multi-sheet workbook using only Python's standard
#     library.
#
#     Packages all XML parts into an XLSX ZIP archive through a temporary file
#     so incomplete workbooks are never published.
#
# Inputs:
#     path (Path): filesystem path operated on by the function.
#     sheets (Sequence[ExcelWorksheet]): input used by this operation.
#     force (bool): whether an existing output may be replaced.
#
# Returns:
#     None.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def write_xlsx_package(path: Path, sheets: Sequence[ExcelWorksheet], force: bool) -> None:
    """Write the styled multi-sheet workbook using only Python's standard library."""

    if path.exists() and not force:
        raise ExcelExportError(f"Output already exists: {path}; use --force to replace it")
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, suffix=".xlsx", delete=False) as handle:
        temporary_path = Path(handle.name)
    try:
        with zipfile.ZipFile(temporary_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
            archive.writestr("[Content_Types].xml", content_types_xml(sheets))
            archive.writestr("_rels/.rels", root_relationships_xml())
            archive.writestr("xl/workbook.xml", workbook_xml(sheets))
            archive.writestr("xl/_rels/workbook.xml.rels", workbook_relationships_xml(len(sheets)))
            archive.writestr("xl/styles.xml", excel_styles_xml())
            for index, sheet in enumerate(sheets, start=1):
                archive.writestr(
                    f"xl/worksheets/sheet{index}.xml",
                    worksheet_xml(sheet, selected=index == 1),
                )
        os.replace(temporary_path, path)
    except Exception:
        temporary_path.unlink(missing_ok=True)
        raise

# =============================================================================
# CREATE THE PACKAGE-LEVEL RELATIONSHIP TO THE WORKBOOK
# =============================================================================
# Purpose:
#     Create the package-level relationship to the workbook.
#
#     Creates the package-level relationship that points Excel-compatible
#     readers to xl/workbook.xml.
#
# Returns:
#     str.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def root_relationships_xml() -> str:
    """Create the package-level relationship to the workbook."""

    return """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>
</Relationships>"""

EXCEL_HEADER_LABELS = {
    "locus_id": "Locus ID",
    "sample": "Sample",
    "contig": "Contig",
    "reported_contig": "Reported contig",
    "start": "Start",
    "end": "End",
    "strand": "Strand",
    "feature_type": "Feature type",
    "representative_determinant": "Representative determinant",
    "representative_family": "Representative family",
    "representative_class": "Resistance class",
    "representative_source": "Representative source",
    "annotation_status": "Annotation status",
    "class_metadata_complete": "Class metadata complete",
    "within_source_annotation_conflict": "Within-source conflict",
    "determinant_comparison_keys": "Determinant comparison keys",
    "resistance_class_comparison_keys": "Class comparison keys",
    "reported_determinants": "All reported labels",
    "supporting_source_count": "Source count",
    "supporting_call_count": "Call count",
    "supporting_sources": "Supporting sources",
    "support_pattern": "Source combination",
    "minimum_pairwise_reciprocal_overlap": "Min reciprocal overlap",
    "best_identity_percent": "Best identity (%)",
    "best_coverage_percent": "Best coverage (%)",
    "database_versions": "Database versions",
    "locus_annotation_status": "Locus annotation status",
    "locus_representative_determinant": "Locus representative",
    "clustering_assessment": "Clustering assessment",
    "overlap_to_locus_anchor": "Overlap to anchor",
    "row_id": "Source row ID",
    "source": "Evidence source",
    "determinant": "Reported determinant",
    "determinant_family": "Reported family",
    "resistance_class": "Reported class",
    "resistance_mechanism": "Resistance mechanism",
    "normalized_determinant_key": "Normalized determinant key",
    "normalized_class_key": "Normalized class key",
    "identity_percent": "Identity (%)",
    "coverage_percent": "Coverage (%)",
    "reported_coverage": "Reported coverage",
    "coverage_metric": "Coverage metric",
    "database_version": "Database version",
    "gene": "Gene",
    "position": "Mutation position",
    "native_method": "Native method",
    "accession": "Accession",
    "description": "Description",
    "input_file": "Input file",
    "input_line": "Input line",
    "variant_id": "Variant ID",
    "source_variant_id": "Source variant ID",
    "occurrence_resolution": "Occurrence resolution",
    "occurrence_assignment": "Occurrence assignment",
    "reference_region": "Reference region",
    "ref_nt": "Reference nucleotide",
    "alt_nt": "Alternative nucleotide",
    "ref_codon": "Reference codon",
    "alt_codon": "Alternative codon",
    "ref_aa": "Reference amino acid",
    "alt_aa": "Alternative amino acid",
    "nucleotide_change": "Nucleotide change",
    "codon_change": "Codon change",
    "genomic_start": "Genomic start",
    "genomic_end": "Genomic end",
    "canonical_variant": "Variant",
    "variant_type": "Variant type",
    "variant_region": "Variant region",
    "resistance_phenotype": "Resistance / phenotype",
    "direct_phenotype": "Direct phenotype",
    "combination_phenotype": "Combination phenotype",
    "combination_context": "Combination / context",
    "combination_status": "Combination status",
    "combination_id": "Combination ID",
    "linked_variant_ids": "Linked variant IDs",
    "linked_biological_variant_ids": "Linked biological variant IDs",
    "biological_support_status": "Biological support status",
    "biological_source_count": "Biological source count",
    "biological_supporting_sources": "Biological supporting sources",
    "ambiguous_supporting_sources": "Ambiguous supporting sources",
    "reference_accessions": "Reference accessions",
    "native_method": "Native method/model",
    "database_species": "Database species",
    "parent_model_id": "Parent model ID",
    "parent_model_label": "Parent model label",
    "parent_variant_set": "Parent variant set",
    "parent_variant_set_semantics": "Parent variant set semantics",
    "card_parent_model_id": "CARD Parent model ID",
    "card_parent_model_label": "CARD Parent model label",
    "card_parent_variant_set": "CARD Parent variant set",
    "card_parent_variant_set_semantics": "CARD Parent variant set semantics",
    "phenotype_rule_source": "Phenotype / rule source",
    "agreement_status": "Annotation status",
    "pointfinder_reported_phenotype": "PointFinder Reported Phenotype",
    "pointfinder_reported_mechanism": "PointFinder Reported Mechanism",
    "pointfinder_combination_context": "PointFinder Combination / context",
    "pointfinder_combination_status": "PointFinder Combination status",
    "pointfinder_notes": "PointFinder Notes",
    "reported_phenotype": "Other-source Reported Phenotype",
    "mechanism": "Other-source Reported Mechanism",
    "notes": "Other-source Notes",
    "reported_variant": "Reported Variant (original method)",
    "reference_accession": "Reference Accession",
    "all_reported_variants": "All reported variants",
    "all_reported_classes": "All reported classes",
    "source_count": "Source count",
    "reported_classes": "All reported classes",
    "supporting_source_count": "Source count",
    "minimum_pairwise_reciprocal_overlap": "Min reciprocal overlap",
    "best_identity_percent": "Best identity (%)",
    "best_coverage_percent": "Best coverage (%)",
    "representative_class": "Resistance class",
    "annotation_status": "Annotation status",
    "reported_determinants": "All reported labels",
}

# =============================================================================
# RETURN A CONCISE HUMAN-READABLE LABEL FOR A MACHINE-READABLE FIELD
# =============================================================================
# Purpose:
#     Return a concise human-readable label for a machine-readable field.
#
#     Maps machine field names to concise microbiologist-facing column titles
#     while retaining a generic title-case fallback.
#
# Inputs:
#     field (str): input used by this operation.
#
# Returns:
#     str.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def excel_header_label(field: str) -> str:
    """Return a concise human-readable label for a machine-readable field."""

    return EXCEL_HEADER_LABELS.get(field, field.replace("_", " ").title())

# =============================================================================
# CHOOSE A READABLE BOUNDED WIDTH FROM A COLUMN HEADER AND ITS VALUES
# =============================================================================
# Purpose:
#     Choose a readable bounded width from a column header and its values.
#
#     Chooses bounded worksheet widths from field identity, header length and
#     observed cell contents to keep large evidence tables readable.
#
# Inputs:
#     field (str): input used by this operation.
#     header (str): input used by this operation.
#     values (Sequence[object]): collection of input values.
#
# Returns:
#     float.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def excel_table_width(field: str, header: str, values: Sequence[object]) -> float:
    """Choose a readable bounded width from a column header and its values."""

    explicit = {
        "sample": 16,
        "locus_id": 23,
        "contig": 24,
        "reported_contig": 28,
        "start": 12,
        "end": 12,
        "strand": 9,
        "feature_type": 16,
        "representative_determinant": 27,
        "representative_family": 25,
        "representative_class": 25,
        "annotation_status": 23,
        "determinant_comparison_keys": 31,
        "resistance_class_comparison_keys": 32,
        "reported_determinants": 34,
        "supporting_sources": 34,
        "support_pattern": 38,
        "database_versions": 32,
        "clustering_assessment": 62,
        "resistance_mechanism": 34,
        "description": 52,
        "input_file": 34,
        "row_id": 25,
        "native_method": 24,
    }
    if field in explicit:
        return explicit[field]
    measured = len(header) + 2
    for value in values[:3000]:
        measured = max(measured, min(len(str(value)), 30) + 2)
    return float(max(10, min(measured, 30)))

# =============================================================================
# BUILD A COMPACT, FILTERABLE DATA WORKSHEET WITH A RETURN LINK
# =============================================================================
# Purpose:
#     Build a compact, filterable data worksheet with a return link.
#
#     Builds a standard filterable results/evidence sheet with title rows,
#     human-readable headers, widths, numeric styles and a return-to-overview
#     link.
#
# Inputs:
#     name (str): input used by this operation.
#     title (str): input used by this operation.
#     note (str): input used by this operation.
#     fields (Sequence[str]): input used by this operation.
#     records (Sequence[Mapping[str, object]]): input used by this
#         operation.
#     numeric_styles (Mapping[str, int]): input used by this operation.
#     freeze_columns (int): input used by this operation.
#     tab_color (str): input used by this operation.
#     preserve_unknown_headers (bool): input used by this operation.
#     header_overrides (Optional[Mapping[str, str]]): input used by this
#         operation.
#
# Returns:
#     ExcelWorksheet.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def table_worksheet(
    name: str,
    title: str,
    note: str,
    fields: Sequence[str],
    records: Sequence[Mapping[str, object]],
    numeric_styles: Mapping[str, int],
    freeze_columns: int,
    tab_color: str,
    preserve_unknown_headers: bool = False,
    header_overrides: Optional[Mapping[str, str]] = None,
) -> ExcelWorksheet:
    """Build a compact, filterable data worksheet with a return link."""

    if len(records) > 1_048_572:
        raise ExcelExportError(
            f"Worksheet {name!r} would exceed Excel's row limit; use the complete TSV output instead"
        )
    if len(fields) > 16_384:
        raise ExcelExportError(f"Worksheet {name!r} would exceed Excel's column limit")
    overrides = dict(header_overrides or {})
    headers = [
        overrides.get(
            field,
            EXCEL_HEADER_LABELS.get(
                field,
                field if preserve_unknown_headers else field.replace("_", " ").title(),
            ),
        )
        for field in fields
    ]
    width = len(fields)
    rows: List[List[object]] = [
        [title, *([""] * (width - 1))],
        [note, *([""] * (width - 1))],
        ["← Back to Overview", *([""] * (width - 1))],
        headers,
    ]
    rows.extend([[record.get(field, "") for field in fields] for record in records])
    column_widths = {
        index: excel_table_width(field, headers[index - 1], [record.get(field, "") for record in records])
        for index, field in enumerate(fields, start=1)
    }
    # Keep the navigation link fully visible.
    column_widths[1] = max(column_widths.get(1, 0), 22)
    
    return ExcelWorksheet(
        name=name,
        rows=rows,
        column_widths=column_widths,
        row_styles={1: 1, 2: 2, 4: 4},
        column_styles={index: numeric_styles.get(field, 5) for index, field in enumerate(fields, start=1)},
        cell_styles={(3, 1): 20},
        merges=[f"A1:{excel_column_name(width)}1", f"A2:{excel_column_name(width)}2"],
        hyperlinks=[ExcelHyperlink("A3", "'Overview'!A1", "Back to Overview")],
        row_heights={1: 30, 2: 28, 4: 35},
        freeze_rows=4,
        freeze_columns=freeze_columns,
        auto_filter=f"A4:{excel_column_name(width)}{max(4, len(rows))}",
        tab_color=tab_color,
    )


# =============================================================================
# BUILD THE TABULAR DATA BEHIND THE AMR PROFILE OVERVIEW
# =============================================================================
def summary_worksheet(
    row_entries: Sequence[Mapping[str, object]],
    profiles: Sequence[Mapping[str, object]],
    sources: Sequence[str],
) -> ExcelWorksheet:
    """Build the determinant-level table represented in amr_profile_overview.

    The worksheet reuses the already prepared presentation data used by the
    AMR-profile figure. It therefore does not recalculate or reinterpret the
    biological integration.
    """

    determinant_rows = [
        row for row in row_entries
        if row.get("kind") == "determinant"
    ]

    fixed_fields = [
        "antibiotic_class",
        "determinant",
        "positive_samples",
        "integrated_determinants",
    ]
    source_fields = [f"source_support_{index}" for index in range(len(sources))]
    profile_fields = [f"profile_{index}" for index in range(len(profiles))]
    fields = [*fixed_fields, *source_fields, *profile_fields]

    header_overrides = {
        "antibiotic_class": "Antibiotic class",
        "determinant": "Determinant",
        "positive_samples": "Positive samples (n)",
        "integrated_determinants": "Integrated determinants",
    }
    header_overrides.update({
        field: f"{source} support"
        for field, source in zip(source_fields, sources)
    })
    header_overrides.update({
        field: f"{profile.get('profile_id', '')} (n={int(profile.get('sample_count', 0))})"
        for field, profile in zip(profile_fields, profiles)
    })

    records: List[Dict[str, object]] = []
    for determinant_index, row in enumerate(determinant_rows):
        integrated_count = int(row.get("locus_count", 0))
        record: Dict[str, object] = {
            "antibiotic_class": str(row.get("class", "")),
            "determinant": str(row.get("determinant", "")),
            "positive_samples": len(row.get("samples", ())),
            "integrated_determinants": integrated_count,
        }

        source_counts = row.get("source_counts", {})
        for field, source in zip(source_fields, sources):
            count = int(source_counts.get(source, 0))
            record[field] = count / integrated_count if integrated_count else 0.0

        for field, profile in zip(profile_fields, profiles):
            vector = profile.get("vector", ())
            record[field] = (
                int(vector[determinant_index])
                if determinant_index < len(vector)
                else 0
            )

        records.append(record)

    styles: Dict[str, int] = {
        "antibiotic_class": 16,
        "determinant": 16,
        "positive_samples": 12,
        "integrated_determinants": 12,
        **{field: 10 for field in source_fields},
        **{field: 12 for field in profile_fields},
    }

    sheet = table_worksheet(
        "Summary",
        "AMR profile overview data",
        "Tabular values represented in amr_profile_overview; profile headers include sample counts.",
        fields,
        records,
        styles,
        freeze_columns=2,
        tab_color="6A8FA9",
        header_overrides=header_overrides,
    )

    sheet.column_widths[1] = 42
    sheet.column_widths[2] = 30
    sheet.column_widths[3] = 18
    sheet.column_widths[4] = 21
    for index in range(5, 5 + len(source_fields)):
        sheet.column_widths[index] = 17
    for index in range(5 + len(source_fields), len(fields) + 1):
        sheet.column_widths[index] = 12

    return sheet


# =============================================================================
# BUILD A SIMPLE TWO-COLUMN LANDING PAGE FOR THE RESULTS WORKBOOK
# =============================================================================
# Purpose:
#     Build a simple two-column landing page for the results workbook.
#
#     The page is intentionally restrained: one title, a compact run summary,
#     one evidence-source row, and a short worksheet guide. Detailed analytical
#     content remains on the dedicated result sheets.
#
#     Builds the workbook landing page summarizing run counts and providing
#     navigation to the detailed sheets.
#
# Inputs:
#     summary (Mapping[str, object]): input used by this operation.
#
# Returns:
#     ExcelWorksheet.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def overview_worksheet(summary: Mapping[str, object]) -> ExcelWorksheet:
    """Build a simple two-column landing page for the results workbook.

    The page is intentionally restrained: one title, a compact run summary, one
    evidence-source row, and a short worksheet guide. Detailed analytical
    content remains on the dedicated result sheets.
    """

    counts = summary["counts"]
    sources = summary["sources"]
    interval_calls = int(
        counts.get("unique_interval_calls", counts.get("unique_original_calls", 0))
    )
    integrated_loci = int(counts.get("integrated_loci", 0))
    integrated_variants = int(counts.get("integrated_variants", 0))
    integrated_determinants = integrated_loci + integrated_variants
    reduction = 1 - integrated_loci / interval_calls if interval_calls else 0.0
    source_text = "  ·  ".join(str(source) for source in sources) or "No evidence sources"

    rows: List[List[object]] = [
        ["HarmonizeAMR", ""],
        ["Integrated antimicrobial-resistance analysis", ""],
        ["", ""],
        ["Run overview", ""],
        ["Samples", int(counts["samples"])],
        ["Integrated AMR determinants", integrated_determinants],
        ["Integrated loci", integrated_loci],
        ["Integrated variants", integrated_variants],
        ["Unique interval calls", interval_calls],
        ["Interval-call reduction", reduction],
        ["", ""],
        ["Evidence sources", ""],
        ["Sources", source_text],
        ["", ""],
        ["Workbook guide", ""],
        ["Summary", "Determinant-level cohort summary underlying the AMR profile overview figure."],
        ["Integrated Loci", "Nonredundant interval determinants reconciled by overlap and complete linkage."],
        ["Integrated Variants", "Harmonized resistance-associated sequence variants and phenotype/context."],
        ["Locus Evidence", "Caller-specific interval evidence and provenance for integrated loci."],
        ["Variant Evidence", "Caller-specific variant evidence, references and CARD model context."],
        ["DB Support", "Pairwise source support for loci and variants, plus observed source combinations."],
        ["Duplicated Hits", "Exact duplicate interval calls removed before integration."],
    ]

    links = [
        ExcelHyperlink("A16", "'Summary'!A1", "Summary"),
        ExcelHyperlink("A17", "'Integrated Loci'!A1", "Integrated Loci"),
        ExcelHyperlink("A18", "'Integrated Variants'!A1", "Integrated Variants"),
        ExcelHyperlink("A19", "'Locus Evidence'!A1", "Locus Evidence"),
        ExcelHyperlink("A20", "'Variant Evidence'!A1", "Variant Evidence"),
        ExcelHyperlink("A21", "'DB Support'!A1", "DB Support"),
        ExcelHyperlink("A22", "'Duplicated Hits'!A1", "Duplicated Hits"),
    ]

    cell_styles: Dict[Tuple[int, int], int] = {
        # Run-summary labels: same bold font as the values, left aligned.
        **{(row, 1): 19 for row in range(5, 11)},
        # Run-summary values: bold and centered.
        (5, 2): 17,
        (6, 2): 17,
        (7, 2): 17,
        (8, 2): 17,
        (9, 2): 17,
        # Percentage value: bold, centered, percentage number format.
        (10, 2): 18,
        # Evidence sources.
        (13, 1): 14,
        (13, 2): 16,
        # Workbook navigation.
        **{(row, 1): 8 for row in range(16, 23)},
        **{(row, 2): 16 for row in range(16, 23)},
    }

    return ExcelWorksheet(
        name="Overview",
        rows=rows,
        column_widths={1: 31, 2: 78},
        row_styles={1: 1, 2: 2, 4: 3, 12: 3, 15: 3},
        column_styles={1: 5, 2: 16},
        cell_styles=cell_styles,
        merges=["A1:B1", "A2:B2", "A4:B4", "A12:B12", "A15:B15"],
        hyperlinks=links,
        row_heights={
            1: 36,
            2: 24,
            4: 25,
            **{row: 16 for row in range(5, 11)},
            12: 25,
            13: 34,
            15: 25,
            **{row: 16 for row in range(16, 23)},
        },
        tab_color="4A4034",
    )

# =============================================================================
# SHOW SEPARATE LOCUS/VARIANT PAIRWISE SUPPORT AND COMBINED PATTERNS
# =============================================================================
# Purpose:
#     Show separate locus/variant pairwise support and combined patterns.
#
#     Builds the reporting sheet that separates locus pairwise support, variant
#     pairwise support and overall source-pattern summaries.
#
# Inputs:
#     locus_sources (Sequence[str]): input used by this operation.
#     locus_pairwise_rows (Sequence[Mapping[str, object]]): input used by
#         this operation.
#     variant_sources (Sequence[str]): input used by this operation.
#     variant_pairwise_rows (Sequence[Mapping[str, object]]): input used by
#         this operation.
#     pattern_rows (Sequence[Mapping[str, object]]): input used by this
#         operation.
#
# Returns:
#     ExcelWorksheet.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def database_support_worksheet(
    locus_sources: Sequence[str],
    locus_pairwise_rows: Sequence[Mapping[str, object]],
    variant_sources: Sequence[str],
    variant_pairwise_rows: Sequence[Mapping[str, object]],
    pattern_rows: Sequence[Mapping[str, object]],
) -> ExcelWorksheet:
    """Show separate locus/variant pairwise support and combined patterns."""

    def shared_lookup(pairwise_rows: Sequence[Mapping[str, object]]) -> Dict[Tuple[str, str], int]:
        """Index pairwise shared-determinant counts in both source directions.

        The Database Support worksheet displays a symmetric matrix, whereas the
        underlying summary stores each pair once. This local helper mirrors each
        ``(source_a, source_b)`` value to ``(source_b, source_a)`` for rendering
        only; it does not recalculate source overlap.
        """
        lookup: Dict[Tuple[str, str], int] = {}
        for row in pairwise_rows:
            first = str(row["source_a"])
            second = str(row["source_b"])
            value = int(row["shared_determinants"])
            lookup[(first, second)] = value
            lookup[(second, first)] = value
        return lookup

    locus_lookup = shared_lookup(locus_pairwise_rows)
    variant_lookup = shared_lookup(variant_pairwise_rows)

    rows: List[List[object]] = [
        ["Database/tool support summary"],
        ["Pairwise support is shown separately for integrated loci and integrated variants; observed source combinations count all integrated AMR determinants."],
        ["← Back to Overview"],
        ["Pairwise shared integrated loci"],
        ["Evidence source", *locus_sources],
    ]
    rows.extend([
        [source, *[locus_lookup.get((source, other), 0) for other in locus_sources]]
        for source in locus_sources
    ])

    rows.extend([
        [""],
        ["Pairwise shared integrated variants"],
        ["Evidence source", *variant_sources],
    ])
    rows.extend([
        [source, *[variant_lookup.get((source, other), 0) for other in variant_sources]]
        for source in variant_sources
    ])

    rows.extend([
        [""],
        ["Observed source combinations"],
        ["Supporting sources", "Source count", "Integrated AMR determinants", "% of determinants"],
    ])
    for row in pattern_rows:
        rows.append([
            row["supporting_sources"],
            row["source_count"],
            row["integrated_determinant_count"],
            row["percent_of_integrated_determinants"],
        ])

    locus_section = 4
    locus_header = 5
    variant_section = 7 + len(locus_sources)
    variant_header = 8 + len(locus_sources)
    pattern_section = 10 + len(locus_sources) + len(variant_sources)
    pattern_header = 11 + len(locus_sources) + len(variant_sources)
    pattern_start = pattern_header + 1

    row_styles = {1: 1, 2: 2, locus_section: 3, locus_header: 4,
                  variant_section: 3, variant_header: 4,
                  pattern_section: 3, pattern_header: 4}
    cell_styles = {(3, 1): 8}
    for row_number in range(pattern_start, len(rows) + 1):
        cell_styles[(row_number, 4)] = 10

    max_width_columns = max(len(locus_sources), len(variant_sources)) + 1
    return ExcelWorksheet(
        name="DB Support",
        rows=rows,
        column_widths={1: 65, **{index: 20 for index in range(2, max(max_width_columns + 1, 6))}},
        row_styles=row_styles,
        column_styles={index: 12 for index in range(2, max(max_width_columns + 1, 6))},
        cell_styles=cell_styles,
        merges=[
            f"A1:{excel_column_name(max(max_width_columns, 4))}1",
            f"A2:{excel_column_name(max(max_width_columns, 4))}2",
        ],
        hyperlinks=[ExcelHyperlink("A3", "'Overview'!A1", "Back to Overview")],
        row_heights={1: 30, 2: 32},
        freeze_rows=5,
        freeze_columns=1,
        tab_color="B88B35",
    )

# =============================================================================
# CREATE THE REPORT WORKBOOK WITH SEPARATE INTEGRATED LOCI AND VARIANTS
# =============================================================================
# Purpose:
#     Create the report workbook with separate integrated loci and variants.
#
#     Public Excel entrypoint: assembles all worksheets from already completed
#     HarmonizeAMR records and writes the styled XLSX package without changing
#     biological results.
#
# Inputs:
#     path (Path): filesystem path operated on by the function.
#     loci (Sequence[Mapping[str, object]]): already integrated interval-
#         locus records.
#     locus_fields (Sequence[str]): input used by this operation.
#     variants (Sequence[Mapping[str, object]]): already integrated
#         sequence-variant records.
#     variant_fields (Sequence[str]): input used by this operation.
#     unique_rows (Sequence[Mapping[str, object]]): input used by this
#         operation.
#     unique_fields (Sequence[str]): input used by this operation.
#     variant_evidence_rows (Sequence[Mapping[str, object]]): input used by
#         this operation.
#     variant_evidence_fields (Sequence[str]): input used by this operation.
#     duplicate_rows (Sequence[Mapping[str, object]]): input used by this
#         operation.
#     duplicate_fields (Sequence[str]): input used by this operation.
#     pattern_rows (Sequence[Mapping[str, object]]): input used by this
#         operation.
#     locus_pairwise_rows (Sequence[Mapping[str, object]]): input used by
#         this operation.
#     variant_pairwise_rows (Sequence[Mapping[str, object]]): input used by
#         this operation.
#     locus_database_sources (Sequence[str]): input used by this operation.
#     variant_database_sources (Sequence[str]): input used by this
#         operation.
#     summary (Mapping[str, object]): input used by this operation.
#     force (bool): whether an existing output may be replaced.
#
# Returns:
#     None.
#
# Module boundary:
#     Workbook-rendering layer; it receives finished records and only controls
#     presentation/serialization.
# =============================================================================
def write_integration_workbook(
    path: Path,
    loci: Sequence[Mapping[str, object]],
    locus_fields: Sequence[str],
    variants: Sequence[Mapping[str, object]],
    variant_fields: Sequence[str],
    unique_rows: Sequence[Mapping[str, object]],
    unique_fields: Sequence[str],
    variant_evidence_rows: Sequence[Mapping[str, object]],
    variant_evidence_fields: Sequence[str],
    duplicate_rows: Sequence[Mapping[str, object]],
    duplicate_fields: Sequence[str],
    pattern_rows: Sequence[Mapping[str, object]],
    locus_pairwise_rows: Sequence[Mapping[str, object]],
    variant_pairwise_rows: Sequence[Mapping[str, object]],
    locus_database_sources: Sequence[str],
    variant_database_sources: Sequence[str],
    summary: Mapping[str, object],
    figure_row_entries: Sequence[Mapping[str, object]],
    profiles: Sequence[Mapping[str, object]],
    profile_sources: Sequence[str],
    force: bool,
) -> None:
    """Create the report workbook with separate integrated loci and variants."""

    loci_numeric_styles = {
        "start": 12, "end": 12, "supporting_source_count": 12,
        "minimum_pairwise_reciprocal_overlap": 10,
        "best_identity_percent": 15, "best_coverage_percent": 15,
    }
    variant_numeric_styles = {
        "genomic_start": 12, "genomic_end": 12,
        "source_count": 12, "biological_source_count": 12,
        "best_identity_percent": 15, "best_coverage_percent": 15,
    }
    hit_numeric_styles = {
        "overlap_to_locus_anchor": 10, "start": 12, "end": 12,
        "identity_percent": 15, "coverage_percent": 15, "input_line": 12,
    }
    variant_evidence_numeric_styles = {
        "genomic_start": 12, "genomic_end": 12, "input_line": 12,
        "identity_percent": 15, "coverage_percent": 15,
    }
    # Gene is already present in Variant. Hide it only on this sheet; preserve
    # it in the evidence TSV and in the integration engine. Retired fields are
    # explicitly excluded if a caller passes an older evidence field list.
    evidence_hidden = {
        "gene", "coordinate_system", "variant_start", "variant_end", "ref", "alt",
        "protein_change", "frameshift_first_alt", "frameshift_stop_distance", "pmid",
    }
    variant_evidence_display_fields = [
        field for field in variant_evidence_fields if field not in evidence_hidden
        and (field not in {"reported_phenotype", "mechanism", "notes"}
             or any(str(row.get(field) or "").strip() for row in variant_evidence_rows))
    ]
    duplicate_numeric_styles = {"start": 12, "end": 12, "input_line": 12}
    sheets = [
        overview_worksheet(summary),
        summary_worksheet(figure_row_entries, profiles, profile_sources),
        table_worksheet(
            "Integrated Loci", "Integrated AMR loci",
            "Interval-based gene/determinant results. One row represents one nonredundant genomic locus.",
            locus_fields, loci, loci_numeric_styles, freeze_columns=3, tab_color="ED7414",
        ),
        table_worksheet(
            "Integrated Variants", "Integrated AMR variants",
            "Integrated resistance-associated variants, showing phenotype/context, and agreement across AMR tools.",
            variant_fields, variants, variant_numeric_styles, freeze_columns=3, tab_color="7E57C2",
            header_overrides={"resistance_class": "Resistance class"},
        ),
        table_worksheet(
            "Locus Evidence", "Locus source evidence",
            "Exact-deduplicated interval calls with their integrated-locus assignment and source provenance.",
            unique_fields, unique_rows, hit_numeric_styles, freeze_columns=3, tab_color="C45108",
        ),
        table_worksheet(
            "Variant Evidence", "Variant source evidence",
            "Exact-deduplicated sequence variants with their integrated-variant assignment and source provenance.",
            variant_evidence_display_fields, variant_evidence_rows, variant_evidence_numeric_styles, freeze_columns=3, tab_color="9575CD",
        ),
        table_worksheet(
            "Duplicated Hits", "Removed exact duplicates",
            "Exact duplicate interval input calls; duplicate_of_row_id identifies the retained call.",
            duplicate_fields, duplicate_rows, duplicate_numeric_styles, freeze_columns=3, tab_color="D7B07A",
        ),
        database_support_worksheet(
            locus_database_sources, locus_pairwise_rows,
            variant_database_sources, variant_pairwise_rows, pattern_rows,
        ),
    ]
    write_xlsx_package(path, sheets, force)
