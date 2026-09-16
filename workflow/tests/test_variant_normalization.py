#!/usr/bin/env python3
"""Regression tests for HarmonizeAMR variant normalization/integration helpers."""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "workflow/scripts"))


def load_module(name: str, relative: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


NV = load_module("normalize_variants_test", "workflow/scripts/normalize_variants.py")
HA = load_module("harmonize_variants_test", "workflow/scripts/harmonize_variants.py")


class VariantNormalizationTests(unittest.TestCase):
    def test_amrfinder_simple_substitution(self):
        v = NV.parse_variant_symbol("gyrA_S83L", gene_hint="gyrA", method="POINTX")
        self.assertEqual((v["variant_type"], v["variant_start"], v["ref"], v["alt"]),
                         ("substitution", 83, "S", "L"))
        self.assertEqual(v["coordinate_system"], "protein")

    def test_amrfinder_promoter_negative_position(self):
        v = NV.parse_variant_symbol("mtrR_G-131A", gene_hint="mtrR", method="POINTN")
        self.assertEqual(v["variant_region"], "promoter")
        self.assertEqual(v["coordinate_system"], "promoter_relative")
        self.assertEqual((v["variant_start"], v["ref"], v["alt"]), (-131, "G", "A"))

    def test_amrfinder_frameshift_retains_first_alt_and_stop_distance(self):
        v = NV.parse_variant_symbol("acrR_F180LfsTer3", gene_hint="acrR", method="POINTX")
        self.assertEqual(v["variant_type"], "frameshift")
        self.assertEqual(v["variant_start"], 180)
        self.assertEqual(v["ref"], "F")
        self.assertEqual(v["frameshift_first_alt"], "L")
        self.assertEqual(v["frameshift_stop_distance"], "3")
        self.assertEqual(
            NV.canonical_variant_name("acrR", "protein", "frameshift", 180, 180, "F", "L", "coding_protein", "", "L", "3"),
            "acrR:p.F180LfsTer3",
        )

    def test_amrfinder_multi_residue_deletion_starts_at_reported_position(self):
        v = NV.parse_variant_symbol("pmrB_ALNQLV129del", gene_hint="pmrB", method="POINTX")
        self.assertEqual(v["variant_type"], "deletion")
        self.assertEqual((v["variant_start"], v["variant_end"]), (129, 134))
        self.assertEqual(v["ref"], "ALNQLV")

    def test_pointfinder_promoter_and_rrna_hgvs(self):
        promoter = NV.parse_variant_symbol("fabG1-promoter n.-8T>A", gene_hint="fabG1", reference_region="fabG1-promoter")
        self.assertEqual((promoter["variant_region"], promoter["variant_start"], promoter["ref"], promoter["alt"]),
                         ("promoter", -8, "T", "A"))
        rrna = NV.parse_variant_symbol("rrs r.1401A>G", gene_hint="rrs", reference_region="rrs", rna_genes={"rrs"})
        self.assertEqual((rrna["variant_region"], rrna["variant_start"], rrna["ref"], rrna["alt"]),
                         ("rRNA", 1401, "A", "G"))

    def test_pointfinder_promoter_deletion(self):
        v = NV.parse_variant_symbol("mtrR-promoter n.-57delA", gene_hint="mtrR", reference_region="mtrR-promoter")
        self.assertEqual((v["variant_type"], v["variant_region"], v["variant_start"], v["ref"]),
                         ("deletion", "promoter", -57, "A"))

    def test_pointfinder_required_mutation_boolean_structure(self):
        groups = NV.parse_required_groups(
            "fusA_1_CP053353.1_P406L;"
            "fusA_1_CP053353.1_D189G,fusA_1_CP053353.1_P406L"
        )
        self.assertEqual(len(groups), 2)
        self.assertEqual(len(groups[0]), 1)
        self.assertEqual(len(groups[1]), 2)
        self.assertEqual(groups[0][0]["allowed_alts"], ["L"])

    def test_pointfinder_dotted_alternatives(self):
        groups = NV.parse_required_groups("gyrA_1_CP073768.1_S83L.W.A.V")
        self.assertEqual(groups[0][0]["allowed_alts"], ["L", "W", "A", "V"])

    def test_notes_only_context_is_not_made_unconditional(self):
        self.assertEqual(
            NV.pointfinder_condition_status(
                "",
                "The nineteen pbp5 mutations must be present simultaneously for resistance phenotype",
            ),
            "context_noted_unresolved",
        )

    def test_direct_note_with_separate_combination_remains_unconditional(self):
        note = (
            "G81D mutation confers resistance to ciprofloxacin only. "
            "If G81D and D82G are present simultaneously, there is also nalidixic acid resistance"
        )
        self.assertEqual(NV.pointfinder_condition_status("", note), "explicit_unconditional")

    def test_card_mutation_set_gene_and_atomic_tokens(self):
        row = {
            "gene": "",
            "determinant": "Escherichia coli PtsI with mutation conferring resistance to fosfomycin [V25I]",
            "description": "antibiotic target alteration; V25I",
            "determinant_family": "antibiotic-resistant ptsI phosphotransferase",
        }
        self.assertEqual(NV.infer_card_gene(row), "PtsI")
        self.assertEqual(NV.extract_card_mutation_tokens(row), ["V25I"])

    def test_biological_identity_ignores_occurrence_coordinates(self):
        common = dict(
            sample="P1", gene="gyrA", reference_region="gyrA",
            reported_variant="gyrA_S83L", canonical_variant="gyrA:p.S83L",
            variant_type="substitution", variant_region="coding_protein", coordinate_system="protein",
            variant_start=83, variant_end=83, ref="S", alt="L", ref_nt="", alt_nt="",
            ref_codon="", alt_codon="", codon_change="", ref_aa="S", alt_aa="L",
            resistance_class="", reported_phenotype="",
            identity=None, coverage=None, reported_coverage="", coverage_metric="", native_method="", reference_accession="", database_species="",
            database_version="", mechanism="", notes="", parent_model_id="", parent_model_label="",
            parent_variant_set="", parent_variant_set_semantics="", source_input_file="", source_input_line="",
            description="", strand=".",
        )
        a = HA.VariantEvidence(source="CARD-RGI", source_variant_id="A", contig="ctg", genomic_start=100, genomic_end=900, **common)
        b = HA.VariantEvidence(source="PointFinder", source_variant_id="B", contig="ctg", genomic_start=3000, genomic_end=3800, **common)
        self.assertEqual(HA.biological_variant_key(a), HA.biological_variant_key(b))
        self.assertFalse(HA.same_variant_occurrence(a, b))

    def test_two_genomic_copies_remain_two_occurrences(self):
        common = dict(
            sample="P1", source="CARD-RGI", gene="EF-Tu", reference_region="EF-Tu",
            reported_variant="EF-Tu_R234F", canonical_variant="EF-Tu:p.R234F",
            variant_type="substitution", variant_region="coding_protein", coordinate_system="protein",
            variant_start=234, variant_end=234, ref="R", alt="F", ref_nt="", alt_nt="",
            ref_codon="", alt_codon="", codon_change="", ref_aa="R", alt_aa="F",
            resistance_class="", reported_phenotype="",
            identity=99.0, coverage=None, reported_coverage="", coverage_metric="", native_method="", reference_accession="3003369", database_species="",
            database_version="", mechanism="", notes="", parent_model_id="", parent_model_label="",
            parent_variant_set="", parent_variant_set_semantics="", source_input_file="", source_input_line="",
            description="", strand="+", contig="chr",
        )
        a = HA.VariantEvidence(source_variant_id="A", genomic_start=100, genomic_end=900, **common)
        b = HA.VariantEvidence(source_variant_id="B", genomic_start=3000, genomic_end=3800, **common)
        records, evidence = HA.integrate_variants([a, b], [], {"CARD-RGI": 0})
        self.assertEqual(len(records), 2)
        self.assertEqual(records[0]["biological_variant_id"], records[1]["biological_variant_id"])
        self.assertNotEqual(records[0]["variant_id"], records[1]["variant_id"])

    def test_unresolved_support_is_ambiguous_with_two_copies(self):
        common = dict(
            sample="P1", gene="EF-Tu", reference_region="EF-Tu",
            reported_variant="EF-Tu_R234F", canonical_variant="EF-Tu:p.R234F",
            variant_type="substitution", variant_region="coding_protein", coordinate_system="protein",
            variant_start=234, variant_end=234, ref="R", alt="F", ref_nt="", alt_nt="",
            ref_codon="", alt_codon="", codon_change="", ref_aa="R", alt_aa="F",
            resistance_class="", reported_phenotype="",
            identity=99.0, coverage=None, reported_coverage="", coverage_metric="", native_method="", reference_accession="", database_species="",
            database_version="", mechanism="", notes="", parent_model_id="", parent_model_label="",
            parent_variant_set="", parent_variant_set_semantics="", source_input_file="", source_input_line="",
            description="", strand="+",
        )
        a = HA.VariantEvidence(source="CARD-RGI", source_variant_id="A", contig="chr", genomic_start=100, genomic_end=900, **common)
        b = HA.VariantEvidence(source="CARD-RGI", source_variant_id="B", contig="chr", genomic_start=3000, genomic_end=3800, **common)
        c = HA.VariantEvidence(source="PointFinder", source_variant_id="C", contig="", genomic_start=None, genomic_end=None, **common)
        records, evidence = HA.integrate_variants([a, b, c], [], {"PointFinder": 0, "CARD-RGI": 1})
        self.assertEqual(len(records), 2)
        unresolved = next(row for row in evidence if row["source"] == "PointFinder")
        self.assertEqual(unresolved["occurrence_assignment"], "ambiguous_multi_locus")
        self.assertEqual(unresolved["variant_id"], "")
        self.assertTrue(all("PointFinder" in row["ambiguous_supporting_sources"] for row in records))


if __name__ == "__main__":
    unittest.main()
