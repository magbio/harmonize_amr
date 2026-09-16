from __future__ import annotations

import csv
import importlib.util
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "concatenate_raw_callsets.py"
spec = importlib.util.spec_from_file_location("raw_concat", SCRIPT)
raw_concat = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(raw_concat)


class RawCallsetConcatenationTests(unittest.TestCase):
    def test_headered_native_tables_keep_union_of_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            a = tmp / "a.tsv"
            b = tmp / "b.tsv"
            a.write_text("A\tB\n1\t2\n", encoding="utf-8")
            b.write_text("A\tC\n3\t4\n", encoding="utf-8")

            parsed = []
            union = []
            for sample, path in (("S1", a), ("S2", b)):
                header, rows = raw_concat.parse_headered(path, "\t")
                raw_concat.extend_union(union, header)
                parsed.append((sample, header, rows))

            self.assertEqual(union, ["A", "B", "C"])
            self.assertEqual(parsed[0][2], [["1", "2"]])
            self.assertEqual(parsed[1][2], [["3", "4"]])

    def test_empty_native_table_is_valid(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "empty.tsv"
            path.write_text("", encoding="utf-8")
            self.assertEqual(raw_concat.parse_headered(path, "\t"), ([], []))

    def test_headerless_custom_table_uses_explicit_fields(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "blast.tsv"
            path.write_text("q1\ts1\t99.0\n", encoding="utf-8")
            header, rows = raw_concat.parse_headerless(path, "\t", ["qseqid", "sseqid", "pident"])
            self.assertEqual(header, ["qseqid", "sseqid", "pident"])
            self.assertEqual(rows, [["q1", "s1", "99.0"]])


if __name__ == "__main__":
    unittest.main()
