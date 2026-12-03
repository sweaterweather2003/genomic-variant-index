import unittest
from unittest.mock import patch

from web.query import (
    QueryError,
    engine_fields,
    parse_question,
    parse_with_rules,
    summarize_rows,
    validate_query,
)


METADATA = {
    "gene_count": 3,
    "patient_count": 2,
    "position_max": (1 << 28) - 1,
    "genes": [
        {"id": 0, "name": "BRCA1"},
        {"id": 1, "name": "TP53"},
        {"id": 2, "name": "GENE3"},
    ],
    "patients": [
        {"id": 0, "name": "P000001"},
        {"id": 1, "name": "P000002"},
    ],
}


class QueryValidationTests(unittest.TestCase):
    def test_normalizes_and_maps_query(self):
        query = validate_query({
            "gene": "brca1",
            "pos_lo": 100,
            "pos_hi": 200,
            "cons": ["stop_gained", "frameshift_variant"],
            "clnsig": ["Pathogenic"],
            "af_max": 0.01,
            "patient": "P000002",
        }, METADATA)
        self.assertEqual(query["gene"], "BRCA1")
        self.assertEqual(engine_fields(query, METADATA), [0, 100, 200, 48, 16, 1, 1])

    def test_accepts_empty_predicate_filters(self):
        query = validate_query({}, METADATA)
        self.assertEqual(engine_fields(query, METADATA), [-1, 0, (1 << 28) - 1, 255, 31, 3, -1])

    def test_rejects_unknown_fields_values_and_ids(self):
        invalid = [
            {"gene": "NOT_A_GENE"},
            {"cons": ["unknown_variant"]},
            {"clnsig": ["not-significance"]},
            {"af_max": 0.02},
            {"patient": 2},
            {"extra": "value"},
            {"pos_lo": 10, "pos_hi": 9},
        ]
        for value in invalid:
            with self.subTest(value=value), self.assertRaises(QueryError):
                validate_query(value, METADATA)

    def test_rule_parser_maps_loss_of_function_and_rare(self):
        query = parse_with_rules("rare loss-of-function variants in BRCA1, pathogenic", METADATA)
        self.assertEqual(query["gene"], "BRCA1")
        self.assertEqual(query["cons"], ["stop_gained", "frameshift_variant"])
        self.assertEqual(query["clnsig"], ["Pathogenic"])
        self.assertEqual(query["af_max"], 0.01)

    def test_rule_parser_rejects_explicit_unknown_gene(self):
        with self.assertRaises(QueryError):
            parse_with_rules("show variants in gene UNKNOWN1", METADATA)

    def test_question_parser_uses_rules_when_ollama_is_not_configured(self):
        with patch("web.query.parse_with_ollama", return_value=None):
            query = parse_question("missense variants in TP53", METADATA)
        self.assertEqual(query["gene"], "TP53")
        self.assertEqual(query["cons"], ["missense_variant"])

    def test_summary_is_computed_from_full_match_aggregates(self):
        summary = summarize_rows(
            [{"row": 1}],
            {
                "consequences": [0, 1, 0, 0, 2, 0, 0, 0],
                "significance": [0, 0, 0, 1, 2],
                "patients": {1: 2},
            },
            {**METADATA, "patients": METADATA["patients"]},
            3,
        )
        self.assertEqual(summary["total_count"], 3)
        self.assertEqual(summary["consequences"][0]["name"], "missense_variant")
        self.assertTrue(summary["rows_truncated"])


if __name__ == "__main__":
    unittest.main()
