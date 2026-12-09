import unittest

from scripts.analyze_vcv_opportunity import apply_holm_correction


class TestOpportunityHolmCorrection(unittest.TestCase):

    def test_corrects_the_two_research_comparisons(self):
        results = [
            {"p_value": 0.18560222301859863},
            {"p_value": 0.024052076949069686},
        ]

        apply_holm_correction(results)

        self.assertAlmostEqual(
            results[0]["holm_adjusted_p_value"],
            0.18560222301859863,
            places=12
        )

        self.assertAlmostEqual(
            results[1]["holm_adjusted_p_value"],
            0.04810415389813937,
            places=12
        )

    def test_preserves_original_p_values(self):
        results = [
            {"p_value": 0.18560222301859863},
            {"p_value": 0.024052076949069686},
        ]

        original = [row["p_value"] for row in results]

        apply_holm_correction(results)

        self.assertEqual(
            [row["p_value"] for row in results],
            original
        )

    def test_adjusted_values_are_between_zero_and_one(self):
        results = [
            {"p_value": 0.0001},
            {"p_value": 0.50},
            {"p_value": 0.80},
        ]

        apply_holm_correction(results)

        for row in results:
            self.assertGreaterEqual(
                row["holm_adjusted_p_value"], 0
            )
            self.assertLessEqual(
                row["holm_adjusted_p_value"], 1
            )

    def test_single_test_remains_unchanged(self):
        results = [{"p_value": 0.03}]

        apply_holm_correction(results)

        self.assertAlmostEqual(
            results[0]["holm_adjusted_p_value"],
            0.03
        )

    def test_records_correction_method_and_family(self):
        results = [{"p_value": 0.02}]

        apply_holm_correction(results)

        self.assertEqual(
            results[0]["multiple_testing_method"],
            "Holm step-down"
        )

        self.assertTrue(
            results[0]["multiple_testing_family"]
        )


if __name__ == "__main__":
    unittest.main()
