import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(
    0,
    str(Path(__file__).resolve().parents[1] / "PythonScriptKinase"),
)

from step_4_platelet_kinase_pipeline_CSV_file_merge_tool import merge_network_csvs


class MergeNetworkCsvTests(unittest.TestCase):
    def test_matches_reversed_pairs_and_keeps_confidence_row_order(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory = Path(temporary_directory)
            confidence_path = directory / "confidence.csv"
            typed_path = directory / "typed.csv"
            output_path = directory / "merged.csv"

            pd.DataFrame(
                [
                    {"stringId_A": "id_a", "stringId_B": "id_b", "score": "0.5"},
                    {"stringId_A": "id_c", "stringId_B": "id_d", "score": "0.6"},
                ]
            ).to_csv(confidence_path, index=False)
            pd.DataFrame(
                [
                    {
                        "stringId_A": "id_d",
                        "stringId_B": "id_c",
                        "functional_combined_score": "0.8",
                    },
                    {
                        "stringId_A": "id_b",
                        "stringId_B": "id_a",
                        "functional_combined_score": "0.9",
                    },
                ]
            ).to_csv(typed_path, index=False)

            merge_network_csvs(confidence_path, typed_path, output_path)
            merged = pd.read_csv(output_path, dtype=str)

            self.assertEqual(merged["stringId_A"].tolist(), ["id_a", "id_c"])
            self.assertEqual(
                merged["functional_combined_score"].tolist(), ["0.9", "0.8"]
            )
            self.assertEqual(merged["score"].tolist(), ["0.5", "0.6"])

    def test_fails_when_network_pair_sets_do_not_match(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            directory = Path(temporary_directory)
            confidence_path = directory / "confidence.csv"
            typed_path = directory / "typed.csv"
            output_path = directory / "merged.csv"

            pd.DataFrame(
                [{"stringId_A": "id_a", "stringId_B": "id_b", "score": "0.5"}]
            ).to_csv(confidence_path, index=False)
            pd.DataFrame(
                [
                    {
                        "stringId_A": "id_c",
                        "stringId_B": "id_d",
                        "functional_combined_score": "0.9",
                    }
                ]
            ).to_csv(typed_path, index=False)

            with self.assertRaisesRegex(ValueError, "do not contain the same pairs"):
                merge_network_csvs(confidence_path, typed_path, output_path)

            self.assertFalse(output_path.exists())


if __name__ == "__main__":
    unittest.main()
