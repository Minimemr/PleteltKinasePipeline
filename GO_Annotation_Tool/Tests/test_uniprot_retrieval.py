import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Scripts"))

from uniprot_retrieval import _entry_accessions, read_accessions


class ReadAccessionsTests(unittest.TestCase):
    def test_removes_blanks_deduplicates_and_reports_unsafe_values(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            input_file = Path(temporary_directory) / "candidates.csv"
            with input_file.open("w", newline="", encoding="utf-8") as csv_file:
                writer = csv.DictWriter(csv_file, fieldnames=["accession"])
                writer.writeheader()
                writer.writerows(
                    [
                        {"accession": "P12345"},
                        {"accession": ""},
                        {"accession": " p12345 "},
                        {"accession": "Q54321"},
                        {"accession": "BAD/ID"},
                    ]
                )

            result = read_accessions(input_file, "accession")

            self.assertEqual(result.accessions, ["P12345", "Q54321"])
            self.assertEqual(result.original_by_accession["P12345"], "P12345")
            self.assertEqual(result.duplicate_count, 1)
            self.assertEqual(len(result.invalid_rows), 1)
            self.assertEqual(
                result.invalid_rows[0]["Failure type"], "Invalid accession format"
            )

    def test_reads_mapping_accessions_and_retains_string_metadata(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            input_file = Path(temporary_directory) / "string_mapping.csv"
            with input_file.open("w", newline="", encoding="utf-8") as csv_file:
                writer = csv.DictWriter(
                    csv_file,
                    fieldnames=["UniProt_Accession", "STRING_ID", "Preferred_Name"],
                )
                writer.writeheader()
                writer.writerow(
                    {
                        "UniProt_Accession": "P12345",
                        "STRING_ID": "9606.ENSP00000000001",
                        "Preferred_Name": "KINASE1",
                    }
                )

            result = read_accessions(input_file, "UniProt_Accession")

            self.assertEqual(result.accessions, ["P12345"])
            self.assertEqual(
                result.metadata_by_accession["P12345"]["STRING_ID"],
                "9606.ENSP00000000001",
            )
            self.assertEqual(
                result.metadata_by_accession["P12345"]["Preferred_Name"],
                "KINASE1",
            )

    def test_matches_primary_and_secondary_accessions(self):
        entry = {
            "primaryAccession": "P12345",
            "secondaryAccessions": ["Q54321", "A0A000"],
        }

        self.assertEqual(
            _entry_accessions(entry),
            {"P12345", "Q54321", "A0A000"},
        )


if __name__ == "__main__":
    unittest.main()
