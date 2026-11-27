import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "Scripts"))

from go_processing import (  # noqa: E402
    DEFAULT_CATEGORY_CONFIG,
    _classify_go_term,
    _load_category_rules,
    process_annotations,
)


def _go_reference(go_id, term, evidence_type, evidences=None):
    ontology_prefix = "P:"
    return {
        "database": "GO",
        "id": go_id,
        "properties": [
            {"key": "GoTerm", "value": ontology_prefix + term},
            {"key": "GoEvidenceType", "value": evidence_type},
        ],
        "evidences": evidences or [],
    }


def _uniprot_record(accession, go_references):
    return {
        "primaryAccession": accession,
        "uniProtkbId": f"{accession}_HUMAN",
        "proteinDescription": {
            "recommendedName": {
                "fullName": {"value": "Example kinase protein"}
            }
        },
        "uniProtKBCrossReferences": go_references,
    }


class GoProcessingTests(unittest.TestCase):
    def test_dictionary_can_assign_one_term_to_multiple_pathways(self):
        rules, _ = _load_category_rules(DEFAULT_CATEGORY_CONFIG)

        categories, match_basis = _classify_go_term(
            "GO:0033625",
            "positive regulation of integrin activation",
            rules,
        )

        self.assertIn("Receptor signalling", categories)
        self.assertIn("Aggregation & adhesion", categories)
        self.assertIn("GO ID", match_basis)

        categories, match_basis = _classify_go_term(
            "GO:0007166",
            "cell surface receptor signaling pathway",
            rules,
        )
        self.assertIn("Receptor signalling", categories)
        self.assertIn("GO ID", match_basis)

        categories, _ = _classify_go_term(
            "GO:0000165",
            "MAPK cascade",
            rules,
        )
        self.assertIn("Downstream kinase signalling", categories)

        categories, _ = _classify_go_term(
            "GO:0007229",
            "integrin-mediated signaling pathway",
            rules,
        )
        self.assertIn("Aggregation & adhesion", categories)

    def test_processes_relevant_terms_and_keeps_unmatched_proteins(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary_path = Path(temporary_directory)
            input_file = temporary_path / "mapping.csv"
            raw_directory = temporary_path / "raw"
            output_file = temporary_path / "output" / "annotations.csv"
            raw_directory.mkdir()

            with input_file.open("w", newline="", encoding="utf-8") as csv_file:
                writer = csv.DictWriter(
                    csv_file,
                    fieldnames=[
                        "UniProt_Accession",
                        "STRING_ID",
                        "Preferred_Name",
                    ],
                )
                writer.writeheader()
                writer.writerows(
                    [
                        {
                            "UniProt_Accession": "P12345",
                            "STRING_ID": "9606.ENSP00000000001",
                            "Preferred_Name": "KINASE1",
                        },
                        {
                            "UniProt_Accession": "Q54321",
                            "STRING_ID": "9606.ENSP00000000002",
                            "Preferred_Name": "KINASE2",
                        },
                    ]
                )

            references = [
                _go_reference(
                    "GO:0002576",
                    "platelet degranulation",
                    "IDA:UniProtKB",
                    [
                        {
                            "evidenceCode": "ECO:0000314",
                            "source": "PubMed",
                            "id": "12345678",
                        }
                    ],
                ),
                _go_reference(
                    "GO:0002576",
                    "platelet degranulation",
                    "IEA:Ensembl",
                ),
                _go_reference(
                    "GO:0002554",
                    "serotonin secretion by platelet",
                    "IDA:UniProtKB",
                ),
                _go_reference(
                    "GO:0070527",
                    "platelet aggregation",
                    "IEA:Ensembl",
                ),
                _go_reference(
                    "GO:0006887",
                    "exocytosis",
                    "IDA:UniProtKB",
                ),
                _go_reference(
                    "GO:0007166",
                    "cell surface receptor signaling pathway",
                    "IEA:Ensembl",
                ),
                _go_reference(
                    "GO:0000165",
                    "MAPK cascade",
                    "IEA:Ensembl",
                ),
                _go_reference(
                    "GO:0006468",
                    "protein phosphorylation",
                    "IDA:UniProtKB",
                ),
            ]
            (raw_directory / "P12345.json").write_text(
                json.dumps(_uniprot_record("P12345", references)),
                encoding="utf-8",
            )
            (raw_directory / "Q54321.json").write_text(
                json.dumps(
                    _uniprot_record(
                        "Q54321",
                        [
                            _go_reference(
                                "GO:0006468",
                                "protein phosphorylation",
                                "IDA:UniProtKB",
                            )
                        ],
                    )
                ),
                encoding="utf-8",
            )

            summary = process_annotations(
                input_file=input_file,
                raw_directory=raw_directory,
                output_file=output_file,
            )
            with output_file.open(encoding="utf-8-sig", newline="") as csv_file:
                rows = list(csv.DictReader(csv_file))

            self.assertEqual(summary.proteins, 2)
            self.assertEqual(summary.assigned_proteins, 1)
            self.assertEqual(summary.unassigned_proteins, 1)
            self.assertEqual(len(rows), 2)
            self.assertEqual(len({row["STRING_ID"] for row in rows}), 2)

            assigned = next(row for row in rows if row["UniProt_Accession"] == "P12345")
            unassigned = next(row for row in rows if row["UniProt_Accession"] == "Q54321")
            self.assertEqual(assigned["Assigned_Platelet_Function"], "Granule secretion")
            self.assertEqual(assigned["Function_Assignment_Status"], "Assigned")
            self.assertEqual(assigned["Score_Granule_Secretion"], "6.0")
            self.assertEqual(float(assigned["Score_Receptor_Signalling"]), 0.0)
            self.assertEqual(
                float(assigned["Score_Downstream_Kinase_Signalling"]),
                0.0,
            )
            self.assertEqual(assigned["GO_BP_Term_Count"], "6")
            self.assertIn("cell surface receptor signaling pathway", assigned["GO_BP_Annotations"])
            self.assertIn("MAPK cascade", assigned["GO_BP_Annotations"])
            self.assertTrue(assigned["Strongest_Evidence_Tie"] == "True")
            self.assertIn("GO:0002576 platelet degranulation", assigned["GO_BP_Annotations"])
            self.assertEqual(
                assigned["GO_BP_Annotations"].count("GO:0002576 platelet degranulation"),
                1,
            )
            self.assertIn("IDA:UniProtKB (3)", assigned["GO_BP_Annotations"])
            self.assertIn("IEA:Ensembl (1)", assigned["GO_BP_Annotations"])
            self.assertIn(
                "GO:0002576 platelet degranulation",
                assigned["Strongest_Evidence_Annotation"],
            )
            self.assertIn(
                "GO:0002554 serotonin secretion by platelet",
                assigned["Strongest_Evidence_Annotation"],
            )
            self.assertEqual(unassigned["Assigned_Platelet_Function"], "Unassigned")
            self.assertEqual(
                unassigned["Processing_Status"],
                "No dictionary-matched GO annotations",
            )

    def test_equal_category_scores_are_reported_as_co_dominant(self):
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary_path = Path(temporary_directory)
            input_file = temporary_path / "mapping.csv"
            raw_directory = temporary_path / "raw"
            output_file = temporary_path / "output" / "annotations.csv"
            raw_directory.mkdir()

            with input_file.open("w", newline="", encoding="utf-8") as csv_file:
                writer = csv.DictWriter(
                    csv_file,
                    fieldnames=["UniProt_Accession", "STRING_ID"],
                )
                writer.writeheader()
                writer.writerow(
                    {
                        "UniProt_Accession": "P12345",
                        "STRING_ID": "9606.ENSP00000000001",
                    }
                )

            (raw_directory / "P12345.json").write_text(
                json.dumps(
                    _uniprot_record(
                        "P12345",
                        [
                            _go_reference(
                                "GO:0002576",
                                "platelet degranulation",
                                "IDA:UniProtKB",
                            ),
                            _go_reference(
                                "GO:0070527",
                                "platelet aggregation",
                                "IDA:UniProtKB",
                            ),
                        ],
                    )
                ),
                encoding="utf-8",
            )

            summary = process_annotations(
                input_file=input_file,
                raw_directory=raw_directory,
                output_file=output_file,
            )
            with output_file.open(encoding="utf-8-sig", newline="") as csv_file:
                row = next(csv.DictReader(csv_file))

            self.assertEqual(summary.co_dominant_proteins, 1)
            self.assertEqual(row["Function_Assignment_Status"], "Co-dominant")
            self.assertEqual(
                row["Assigned_Platelet_Function"],
                "Granule secretion; Aggregation & adhesion",
            )
            self.assertEqual(row["Score_Granule_Secretion"], "3.0")
            self.assertEqual(row["Score_Aggregation_Adhesion"], "3.0")


if __name__ == "__main__":
    unittest.main()
