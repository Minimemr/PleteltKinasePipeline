"""Compare STRING protein pairs in the confidence and typed network CSVs."""

import csv
from pathlib import Path


# Resolve files from the repository root so this script works from any folder.
PROJECT_ROOT = Path(__file__).resolve().parents[1]
OUTPUTS_DIRECTORY = PROJECT_ROOT / "Outputs"
NETWORKS_DIRECTORY = OUTPUTS_DIRECTORY / "Networks"
REPORTS_DIRECTORY = OUTPUTS_DIRECTORY / "Reports"
CONFIDENCE_FILE = NETWORKS_DIRECTORY / "Kinase_Network_Confidence.csv"
TYPED_FILE = NETWORKS_DIRECTORY / "Kinase_Network_Typed.csv"
COMPARISON_FILE = REPORTS_DIRECTORY / "Confidence_Typed_Pair_Comparison.csv"
PAIR_COLUMNS = ("stringId_A", "stringId_B")


def load_unique_pairs(csv_path: Path) -> tuple[int, set[tuple[str, str]]]:
    """Return the input row count and unique pairs, ignoring A/B orientation."""
    pairs = set()

    # DictReader uses the CSV header names to find the two STRING protein IDs.
    with csv_path.open("r", newline="", encoding="utf-8-sig") as csv_file:
        reader = csv.DictReader(csv_file)
        missing_columns = set(PAIR_COLUMNS).difference(reader.fieldnames or ())
        if missing_columns:
            raise ValueError(
                f"{csv_path.name} is missing required column(s): "
                + ", ".join(sorted(missing_columns))
            )

        # Count original data rows separately from unique interactions.
        row_count = 0
        for row in reader:
            row_count += 1
            protein_a = (row["stringId_A"] or "").strip()
            protein_b = (row["stringId_B"] or "").strip()
            if not protein_a or not protein_b:
                raise ValueError(
                    f"{csv_path.name} contains an empty STRING ID "
                    f"on data row {row_count}."
                )

            # Sorting makes (A, B) and (B, A) the same undirected pair.
            pairs.add(tuple(sorted((protein_a, protein_b))))

    return row_count, pairs


def write_comparison_report(
    confidence_pairs: set[tuple[str, str]],
    typed_pairs: set[tuple[str, str]],
) -> None:
    """Write one row per pair, marking which network contains that pair."""
    COMPARISON_FILE.parent.mkdir(parents=True, exist_ok=True)
    all_pairs = sorted(confidence_pairs | typed_pairs)
    with COMPARISON_FILE.open("w", newline="", encoding="utf-8") as csv_file:
        fieldnames = (
            "stringId_A",
            "stringId_B",
            "In_Confidence",
            "In_Typed",
        )
        writer = csv.DictWriter(csv_file, fieldnames=fieldnames)
        writer.writeheader()
        for protein_a, protein_b in all_pairs:
            writer.writerow(
                {
                    "stringId_A": protein_a,
                    "stringId_B": protein_b,
                    "In_Confidence": (protein_a, protein_b) in confidence_pairs,
                    "In_Typed": (protein_a, protein_b) in typed_pairs,
                }
            )


def main() -> None:
    """Compare the two network files and save a pair-by-pair report."""
    # Load both files into sets of canonical (order-independent) protein pairs.
    confidence_rows, confidence_pairs = load_unique_pairs(CONFIDENCE_FILE)
    typed_rows, typed_pairs = load_unique_pairs(TYPED_FILE)

    # Set intersection and differences identify shared and flavor-specific pairs.
    matching_pairs = confidence_pairs & typed_pairs
    confidence_only = confidence_pairs - typed_pairs
    typed_only = typed_pairs - confidence_pairs

    print(f"Confidence CSV rows: {confidence_rows}")
    print(f"Typed CSV rows: {typed_rows}")
    print(f"Unique confidence pairs: {len(confidence_pairs)}")
    print(f"Unique typed pairs: {len(typed_pairs)}")
    print(f"Pairs present in both: {len(matching_pairs)}")
    print(f"Pairs only in confidence: {len(confidence_only)}")
    print(f"Pairs only in typed: {len(typed_only)}")

    # The report includes all pairs and marks membership for easy filtering.
    write_comparison_report(confidence_pairs, typed_pairs)
    print(f"Pair-by-pair report: {COMPARISON_FILE}")


if __name__ == "__main__":
    main()
