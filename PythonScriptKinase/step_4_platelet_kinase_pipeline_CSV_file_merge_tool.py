"""Match typed STRING scores to confidence-network edges and save a new CSV."""

from __future__ import annotations

from pathlib import Path

import pandas as pd


# These columns identify the two proteins in each STRING interaction.
PAIR_COLUMNS = ("stringId_A", "stringId_B")
# Use explicit filenames so the same function can be run alone or by the pipeline.
CONFIDENCE_FILE_NAME = "Kinase_Network_Confidence.csv"
TYPED_FILE_NAME = "Kinase_Network_Typed.csv"
MERGED_FILE_NAME = "Kinase_Network_Confidence_Typed.csv"


def _read_network(path: Path) -> pd.DataFrame:
    """Read a network CSV as text and check that its pair IDs are usable.

    Keeping values as strings prevents IDs from being interpreted as numbers.
    Empty cells stay empty strings, which also preserves STRING's ``-`` values.
    """
    network = pd.read_csv(path, dtype=str, keep_default_na=False)
    # Do not continue if a file's headers changed; otherwise pair matching
    # could silently use the wrong fields.
    missing_columns = set(PAIR_COLUMNS).difference(network.columns)
    if missing_columns:
        raise ValueError(
            f"{path.name} is missing required column(s): "
            + ", ".join(sorted(missing_columns))
        )

    # Whitespace is not part of a STRING ID, so remove it before comparing.
    for column in PAIR_COLUMNS:
        network[column] = network[column].str.strip()
        if network[column].eq("").any():
            raise ValueError(f"{path.name} contains an empty value in {column}.")

    return network


def _pair_keys(network: pd.DataFrame) -> list[tuple[str, str]]:
    """Create order-independent keys for all rows in a network.

    Sorting the two IDs means (protein A, protein B) and (protein B, protein A)
    produce the same key. The key is only for matching; source columns are kept
    in their original order in the final CSV.
    """
    return [
        tuple(sorted((protein_a, protein_b)))
        for protein_a, protein_b in zip(
            network["stringId_A"], network["stringId_B"]
        )
    ]


def merge_network_csvs(
    confidence_path: str | Path,
    typed_path: str | Path,
    output_path: str | Path,
) -> Path:
    """Append typed-only columns to confidence rows matched by unordered pair.

    Parameters are the two input CSV paths and a separate output CSV path.
    Confidence rows and their order are preserved. The source CSV files are
    read-only; the merged result is written to the separate output path.

    Raises:
        ValueError: If either file has missing/empty IDs, duplicate pairs, or
            a different set of interactions from the other file.
    """
    # Accept strings as well as Path objects, then use one consistent path type.
    confidence_path = Path(confidence_path)
    typed_path = Path(typed_path)
    output_path = Path(output_path)

    # Load both tables and make one canonical pair key for each interaction row.
    confidence = _read_network(confidence_path)
    typed = _read_network(typed_path)
    confidence_keys = _pair_keys(confidence)
    typed_keys = _pair_keys(typed)

    # Each source must contain one row per undirected pair. Otherwise there is
    # no single typed row to attach to a confidence row.
    if len(set(confidence_keys)) != len(confidence_keys):
        raise ValueError(
            f"{confidence_path.name} contains duplicate undirected protein pairs."
        )
    if len(set(typed_keys)) != len(typed_keys):
        raise ValueError(
            f"{typed_path.name} contains duplicate undirected protein pairs."
        )

    # Compare complete pair sets before merging so missing links cannot be hidden.
    confidence_pair_set = set(confidence_keys)
    typed_pair_set = set(typed_keys)
    confidence_only = confidence_pair_set - typed_pair_set
    typed_only = typed_pair_set - confidence_pair_set
    if confidence_only or typed_only:
        raise ValueError(
            "The confidence and typed networks do not contain the same pairs: "
            f"{len(confidence_only)} only in confidence and "
            f"{len(typed_only)} only in typed."
        )

    # Keep shared columns (IDs, names, taxon) from confidence once. Only columns
    # unique to the typed file, such as its evidence scores, need to be appended.
    typed_value_columns = [
        column for column in typed.columns if column not in confidence.columns
    ]

    # Map each canonical pair to its typed-only values. itertuples returns values
    # in the same order as typed_value_columns, without adding a DataFrame index.
    typed_values_by_pair = {
        pair: values
        for pair, values in zip(
            typed_keys,
            typed[typed_value_columns].itertuples(index=False, name=None),
        )
    }
    # Read those values back in confidence order, not STRING's typed-file order.
    # Reuse confidence.index so pandas aligns both tables row-for-row below.
    typed_values = pd.DataFrame(
        [typed_values_by_pair[pair] for pair in confidence_keys],
        columns=typed_value_columns,
        index=confidence.index,
    )

    # Add typed values as new columns; this does not modify either input table.
    merged = pd.concat([confidence, typed_values], axis=1)
    # Ensure the destination directory exists, then write a new CSV without
    # pandas' extra numeric index column.
    output_path.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(output_path, index=False)
    return output_path


def main() -> None:
    """Run Step 4 on the project's standard files in Outputs/Networks."""
    # Resolve paths from this script's location so it works from any current
    # working directory (for example, when launched by the automatic pipeline).
    project_directory = Path(__file__).resolve().parents[1]
    outputs_directory = project_directory / "Outputs" / "Networks"
    output_path = merge_network_csvs(
        outputs_directory / CONFIDENCE_FILE_NAME,
        outputs_directory / TYPED_FILE_NAME,
        outputs_directory / MERGED_FILE_NAME,
    )
    print(f"Merged confidence and typed network: {output_path}")


if __name__ == "__main__":
    # Only run the file-based workflow when executed directly; importing this
    # module exposes merge_network_csvs without starting any work.
    main()