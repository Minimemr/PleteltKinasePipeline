# Path builds filesystem paths relative to this coordinator script.
from pathlib import Path
# pandas reads the mapper's CSV so this coordinator can extract its STRING IDs.
import pandas as pd

# Import the identification stage's output path and entry point directly.
from step_1_platelet_kinase_pipeline_identify_and_annotate import (
    main as identify_main,
)
# Import the mapper's reusable entry point, configuration, and output path.
from step_2_platelet_kinase_pipeline_string_mapping import (
    StringMappingConfig,
    run_mapping,
)
# Import the reusable STRING network retrieval function.
from step_3_platelet_kinase_pipeline_string_relationship_retriever_with_variable_flavor import (
    retrieve_string_network,
)
# Import the reusable Step 4 merge function and its output filename.
from step_4_platelet_kinase_pipeline_CSV_file_merge_tool import (
    merge_network_csvs,
)

# Find the root folder by moving two levels up from this script's resolved path.
PROJECT_DIR = Path(__file__).resolve().parents[1]
# Store the stage scripts in their existing project subfolder.
PYTHON_SCRIPT_DIR = PROJECT_DIR / "PythonScriptKinase"
# Identify the current platelet-protein identification stage.
IDENTIFICATION_SCRIPT = (
    PYTHON_SCRIPT_DIR / "step_1_platelet_kinase_pipeline_identify_and_annotate.py"
)
# Identify the current UniProt-to-STRING mapping stage.
STRING_MAPPING_SCRIPT = (
    PYTHON_SCRIPT_DIR / "step_2_platelet_kinase_pipeline_string_mapping.py"
)
# Identify the reusable interaction retriever module.
STRING_RETRIEVAL_SCRIPT = (
    PYTHON_SCRIPT_DIR
    / (
        "step_3_platelet_kinase_pipeline_string_relationship_retriever_"
        "with_variable_flavor.py"
    )
)
# Identify the importable CSV-merging stage.
CSV_MERGE_SCRIPT = (
    PYTHON_SCRIPT_DIR / "step_4_platelet_kinase_pipeline_CSV_file_merge_tool.py"
)
# Match the accession header written by the identification stage.
STRING_INPUT_COLUMN = "UniProt accession"
# Match the identifier header written by the mapping stage.
MAPPING_STRING_ID_COLUMN = "STRING_ID"
# Match the status header used to distinguish successful mappings.
MAPPING_STATUS_COLUMN = "Mapping_Status"
# Use the same medium-confidence score threshold for both network flavors.
REQUIRED_SCORE = 400


def run_pipeline() -> None:
    """Run identification, mapping, retrieval, then merge the two networks."""
    # Check every required stage before doing any work, avoiding a partial run
    # when one of the later scripts is absent.
    for script_path in (
        IDENTIFICATION_SCRIPT,
        STRING_MAPPING_SCRIPT,
        STRING_RETRIEVAL_SCRIPT,
        CSV_MERGE_SCRIPT,
    ):
        # Stop immediately and name the missing file if a pipeline stage is absent.
        if not script_path.is_file():
            raise FileNotFoundError(f"Could not find pipeline stage: {script_path}")

    # Reuse one organized output tree so each run replaces the previous results.
    run_output_directory = PROJECT_DIR / "Outputs" / "AutomaticPipeline"
    identification_output_file = (
        run_output_directory / "Identification" / "platelet_kinase_matches.csv"
    )
    mapping_output_file = run_output_directory / "Mapping" / "STRING_Mapping.csv"
    network_outputs_directory = run_output_directory / "Networks"
    confidence_output_file = (
        network_outputs_directory / "Kinase_Network_Confidence.csv"
    )
    typed_output_file = network_outputs_directory / "Kinase_Network_Typed.csv"
    merged_output_file = (
        network_outputs_directory / "Kinase_Network_Confidence_Typed.csv"
    )

    # Announce and run the first imported stage; its main guard prevents import-time execution.
    print("Stage 1 of 4: identify platelet proteins listed in KinaseDB.")
    kinase_matches_file = identify_main(identification_output_file)

    # Verify that identification produced the file required by the mapping stage.
    if not kinase_matches_file.is_file():
        raise FileNotFoundError(
            "The identification stage finished without creating its expected "
            f"output file: {kinase_matches_file}"
        )

    # Announce the second imported stage before mapping the identified proteins.
    print("Stage 2 of 4: map the kinase accessions to STRING IDs.")
    # Instantiate the mapper's default human STRING settings.
    mapping_config = StringMappingConfig()
    # Save the new mapping results separately from the standalone mapper output.
    string_output_file = mapping_output_file
    # Map the UniProt accessions from the just-created identification output.
    run_mapping(
        source=kinase_matches_file,  # Read the file produced by identification.
        input_column=STRING_INPUT_COLUMN,  # Select the actual UniProt column header.
        output_path=string_output_file,  # Save the mapping CSV at its configured path.
        config=mapping_config,  # Apply the mapper's existing default configuration.
    )

    # Read mapping output as text and retain empty CSV cells as empty strings.
    mapping_data = pd.read_csv(string_output_file, dtype=str, keep_default_na=False)
    # Define the two headers needed to select successfully mapped identifiers.
    required_mapping_columns = {MAPPING_STRING_ID_COLUMN, MAPPING_STATUS_COLUMN}
    # Find any expected headers missing from the mapping file.
    missing_mapping_columns = required_mapping_columns.difference(mapping_data.columns)
    # Refuse to guess column names if the mapper's output format has changed.
    if missing_mapping_columns:
        raise ValueError(
            "The STRING mapping output is missing required column(s): "
            + ", ".join(sorted(missing_mapping_columns))
        )
    # Select only IDs whose mapping status says they were successfully mapped.
    string_ids = mapping_data.loc[
        mapping_data[MAPPING_STATUS_COLUMN] == "Mapped",  # Exclude failed mappings.
        MAPPING_STRING_ID_COLUMN,  # Pass only STRING IDs to the network API.
    ].tolist()  # Convert the selected pandas column to the list expected by the tool.

    # Announce the third stage, which retrieves and saves both network flavors.
    print("Stage 3 of 4: retrieve STRING interaction networks.")
    # Store this run's network files together under its Networks folder.
    network_outputs_directory.mkdir(parents=True, exist_ok=True)
    # Pair each API flavor with its separate output path for this run.
    for flavour, output_path in (
        ("confidence", confidence_output_file),
        ("typed", typed_output_file),
    ):
        # Report which flavor is being requested before making its API call.
        print(f"Retrieving STRING {flavour} network.")
        # Request the same input IDs and score threshold for a fair comparison.
        network = retrieve_string_network(
            string_ids,  # Reuse the exact mapped-ID list for both flavors.
            flavour=flavour,  # Let this call choose the network flavor.
            required_score=REQUIRED_SCORE,  # Keep the confidence cutoff fixed.
        )
        # Save every returned interaction column, without an extra pandas index.
        network.to_csv(output_path, index=False)
        # Tell the user the path where this network was saved.
        print(f"STRING {flavour} network: {output_path}")

    # Match each typed edge's scores onto the corresponding confidence edge.
    print("Stage 4 of 4: add typed scores to the confidence network.")
    merged_path = merge_network_csvs(
        confidence_output_file,
        typed_output_file,
        merged_output_file,
    )
    print(f"Combined edge data: {merged_path}")

    # Report successful completion and the location of the mapping table.
    print("Pipeline complete.")
    print(f"Run outputs: {run_output_directory}")
    print(f"STRING mapping results: {string_output_file}")


# Run the workflow only when this file is executed as a script, not imported.
if __name__ == "__main__":
    # Start the complete identify-map-retrieve pipeline.
    run_pipeline()
