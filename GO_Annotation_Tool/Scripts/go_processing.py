"""Flatten cached UniProt records into platelet-pathway GO annotations.

Only GO terms matched by ``Config/functional_categories.json`` are written to
the annotation rows. Evidence weights and strongest-annotation selections are
controlled by ``Config/scoring_weights.json``.
"""

from __future__ import annotations

import argparse
import json
import logging
import math
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

import pandas as pd

from uniprot_retrieval import (
    DEFAULT_ACCESSION_COLUMN,
    DEFAULT_INPUT_FILE,
    DEFAULT_RAW_DIRECTORY,
    TOOL_ROOT,
    read_accessions,
)


DEFAULT_CATEGORY_CONFIG = TOOL_ROOT / "Config" / "functional_categories.json"
DEFAULT_SCORING_CONFIG = TOOL_ROOT / "Config" / "scoring_weights.json"
DEFAULT_OUTPUT_FILE = (
    TOOL_ROOT / "Data" / "Output" / "GO_Annotations_Platelet_Pathways.csv"
)
LOGGER = logging.getLogger(__name__)

ONTOLOGY_NAMES = {
    "P": "Biological Process",
    "F": "Molecular Function",
    "C": "Cellular Component",
}

OUTPUT_COLUMNS = (
    "UniProt_Accession",
    "UniProt_Primary_Accession",
    "UniProt_Entry_ID",
    "UniProt_Protein_Name",
    "Preferred_Name",
    "STRING_ID",
    "Assigned_Platelet_Function",
    "Top_Function_Categories",
    "Function_Assignment_Status",
    "Top_Function_Score",
    "Strongest_Evidence_Annotation",
    "Strongest_Evidence_Weight",
    "Strongest_Evidence_Tie",
    "GO_BP_Term_Count",
    "GO_MF_Term_Count",
    "GO_CC_Term_Count",
    "GO_BP_Annotations",
    "GO_MF_Annotations",
    "GO_CC_Annotations",
    "Score_Receptor_Signalling",
    "Score_Calcium_Phosphoinositide_Signalling",
    "Score_Granule_Secretion",
    "Score_Cytoskeleton_Shape_Change",
    "Score_Aggregation_Adhesion",
    "Score_Metabolism_Mitochondrial_Function",
    "Score_Negative_Regulation_Homeostasis",
    "Score_Downstream_Kinase_Signalling",
    "Score_Other_Unclear",
    "Processing_Status",
    "Processing_Detail",
)

CATEGORY_SCORE_COLUMNS = {
    "Receptor signalling": "Score_Receptor_Signalling",
    "Calcium & phosphoinositide signalling": "Score_Calcium_Phosphoinositide_Signalling",
    "Granule secretion": "Score_Granule_Secretion",
    "Cytoskeleton & shape change": "Score_Cytoskeleton_Shape_Change",
    "Aggregation & adhesion": "Score_Aggregation_Adhesion",
    "Metabolism & mitochondrial function": "Score_Metabolism_Mitochondrial_Function",
    "Negative regulation & homeostasis": "Score_Negative_Regulation_Homeostasis",
    "Downstream kinase signalling": "Score_Downstream_Kinase_Signalling",
    "Other / unclear": "Score_Other_Unclear",
}


@dataclass(frozen=True)
class CategoryRule:
    """One named pathway category and its editable GO-term matching rules."""

    name: str
    go_ids: frozenset[str]
    support_only_go_ids: frozenset[str]
    term_patterns: tuple[re.Pattern[str], ...]


@dataclass(frozen=True)
class ProcessingSummary:
    """Protein-level assignment counts and output location."""

    proteins: int
    assigned_proteins: int
    co_dominant_proteins: int
    unassigned_proteins: int
    output_file: Path


def _read_json_object(path: Path, label: str) -> dict[str, Any]:
    """Read a JSON configuration or raw record and require an object at root."""
    with path.open("r", encoding="utf-8") as json_file:
        value = json.load(json_file)
    if not isinstance(value, dict):
        raise ValueError(f"{label} must contain a JSON object: {path}")
    return value


def _load_category_rules(config_file: str | Path) -> tuple[list[CategoryRule], list[re.Pattern[str]]]:
    """Load exact GO-ID rules and term-name patterns from the category dictionary."""
    path = Path(config_file)
    config = _read_json_object(path, "Category configuration")
    categories = config.get("categories")
    if not isinstance(categories, dict) or not categories:
        raise ValueError(f"{path} must define a non-empty 'categories' object.")

    rules: list[CategoryRule] = []
    for name, category in categories.items():
        if not isinstance(category, dict):
            raise ValueError(f"Category {name!r} in {path} must be an object.")
        go_ids = category.get("go_ids", [])
        support_only_go_ids = category.get("support_only_go_ids", [])
        patterns = category.get("term_patterns", [])
        if (
            not isinstance(go_ids, list)
            or not isinstance(support_only_go_ids, list)
            or not isinstance(patterns, list)
        ):
            raise ValueError(
                f"Category {name!r} must have list-valued go_ids, "
                "support_only_go_ids and term_patterns."
            )
        try:
            compiled_patterns = tuple(
                re.compile(str(pattern), re.IGNORECASE) for pattern in patterns
            )
        except re.error as error:
            raise ValueError(
                f"Invalid term pattern in category {name!r}: {error}"
            ) from error
        rules.append(
            CategoryRule(
                name=str(name),
                go_ids=frozenset(str(go_id) for go_id in go_ids),
                support_only_go_ids=frozenset(
                    str(go_id) for go_id in support_only_go_ids
                ),
                term_patterns=compiled_patterns,
            )
        )

    platelet_patterns = config.get("platelet_term_patterns", [])
    if not isinstance(platelet_patterns, list):
        raise ValueError("'platelet_term_patterns' must be a list.")
    try:
        compiled_platelet_patterns = [
            re.compile(str(pattern), re.IGNORECASE)
            for pattern in platelet_patterns
        ]
    except re.error as error:
        raise ValueError(f"Invalid platelet-term pattern in {path}: {error}") from error
    return rules, compiled_platelet_patterns


def _load_evidence_weights(
    config_file: str | Path,
) -> tuple[dict[str, tuple[str, float]], tuple[str, float], frozenset[str]]:
    """Load evidence weights and the ontologies allowed to affect scores."""
    path = Path(config_file)
    config = _read_json_object(path, "Scoring configuration")
    groups = config.get("groups")
    unmapped = config.get("unmapped")
    score_ontologies = config.get("score_ontologies")
    if (
        not isinstance(groups, dict)
        or not isinstance(unmapped, dict)
        or not isinstance(score_ontologies, list)
        or not score_ontologies
    ):
        raise ValueError(
            f"{path} must define 'groups', 'unmapped', and a non-empty "
            "'score_ontologies' list."
        )

    code_map: dict[str, tuple[str, float]] = {}
    for group_name, group in groups.items():
        if not isinstance(group, dict) or not isinstance(group.get("codes"), list):
            raise ValueError(f"Evidence group {group_name!r} must define a codes list.")
        try:
            weight = float(group["weight"])
        except (KeyError, TypeError, ValueError) as error:
            raise ValueError(
                f"Evidence group {group_name!r} must have a numeric weight."
            ) from error
        if weight < 0:
            raise ValueError(f"Evidence weight for {group_name!r} cannot be negative.")
        for code in group["codes"]:
            normalized_code = str(code).strip().upper()
            if normalized_code in code_map:
                raise ValueError(
                    f"Evidence code {normalized_code!r} appears in multiple groups."
                )
            code_map[normalized_code] = (str(group_name), weight)

    try:
        unmapped_weight = float(unmapped["weight"])
        unmapped_group = str(unmapped["group"])
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(
            f"{path} must give unmapped evidence a group and numeric weight."
        ) from error
    if unmapped_weight < 0:
        raise ValueError("Unmapped evidence weight cannot be negative.")
    return (
        code_map,
        (unmapped_group, unmapped_weight),
        frozenset(str(ontology) for ontology in score_ontologies),
    )


def _classify_go_term(
    go_id: str,
    term_name: str,
    rules: list[CategoryRule],
) -> tuple[list[str], str]:
    """Return all configured categories matched by a GO ID or term pattern.

    Exact GO identifiers are checked alongside the configured phrase patterns.
    A term can contribute to multiple categories when the dictionary says so.
    Terms with no configured match are deliberately omitted from the output.
    """
    matched_categories: list[str] = []
    match_basis: list[str] = []
    for rule in rules:
        matched_by_id = (
            go_id in rule.go_ids or go_id in rule.support_only_go_ids
        )
        matched_by_pattern = any(
            pattern.search(term_name) for pattern in rule.term_patterns
        )
        if matched_by_id or matched_by_pattern:
            matched_categories.append(rule.name)
            if matched_by_id:
                match_basis.append(f"{rule.name}: GO ID")
            if matched_by_pattern:
                match_basis.append(f"{rule.name}: term pattern")
    return matched_categories, "; ".join(match_basis)


def _is_explicit_platelet_term(
    term_name: str,
    platelet_patterns: list[re.Pattern[str]],
) -> bool:
    """Tell explicit platelet terms from broad functions that may be relevant."""
    return any(pattern.search(term_name) for pattern in platelet_patterns)


def _protein_name(record: dict[str, Any]) -> str:
    """Get the preferred UniProt protein name, with sensible record fallbacks."""
    description = record.get("proteinDescription", {})
    if not isinstance(description, dict):
        return ""
    for name_key in ("recommendedName", "submittedName"):
        name_entry = description.get(name_key, {})
        if isinstance(name_entry, dict):
            full_name = name_entry.get("fullName", {})
            if isinstance(full_name, dict) and full_name.get("value"):
                return str(full_name["value"])
    alternative_names = description.get("alternativeNames", [])
    if isinstance(alternative_names, list):
        for name_entry in alternative_names:
            if isinstance(name_entry, dict):
                full_name = name_entry.get("fullName", {})
                if isinstance(full_name, dict) and full_name.get("value"):
                    return str(full_name["value"])
    return ""


def _go_properties(cross_reference: dict[str, Any]) -> dict[str, str]:
    """Convert UniProt GO properties into a simple key/value dictionary."""
    properties = cross_reference.get("properties", [])
    if not isinstance(properties, list):
        return {}
    return {
        str(item.get("key")): str(item.get("value", ""))
        for item in properties
        if isinstance(item, dict) and item.get("key")
    }


def _evidence_details(
    cross_reference: dict[str, Any],
) -> tuple[str, str, str]:
    """Return citation IDs, ECO evidence codes, and source names from the record."""
    evidences = cross_reference.get("evidences", [])
    if not isinstance(evidences, list):
        return "", "", ""

    references: set[str] = set()
    eco_codes: set[str] = set()
    sources: set[str] = set()
    for evidence in evidences:
        if not isinstance(evidence, dict):
            continue
        source = str(evidence.get("source", "")).strip()
        identifier = str(evidence.get("id", "")).strip()
        eco_code = str(evidence.get("evidenceCode", "")).strip()
        if source:
            sources.add(source)
        if identifier:
            references.add(f"{source}:{identifier}" if source else identifier)
        if eco_code:
            eco_codes.add(eco_code)
    return (
        "; ".join(sorted(references)),
        "; ".join(sorted(eco_codes)),
        "; ".join(sorted(sources)),
    )


def _annotation_label(annotation: dict[str, Any]) -> str:
    """Format one annotation for the strongest-evidence summary column."""
    categories = ", ".join(annotation["Functional_Categories"])
    return (
        f'{annotation["GO_ID"]} {annotation["GO_Term"]} '
        f'[{categories}] | {annotation["GO_Evidence_Type"]} '
        f'(weight {annotation["Evidence_Weight"]:g})'
    )


def _annotation_row(
    accession: str,
    original_accession: str,
    metadata: dict[str, str],
    record: dict[str, Any],
    cross_reference: dict[str, Any],
    rules: list[CategoryRule],
    platelet_patterns: list[re.Pattern[str]],
    evidence_weights: dict[str, tuple[str, float]],
    unmapped_weight: tuple[str, float],
) -> dict[str, Any] | None:
    """Convert a GO cross-reference to an output row, or omit it if out of scope."""
    properties = _go_properties(cross_reference)
    go_term = properties.get("GoTerm", "")
    if ":" in go_term:
        ontology_code, term_name = go_term.split(":", 1)
    else:
        ontology_code, term_name = "", go_term
    go_id = str(cross_reference.get("id", ""))
    categories, match_basis = _classify_go_term(go_id, term_name, rules)
    if not categories:
        return None

    evidence_type = properties.get("GoEvidenceType", "")
    evidence_code, separator, evidence_source = evidence_type.partition(":")
    evidence_code = evidence_code.strip().upper()
    if evidence_code in evidence_weights:
        evidence_group, evidence_weight = evidence_weights[evidence_code]
    else:
        evidence_group, evidence_weight = unmapped_weight

    references, eco_codes, evidence_sources = _evidence_details(cross_reference)
    if evidence_sources and evidence_source:
        annotation_source = "; ".join(sorted(set(
            evidence_sources.split("; ") + [evidence_source.strip()]
        )))
    else:
        annotation_source = evidence_source.strip() or evidence_sources

    evidence_context = (
        "Term explicitly names a platelet process; evidence is not necessarily platelet-specific"
        if _is_explicit_platelet_term(term_name, platelet_patterns)
        else "General biological term; platelet relevance is not established by this term"
    )
    return {
        "UniProt_Accession": original_accession,
        "UniProt_Primary_Accession": str(record.get("primaryAccession", "")),
        "UniProt_Entry_ID": str(record.get("uniProtkbId", "")),
        "UniProt_Protein_Name": _protein_name(record),
        "Preferred_Name": metadata.get("Preferred_Name", ""),
        "STRING_ID": metadata.get("STRING_ID", ""),
        "GO_ID": go_id,
        "GO_Term": term_name,
        "GO_Ontology": ONTOLOGY_NAMES.get(
            ontology_code, f"Unknown ({ontology_code})" if ontology_code else ""
        ),
        "Functional_Categories": categories,
        "Scored_Functional_Categories": [
            rule.name
            for rule in rules
            if rule.name in categories and go_id not in rule.support_only_go_ids
        ],
        "Pathway_Match_Basis": match_basis,
        "GO_Qualifier": properties.get(
            "GoQualifier", properties.get("Qualifier", "")
        ),
        "GO_Evidence_Type": evidence_type,
        "Evidence_Code": evidence_code,
        "Evidence_Source": annotation_source,
        "Evidence_Group": evidence_group,
        "Evidence_Weight": evidence_weight,
        "Evidence_References": references,
        "ECO_Evidence_Codes": eco_codes,
        "Evidence_Details": json.dumps(
            cross_reference.get("evidences", []),
            ensure_ascii=False,
            separators=(",", ":"),
        ),
        "Evidence_Context": evidence_context,
        "_accession_key": accession,
    }


def _identity_fields(
    accession: str,
    original_accession: str,
    metadata: dict[str, str],
    record: dict[str, Any] | None,
) -> dict[str, Any]:
    """Build protein identity columns shared by annotation and placeholder rows."""
    return {
        "UniProt_Accession": original_accession,
        "UniProt_Primary_Accession": (
            str(record.get("primaryAccession", "")) if record else ""
        ),
        "UniProt_Entry_ID": str(record.get("uniProtkbId", "")) if record else "",
        "UniProt_Protein_Name": _protein_name(record) if record else "",
        "Preferred_Name": metadata.get("Preferred_Name", ""),
        "STRING_ID": metadata.get("STRING_ID", ""),
        "_accession_key": accession,
    }


def _format_annotation_group(annotations: list[dict[str, Any]]) -> str:
    """Collapse evidence rows to one readable entry per GO ID."""
    grouped: dict[tuple[str, str], list[dict[str, Any]]] = {}
    for annotation in annotations:
        key = (annotation["GO_ID"], annotation["GO_Term"])
        grouped.setdefault(key, []).append(annotation)

    labels: list[str] = []
    for (go_id, term), entries in sorted(grouped.items()):
        categories = sorted(
            {
                category
                for entry in entries
                for category in entry["Functional_Categories"]
            }
        )
        evidence_types = sorted(
            {
                f'{entry["GO_Evidence_Type"]} ({entry["Evidence_Weight"]:g})'
                for entry in entries
            }
        )
        references = sorted(
            {
                reference
                for entry in entries
                for reference in entry["Evidence_References"].split("; ")
                if reference
            }
        )
        label = f"{go_id} {term} [{'; '.join(categories)}]"
        if evidence_types:
            label += f" | evidence: {', '.join(evidence_types)}"
        if references:
            label += f" | references: {', '.join(references)}"
        labels.append(label)
    return " || ".join(labels)


def _strongest_bp_annotations(
    annotations: list[dict[str, Any]],
    score_ontologies: frozenset[str],
) -> tuple[str, float | str, bool]:
    """Return all highest-weight primary-ontology annotations and tie status."""
    scored_annotations = [
        annotation
        for annotation in annotations
        if annotation["GO_Ontology"] in score_ontologies
        and annotation["Evidence_Weight"] > 0
    ]
    if not scored_annotations:
        return "", "", False

    highest_weight = max(
        annotation["Evidence_Weight"] for annotation in scored_annotations
    )
    strongest = [
        annotation
        for annotation in scored_annotations
        if annotation["Evidence_Weight"] == highest_weight
    ]
    strongest_text = " || ".join(
        _annotation_label(annotation) for annotation in strongest
    )
    return strongest_text, highest_weight, len(strongest) > 1


def process_annotations(
    input_file: str | Path = DEFAULT_INPUT_FILE,
    accession_column: str = DEFAULT_ACCESSION_COLUMN,
    raw_directory: str | Path = DEFAULT_RAW_DIRECTORY,
    output_file: str | Path = DEFAULT_OUTPUT_FILE,
    category_config: str | Path = DEFAULT_CATEGORY_CONFIG,
    scoring_config: str | Path = DEFAULT_SCORING_CONFIG,
    limit: int | None = None,
) -> ProcessingSummary:
    """Write one evidence-weighted platelet-function row per input protein.

    Category scores sum the strongest evidence weight for each distinct,
    dictionary-matched Biological Process GO ID. Repeated evidence for one GO
    ID does not increase its contribution. Other ontology terms are retained
    as supporting annotations and do not contribute to pathway scores.
    """
    if limit is not None and limit < 1:
        raise ValueError("limit must be at least 1 when provided.")

    input_list = read_accessions(input_file, accession_column)
    accessions = (
        input_list.accessions[:limit]
        if limit is not None
        else input_list.accessions
    )
    rules, platelet_patterns = _load_category_rules(category_config)
    evidence_weights, unmapped_weight, score_ontologies = _load_evidence_weights(
        scoring_config
    )
    if {rule.name for rule in rules} != set(CATEGORY_SCORE_COLUMNS):
        raise ValueError(
            "The category dictionary and category score columns differ. "
            "Update CATEGORY_SCORE_COLUMNS when adding or renaming a category."
        )
    raw_path = Path(raw_directory)
    output_path = Path(output_file)
    rows: list[dict[str, Any]] = []
    assigned_proteins = 0
    co_dominant_proteins = 0
    unmapped_evidence_codes: set[str] = set()

    for accession in accessions:
        metadata = input_list.metadata_by_accession[accession]
        original_accession = input_list.original_by_accession[accession]
        record_path = raw_path / f"{accession}.json"
        try:
            record = _read_json_object(record_path, "UniProt cache record")
        except FileNotFoundError:
            LOGGER.warning("No raw UniProt JSON found for %s at %s", accession, record_path)
            row = _identity_fields(
                accession, original_accession, metadata, None
            )
            record = None
            processing_status = "Raw UniProt record missing"
            processing_detail = "Run the retrieval module to fetch this accession."
        except (OSError, json.JSONDecodeError, ValueError) as error:
            LOGGER.error("Cannot read cached UniProt record for %s: %s", accession, error)
            row = _identity_fields(
                accession, original_accession, metadata, None
            )
            record = None
            processing_status = "Raw UniProt record unreadable"
            processing_detail = str(error)

        protein_annotations: list[dict[str, Any]] = []
        if record is not None:
            row = _identity_fields(
                accession, original_accession, metadata, record
            )
            processing_status = ""
            processing_detail = ""
            cross_references = record.get("uniProtKBCrossReferences", [])
            if not isinstance(cross_references, list):
                raise ValueError(
                    f"UniProt record {record_path} has no valid cross-reference list."
                )
            for cross_reference in cross_references:
                if not isinstance(cross_reference, dict):
                    continue
                if cross_reference.get("database") != "GO":
                    continue
                annotation = _annotation_row(
                    accession=accession,
                    original_accession=original_accession,
                    metadata=metadata,
                    record=record,
                    cross_reference=cross_reference,
                    rules=rules,
                    platelet_patterns=platelet_patterns,
                    evidence_weights=evidence_weights,
                    unmapped_weight=unmapped_weight,
                )
                if annotation is not None:
                    protein_annotations.append(annotation)

            category_term_weights: dict[str, dict[str, float]] = {
                category: {} for category in CATEGORY_SCORE_COLUMNS
            }
            for annotation in protein_annotations:
                if annotation["Evidence_Group"] == unmapped_weight[0]:
                    unmapped_evidence_codes.add(annotation["Evidence_Code"])
                if annotation["GO_Ontology"] not in score_ontologies:
                    continue
                for category in annotation["Scored_Functional_Categories"]:
                    current_weight = category_term_weights[category].get(
                        annotation["GO_ID"], 0.0
                    )
                    category_term_weights[category][annotation["GO_ID"]] = max(
                        current_weight, annotation["Evidence_Weight"]
                    )

            category_scores = {
                category: sum(term_weights.values())
                for category, term_weights in category_term_weights.items()
            }
            highest_category_score = max(category_scores.values(), default=0.0)
            top_categories = (
                [
                    category
                    for category in CATEGORY_SCORE_COLUMNS
                    if math.isclose(
                        category_scores[category],
                        highest_category_score,
                        rel_tol=1e-9,
                        abs_tol=1e-9,
                    )
                ]
                if highest_category_score > 0
                else []
            )
            if len(top_categories) == 1:
                assigned_proteins += 1
                processing_status = "Assigned"
                assigned_function = top_categories[0]
            elif len(top_categories) > 1:
                co_dominant_proteins += 1
                processing_status = "Co-dominant"
                assigned_function = "; ".join(top_categories)
            else:
                processing_status = (
                    "Supporting annotations only"
                    if protein_annotations
                    else "No dictionary-matched GO annotations"
                )
                assigned_function = "Unassigned"
                processing_detail = (
                    "No scoreable Biological Process annotation matched the "
                    "pathway dictionary."
                )

            strongest_text, strongest_weight, strongest_tie = (
                _strongest_bp_annotations(protein_annotations, score_ontologies)
            )
            row.update(
                Assigned_Platelet_Function=assigned_function,
                Top_Function_Categories="; ".join(top_categories),
                Function_Assignment_Status=processing_status,
                Top_Function_Score=(
                    highest_category_score if top_categories else ""
                ),
                Strongest_Evidence_Annotation=strongest_text,
                Strongest_Evidence_Weight=strongest_weight,
                Strongest_Evidence_Tie=strongest_tie,
                GO_BP_Term_Count=len(
                    {
                        annotation["GO_ID"]
                        for annotation in protein_annotations
                        if annotation["GO_Ontology"] == "Biological Process"
                    }
                ),
                GO_MF_Term_Count=len(
                    {
                        annotation["GO_ID"]
                        for annotation in protein_annotations
                        if annotation["GO_Ontology"] == "Molecular Function"
                    }
                ),
                GO_CC_Term_Count=len(
                    {
                        annotation["GO_ID"]
                        for annotation in protein_annotations
                        if annotation["GO_Ontology"] == "Cellular Component"
                    }
                ),
                GO_BP_Annotations=_format_annotation_group(
                    [
                        annotation
                        for annotation in protein_annotations
                        if annotation["GO_Ontology"] == "Biological Process"
                    ]
                ),
                GO_MF_Annotations=_format_annotation_group(
                    [
                        annotation
                        for annotation in protein_annotations
                        if annotation["GO_Ontology"] == "Molecular Function"
                    ]
                ),
                GO_CC_Annotations=_format_annotation_group(
                    [
                        annotation
                        for annotation in protein_annotations
                        if annotation["GO_Ontology"] == "Cellular Component"
                    ]
                ),
                Processing_Status=processing_status,
                Processing_Detail=processing_detail,
            )
            for category, column in CATEGORY_SCORE_COLUMNS.items():
                row[column] = category_scores[category]
        else:
            row.update(
                Assigned_Platelet_Function="Unassigned",
                Top_Function_Categories="",
                Function_Assignment_Status=processing_status,
                Top_Function_Score="",
                Strongest_Evidence_Annotation="",
                Strongest_Evidence_Weight="",
                Strongest_Evidence_Tie=False,
                GO_BP_Term_Count=0,
                GO_MF_Term_Count=0,
                GO_CC_Term_Count=0,
                GO_BP_Annotations="",
                GO_MF_Annotations="",
                GO_CC_Annotations="",
                Processing_Status=processing_status,
                Processing_Detail=processing_detail,
            )
            for column in CATEGORY_SCORE_COLUMNS.values():
                row[column] = 0.0
        rows.append(row)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_rows = [
        {column: row.get(column, "") for column in OUTPUT_COLUMNS}
        for row in rows
    ]
    pd.DataFrame(output_rows, columns=OUTPUT_COLUMNS).to_csv(
        output_path,
        index=False,
        encoding="utf-8-sig",
    )

    unassigned_proteins = len(accessions) - assigned_proteins - co_dominant_proteins
    LOGGER.info(
        "Processing complete: %d proteins; %d assigned; %d co-dominant; "
        "%d unassigned.",
        len(accessions),
        assigned_proteins,
        co_dominant_proteins,
        unassigned_proteins,
    )
    for evidence_code in sorted(unmapped_evidence_codes):
        LOGGER.warning(
            "Evidence code %r has no configured weight; its annotations use "
            "the configured unmapped weight of %.1f.",
            evidence_code or "(blank)",
            unmapped_weight[1],
        )
    LOGGER.info("Protein-level platelet-function CSV: %s", output_path)
    return ProcessingSummary(
        proteins=len(accessions),
        assigned_proteins=assigned_proteins,
        co_dominant_proteins=co_dominant_proteins,
        unassigned_proteins=unassigned_proteins,
        output_file=output_path,
    )


def _build_parser() -> argparse.ArgumentParser:
    """Define command-line inputs for processing already-cached UniProt data."""
    parser = argparse.ArgumentParser(
        description=(
            "Filter cached UniProt GO annotations to the configured platelet "
            "pathways and rank them by evidence weight."
        )
    )
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT_FILE)
    parser.add_argument(
        "--accession-column", default=DEFAULT_ACCESSION_COLUMN
    )
    parser.add_argument("--raw-dir", type=Path, default=DEFAULT_RAW_DIRECTORY)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT_FILE)
    parser.add_argument(
        "--category-config", type=Path, default=DEFAULT_CATEGORY_CONFIG
    )
    parser.add_argument(
        "--scoring-config", type=Path, default=DEFAULT_SCORING_CONFIG
    )
    parser.add_argument(
        "--limit",
        type=int,
        help="Process only the first N unique accessions for a quick test.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Run processing from the command line and report output counts."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(levelname)s: %(message)s",
    )
    args = _build_parser().parse_args(argv)
    summary = process_annotations(
        input_file=args.input,
        accession_column=args.accession_column,
        raw_directory=args.raw_dir,
        output_file=args.output,
        category_config=args.category_config,
        scoring_config=args.scoring_config,
        limit=args.limit,
    )
    print(
        f"Proteins: {summary.proteins}; assigned: "
        f"{summary.assigned_proteins}; co-dominant: "
        f"{summary.co_dominant_proteins}; unassigned: "
        f"{summary.unassigned_proteins}"
    )
    print(f"Output CSV: {summary.output_file}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
