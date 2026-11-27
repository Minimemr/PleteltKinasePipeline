"""Retrieve complete UniProtKB records for proteins in a mapping CSV.

The default input is the STRING mapping table copied into ``Data/Input``.
UniProt accessions drive the web queries; the other input columns (including
STRING IDs) are retained in ``InputAccessionList`` for later processing.
Successful API responses are cached as one complete JSON file per accession.
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import re
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterator, Sequence

import pandas as pd
import requests


# Resolve paths from this script, not the terminal's current directory.
TOOL_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT_FILE = TOOL_ROOT / "Data" / "Input" / "STRING_Mapping.csv"
DEFAULT_ACCESSION_COLUMN = "UniProt_Accession"
DEFAULT_RAW_DIRECTORY = TOOL_ROOT / "Data" / "Raw" / "UniProtKB"
DEFAULT_FAILURE_FILE = TOOL_ROOT / "Data" / "Raw" / "GO_Retrieval_Failures.csv"

# UniProt's search endpoint accepts multiple accessions in one OR query.
UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
UNIPROT_USER_AGENT = "GO_Annotation_Tool/0.1"
MAX_PAGE_SIZE = 500
# Retry only temporary service/rate-limit responses; other HTTP errors are reported.
RETRYABLE_STATUS_CODES = {429, 500, 502, 503, 504}
ACCESSION_PATTERN = re.compile(r"[A-Z0-9][A-Z0-9-]{0,19}\Z")
LOGGER = logging.getLogger(__name__)


class UniProtAPIError(RuntimeError):
    """Report a UniProt request that failed after its retry attempts."""


@dataclass(frozen=True)
class InputAccessionList:
    """Validated accessions plus the source-row metadata for each one.

    The uppercase accession is used for querying and cache filenames. The
    original spelling and all other CSV columns are kept for traceability and
    later joining annotations back to STRING IDs and protein names.
    """

    accessions: list[str]
    original_by_accession: dict[str, str]
    metadata_by_accession: dict[str, dict[str, str]]
    invalid_rows: list[dict[str, str]]
    row_count: int
    duplicate_count: int


@dataclass(frozen=True)
class RetrievalSummary:
    """Counts and file locations returned after a retrieval run."""

    input_rows: int
    unique_accessions: int
    cached_entries: int
    retrieved_entries: int
    not_found: int
    failed: int
    raw_directory: Path
    failure_file: Path


def read_accessions(
    input_file: str | Path,
    accession_column: str = DEFAULT_ACCESSION_COLUMN,
) -> InputAccessionList:
    """Read accessions and retain all source columns for downstream steps.

    Blank values are ignored. Duplicate accessions are identified
    case-insensitively and only their first row is used. Values with characters
    unsafe for a UniProt accession query are reported rather than silently
    dropped. ``keep_default_na=False`` keeps blank metadata as empty strings.
    """
    input_path = Path(input_file)
    data = pd.read_csv(input_path, dtype=str, keep_default_na=False)
    if accession_column not in data.columns:
        raise ValueError(
            f"{input_path.name} has no {accession_column!r} column. "
            f"Columns found: {', '.join(map(str, data.columns))}"
        )

    accessions: list[str] = []
    original_by_accession: dict[str, str] = {}
    metadata_by_accession: dict[str, dict[str, str]] = {}
    invalid_rows: list[dict[str, str]] = []
    seen_invalid: set[str] = set()
    duplicate_count = 0

    # Keep every column, not just the accession, so identifiers such as
    # STRING_ID can be attached to the GO results in a later stage.
    for row in data.to_dict(orient="records"):
        metadata = {str(key): str(value) for key, value in row.items()}
        original = metadata[accession_column].strip()
        if not original:
            continue

        accession = original.upper()
        if not ACCESSION_PATTERN.fullmatch(accession):
            if accession not in seen_invalid:
                invalid_rows.append(
                    {
                        "UniProt accession": original,
                        "Failure type": "Invalid accession format",
                        "Reason": (
                            "Only letters, digits and hyphens are accepted "
                            "in an accession query."
                        ),
                    }
                )
                seen_invalid.add(accession)
            continue

        if accession in original_by_accession:
            duplicate_count += 1
            continue

        accessions.append(accession)
        original_by_accession[accession] = original
        metadata_by_accession[accession] = metadata

    if not accessions and not invalid_rows:
        raise ValueError(
            f"No non-empty accessions were found in {input_path.name}."
        )

    return InputAccessionList(
        accessions=accessions,
        original_by_accession=original_by_accession,
        metadata_by_accession=metadata_by_accession,
        invalid_rows=invalid_rows,
        row_count=len(data),
        duplicate_count=duplicate_count,
    )


def _entry_accessions(entry: dict[str, Any]) -> set[str]:
    """Return every accession represented by one UniProt record.

    UniProt may return a record under a secondary accession from the input.
    Matching both primary and secondary values avoids missing that protein.
    """
    identifiers = {entry.get("primaryAccession", "")}
    secondary = entry.get("secondaryAccessions", [])
    if isinstance(secondary, list):
        identifiers.update(secondary)
    return {
        str(identifier).strip().upper()
        for identifier in identifiers
        if identifier
    }


def _cache_path(raw_directory: Path, accession: str) -> Path:
    """Build the path for the full JSON record cached for one accession."""
    return raw_directory / f"{accession}.json"


def _has_valid_cache(raw_directory: Path, accession: str) -> bool:
    """Check whether a previous successful response can be reused."""
    cache_file = _cache_path(raw_directory, accession)
    if not cache_file.is_file():
        return False

    try:
        with cache_file.open("r", encoding="utf-8") as json_file:
            entry = json.load(json_file)
    except (OSError, json.JSONDecodeError) as error:
        LOGGER.warning("Ignoring unreadable cache %s: %s", cache_file, error)
        return False

    if not isinstance(entry, dict) or not entry.get("primaryAccession"):
        LOGGER.warning("Ignoring invalid UniProt cache record: %s", cache_file)
        return False
    return True


def _save_raw_entry(
    raw_directory: Path,
    accession: str,
    entry: dict[str, Any],
) -> None:
    """Save the complete JSON record without exposing a partial cache file.

    Writing to a temporary file and replacing the target only after the write
    completes makes an interrupted run less likely to leave a corrupt cache.
    """
    raw_directory.mkdir(parents=True, exist_ok=True)
    cache_file = _cache_path(raw_directory, accession)
    temporary_file = cache_file.with_name(
        f".{cache_file.name}.{os.getpid()}.tmp"
    )
    with temporary_file.open("w", encoding="utf-8", newline="\n") as json_file:
        json.dump(entry, json_file, ensure_ascii=False, indent=2)
        json_file.write("\n")
    os.replace(temporary_file, cache_file)


def _retry_delay(
    attempt: int,
    minimum_delay_seconds: float,
    retry_after: str | None = None,
) -> float:
    """Use UniProt's Retry-After value or a capped exponential backoff."""
    if retry_after:
        try:
            return max(float(retry_after), minimum_delay_seconds)
        except ValueError:
            LOGGER.debug("Ignoring non-numeric Retry-After header %r", retry_after)
    return min(minimum_delay_seconds * (2**attempt), 30.0)


def _get_json_page(
    session: requests.Session,
    url: str,
    params: dict[str, str | int] | None,
    timeout_seconds: float,
    request_delay_seconds: float,
    max_retries: int,
) -> tuple[dict[str, Any], str | None]:
    """Request one API page, returning its JSON and the next-page URL.

    Temporary connection, rate-limit, and server errors are retried a bounded
    number of times. Permanent HTTP errors or malformed JSON are raised as a
    ``UniProtAPIError`` so the caller can record the affected batch.
    """
    for attempt in range(max_retries + 1):
        time.sleep(request_delay_seconds)
        try:
            response = session.get(
                url,
                params=params,
                headers={
                    "Accept": "application/json",
                    "User-Agent": UNIPROT_USER_AGENT,
                },
                timeout=timeout_seconds,
            )
        except requests.RequestException as error:
            if attempt == max_retries:
                raise UniProtAPIError(
                    f"UniProt request failed after {max_retries + 1} attempts: "
                    f"{error}"
                ) from error
            delay = _retry_delay(attempt, request_delay_seconds)
            LOGGER.warning(
                "UniProt connection error; retrying in %.1f seconds (%s)",
                delay,
                error,
            )
            time.sleep(delay)
            continue

        if response.status_code in RETRYABLE_STATUS_CODES:
            if attempt == max_retries:
                detail = response.text[:300].replace("\n", " ")
                raise UniProtAPIError(
                    f"UniProt returned HTTP {response.status_code} after "
                    f"{max_retries + 1} attempts: {detail}"
                )
            delay = _retry_delay(
                attempt,
                request_delay_seconds,
                response.headers.get("Retry-After"),
            )
            LOGGER.warning(
                "UniProt returned HTTP %s; retrying in %.1f seconds",
                response.status_code,
                delay,
            )
            time.sleep(delay)
            continue

        try:
            response.raise_for_status()
        except requests.HTTPError as error:
            detail = response.text[:300].replace("\n", " ")
            raise UniProtAPIError(
                f"UniProt returned HTTP {response.status_code}: {detail}"
            ) from error

        try:
            payload = response.json()
        except ValueError as error:
            raise UniProtAPIError(
                "UniProt returned a successful response that was not valid JSON."
            ) from error

        if not isinstance(payload, dict) or not isinstance(
            payload.get("results"), list
        ):
            raise UniProtAPIError(
                "UniProt JSON response did not contain a results list."
            )

        # UniProt supplies the next URL in the response's Link header.
        next_page = response.links.get("next", {}).get("url")
        return payload, next_page

    raise UniProtAPIError("UniProt request ended without a response.")


def _iter_search_entries(
    session: requests.Session,
    batch: Sequence[str],
    timeout_seconds: float,
    request_delay_seconds: float,
    max_retries: int,
) -> Iterator[dict[str, Any]]:
    """Yield results for a group of accessions, following every result page.

    Batching reduces the number of HTTP requests; pagination ensures the query
    is still complete if UniProt returns more entries than fit on one page.
    """
    query = "(" + " OR ".join(
        f"accession:{accession}" for accession in batch
    ) + ")"
    url: str | None = UNIPROT_SEARCH_URL
    params: dict[str, str | int] | None = {
        "query": query,
        "format": "json",
        "size": MAX_PAGE_SIZE,
    }

    while url is not None:
        payload, next_page = _get_json_page(
            session=session,
            url=url,
            params=params,
            timeout_seconds=timeout_seconds,
            request_delay_seconds=request_delay_seconds,
            max_retries=max_retries,
        )
        for entry in payload["results"]:
            if isinstance(entry, dict):
                yield entry
        url = next_page
        params = None


def _write_failures(
    failure_file: Path,
    failures: list[dict[str, str]],
) -> None:
    """Write all invalid, not-found and request-failure records to CSV."""
    failure_file.parent.mkdir(parents=True, exist_ok=True)
    columns = ("UniProt accession", "Failure type", "Reason")
    pd.DataFrame(failures, columns=columns).to_csv(
        failure_file,
        index=False,
        encoding="utf-8",
    )


def retrieve_from_csv(
    input_file: str | Path = DEFAULT_INPUT_FILE,
    accession_column: str = DEFAULT_ACCESSION_COLUMN,
    raw_directory: str | Path = DEFAULT_RAW_DIRECTORY,
    failure_file: str | Path = DEFAULT_FAILURE_FILE,
    batch_size: int = 50,
    timeout_seconds: float = 30.0,
    request_delay_seconds: float = 0.35,
    max_retries: int = 3,
    limit: int | None = None,
    refresh: bool = False,
) -> RetrievalSummary:
    """Retrieve complete UniProtKB JSON records, using successful caches.

    The workflow is: validate the input, skip already-cached accessions, query
    the remaining accessions in batches, save matching raw records, then write
    a CSV of invalid, not-found, or API-failed accessions.

    Results are cached one accession per JSON file. A later run skips valid
    cache entries and retries accessions without a successful cached response.
    Raw entry JSON is not flattened, so GO evidence and references remain
    available for the processing stage.
    """
    if batch_size < 1:
        raise ValueError("batch_size must be at least 1.")
    if timeout_seconds <= 0:
        raise ValueError("timeout_seconds must be greater than 0.")
    if request_delay_seconds < 0:
        raise ValueError("request_delay_seconds cannot be negative.")
    if max_retries < 0:
        raise ValueError("max_retries cannot be negative.")
    if limit is not None and limit < 1:
        raise ValueError("limit must be at least 1 when provided.")

    input_list = read_accessions(input_file, accession_column)
    accessions = input_list.accessions
    original_by_accession = input_list.original_by_accession

    # A limit is useful for a small test run; full runs use every valid row.
    if limit is not None:
        accessions = accessions[:limit]
        original_by_accession = {
            accession: original_by_accession[accession]
            for accession in accessions
        }

    raw_path = Path(raw_directory)
    failure_path = Path(failure_file)
    raw_path.mkdir(parents=True, exist_ok=True)

    # Avoid unnecessary API calls by treating valid saved JSON as complete.
    cached_accessions = {
        accession
        for accession in accessions
        if not refresh and _has_valid_cache(raw_path, accession)
    }
    pending = [
        accession for accession in accessions if accession not in cached_accessions
    ]
    failures = list(input_list.invalid_rows)
    found_this_run: set[str] = set()

    LOGGER.info(
        "Input rows: %d; unique valid accessions: %d; duplicates skipped: %d; "
        "already cached: %d",
        input_list.row_count,
        len(input_list.accessions),
        input_list.duplicate_count,
        len(cached_accessions),
    )

    with requests.Session() as session:
        for start in range(0, len(pending), batch_size):
            # A returned record can cover an accession scheduled in a later
            # batch if UniProt lists it as a secondary accession.
            batch = [
                accession
                for accession in pending[start : start + batch_size]
                if accession not in found_this_run
            ]
            if not batch:
                continue

            try:
                entries = _iter_search_entries(
                    session=session,
                    batch=batch,
                    timeout_seconds=timeout_seconds,
                    request_delay_seconds=request_delay_seconds,
                    max_retries=max_retries,
                )
                for entry in entries:
                    # Save a record under each matching input accession so
                    # secondary-accession cache lookups work on future runs.
                    matched = _entry_accessions(entry).intersection(accessions)
                    for accession in matched:
                        _save_raw_entry(raw_path, accession, entry)
                        found_this_run.add(accession)
            except UniProtAPIError as error:
                # Preserve entries already received if a later page fails.
                LOGGER.error("UniProt batch request failed: %s", error)
                # A successful query with no matching record means "not found".
                for accession in batch:
                    if accession not in found_this_run:
                        failures.append(
                            {
                                "UniProt accession": original_by_accession[accession],
                                "Failure type": "API request failed",
                                "Reason": str(error),
                            }
                        )
                continue

            for accession in batch:
                if accession not in found_this_run:
                    failures.append(
                        {
                            "UniProt accession": original_by_accession[accession],
                            "Failure type": "Not found",
                            "Reason": "UniProtKB search returned no matching entry.",
                        }
                    )

    _write_failures(failure_path, failures)
    not_found = sum(
        failure["Failure type"] == "Not found" for failure in failures
    )
    failed = len(failures) - not_found
    retrieved = len(found_this_run - cached_accessions)

    LOGGER.info(
        "Retrieval complete: %d cached, %d retrieved this run, %d not found, "
        "%d other failures.",
        len(cached_accessions),
        retrieved,
        not_found,
        failed,
    )
    LOGGER.info("Raw UniProt JSON: %s", raw_path)
    LOGGER.info("Failure report: %s", failure_path)

    return RetrievalSummary(
        input_rows=input_list.row_count,
        unique_accessions=len(accessions),
        cached_entries=len(cached_accessions),
        retrieved_entries=retrieved,
        not_found=not_found,
        failed=failed,
        raw_directory=raw_path,
        failure_file=failure_path,
    )


def _build_parser() -> argparse.ArgumentParser:
    """Create command-line options for full or limited retrieval runs."""
    parser = argparse.ArgumentParser(
        description="Retrieve and cache UniProtKB records containing GO annotations."
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT_FILE,
        help=(
            "Input CSV path (default: "
            "GO_Annotation_Tool/Data/Input/STRING_Mapping.csv)."
        ),
    )
    parser.add_argument(
        "--accession-column",
        default=DEFAULT_ACCESSION_COLUMN,
        help="CSV column containing UniProt accessions.",
    )
    parser.add_argument(
        "--limit",
        type=int,
        help="Retrieve only the first N unique valid accessions; useful for testing.",
    )
    parser.add_argument(
        "--batch-size",
        type=int,
        default=50,
        help="Number of accessions in each UniProt search query.",
    )
    parser.add_argument(
        "--refresh",
        action="store_true",
        help="Request entries again even when a valid raw cache already exists.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Parse command-line options, run retrieval, and print a short report."""
    logging.basicConfig(
        level=logging.INFO,
        format="%(levelname)s: %(message)s",
    )
    args = _build_parser().parse_args(argv)
    summary = retrieve_from_csv(
        input_file=args.input,
        accession_column=args.accession_column,
        batch_size=args.batch_size,
        limit=args.limit,
        refresh=args.refresh,
    )
    print(
        f"Input rows: {summary.input_rows}; unique accessions: "
        f"{summary.unique_accessions}; cached: {summary.cached_entries}; "
        f"retrieved now: {summary.retrieved_entries}; not found: "
        f"{summary.not_found}; other failures: {summary.failed}"
    )
    print(f"Raw JSON cache: {summary.raw_directory}")
    print(f"Failure report: {summary.failure_file}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
