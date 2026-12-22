# %%
# region: Imports and constants
import re
from collections import defaultdict
from collections.abc import Iterable
from pathlib import Path
from urllib import error, request

import pandas as pd
import requests

KEGG_API_BASE_URL = "https://rest.kegg.jp"
_KO_TERM_PATTERN = re.compile(r"^(?:ko:)?(K\d{5})$", re.IGNORECASE)
MAX_KEGG_BATCH_SIZE = 10

__all__ = [
    "cid_to_kegg_id",
    "fetch_kegg_ko_descriptions",
    "link_kegg_batch",
    "lookup_cid_to_kegg_id",
    "parse_compound_pathway_mapping",
    "parse_kegg_name_description",
]

DUMP_CID_TO_KEGGID = Path(__file__).resolve().parent / "pubchem_to_kegg_ids.csv"


def lookup_cid_to_kegg_id(pubchem_cid: Iterable[int]) -> pd.Series | None:
    """Look up KEGG IDs for a list of PubChem CIDs using a pre-downloaded mapping file.


    Parameters
    ----------
    pubchem_cid : Iterable[int]
        A list of PubChem CIDs to look up.

    Returns
    -------
    pd.Series | None
        A Series mapping PubChem CIDs to KEGG IDs, or None if no matches are found.
    """
    try:
        s_cid_to_kegg = pd.read_csv(DUMP_CID_TO_KEGGID, index_col=0).squeeze()
    except (OSError, pd.errors.ParserError, pd.errors.EmptyDataError) as error:
        raise RuntimeError(
            f"Could not read the bundled PubChem-to-KEGG mapping at "
            f"{DUMP_CID_TO_KEGGID}: {error}. Reinstall acore to restore the file."
        ) from error
    ret = s_cid_to_kegg.loc[s_cid_to_kegg.index.isin(pubchem_cid)]
    return ret if not ret.empty else None


def cid_to_kegg_id(pubchem_cid: int) -> str | None:
    """Convert a single PubChem CID to a KEGG compound ID via KEGG conv API."""
    url = f"{KEGG_API_BASE_URL}/conv/compound/pubchem:{pubchem_cid}"
    r = requests.get(url, timeout=30)
    try:
        r.raise_for_status()
    except requests.HTTPError as error:
        raise RuntimeError(
            f"KEGG request for PubChem CID {pubchem_cid} failed ({url}): {error}"
        ) from error
    response_text = r.text.strip()
    if not response_text:
        return None
    # Response format: "pubchem:{cid}\tcpd:{kegg_id}"
    columns = response_text.split("\t")
    if len(columns) < 2:
        raise ValueError(
            f"Unexpected KEGG response for PubChem CID {pubchem_cid} ({url}): "
            f"expected 'pubchem:<cid>\\tcpd:<id>', got {response_text!r}."
        )
    kegg_id = columns[1].removeprefix("cpd:")
    return kegg_id


def link_kegg_batch(target_db: str, gene_ids: Iterable[str]) -> str:
    """Fetch from KEGG in batches informations.

    Docs: https://www.kegg.jp/kegg/rest/keggapi.html

    Parameters
    ----------
    target_db : str
        Target endpoint of KEGG API, e.g. "ko" or "pathway".
    gene_ids : list of str
        List of KEGG gene IDs to query.

    Returns
    -------
    str
        A list of strings containing the fetched information.
    """

    gene_ids = list(gene_ids)
    results: list[str] = []
    # maximum of 10 gene IDs per request, as per KEGG API documentation for GET requests
    # ! To Do: see if this is true also for link requests.
    for i in range(0, len(gene_ids), MAX_KEGG_BATCH_SIZE):
        batch = "+".join(gene_ids[i : i + MAX_KEGG_BATCH_SIZE])
        url = f"{KEGG_API_BASE_URL}/link/{target_db}/{batch}"
        r = requests.get(url, timeout=30)
        try:
            r.raise_for_status()
        except requests.HTTPError as error:
            raise RuntimeError(
                f"KEGG link request for batch {batch!r} failed ({url}): {error}"
            ) from error
        results.append(r.text)
    return "".join(results)


def parse_compound_pathway_mapping(raw_mapping: str) -> dict[str, list[str]]:
    """Parse tab-delimited KEGG-style compound/pathway mappings into a dictionary."""
    compound_to_pathways: defaultdict[str, list[str]] = defaultdict(list)

    for line_number, line in enumerate(
        raw_mapping.strip().strip("'").splitlines(), start=1
    ):
        columns = line.split("\t", maxsplit=1)
        if len(columns) != 2:
            raise ValueError(
                f"Malformed KEGG mapping on line {line_number}: expected "
                f"'<compound>\\t<pathway>', got {line!r}."
            )
        compound_id, pathway_id = columns
        compound_to_pathways[compound_id].append(pathway_id)

    return dict(compound_to_pathways)


def parse_kegg_name_description(raw_text: str) -> dict[str, dict[str, str]]:
    """Parse KEGG pathway entries into ENTRY -> {NAME, DESCRIPTION}."""
    entries: dict[str, dict[str, str]] = {}

    for block in raw_text.split("///"):
        block = block.strip()
        if not block:
            continue

        fields = _parse_kegg_flat_file_entry(block)
        entry_id = fields.get("ENTRY", "").split()[0]
        if not entry_id:
            continue

        entries[entry_id] = {
            "NAME": fields.get("NAME", ""),
            "DESCRIPTION": fields.get("DESCRIPTION", ""),
        }
    return entries


def fetch_kegg_ko_descriptions(
    ko_terms: Iterable[str],
    timeout: float = 30.0,
) -> pd.DataFrame:
    """Fetch common descriptions for KEGG KO terms.

    Parameters
    ----------
    ko_terms : Iterable[str]
        KEGG KO identifiers such as ``K03007`` or ``ko:K03007``.
    timeout : float, optional
        Timeout in seconds for each KEGG API request.

    Returns
    -------
    pd.DataFrame
        A DataFrame with columns ``ko_term``, ``symbol`` and
        ``common_description``.

    Notes
    -----
    The KEGG API accepts up to 10 entry identifiers per request. This helper
    batches larger inputs automatically.
    """
    normalized_terms = _unique_in_order(_normalize_ko_term(term) for term in ko_terms)
    if not normalized_terms:
        return pd.DataFrame(columns=["ko_term", "symbol", "common_description"]).astype(
            str
        )

    rows: list[dict[str, str]] = []
    for batch in _batched(normalized_terms, MAX_KEGG_BATCH_SIZE):
        response_text = _fetch_kegg_batch(batch, timeout=timeout)
        rows.extend(_parse_kegg_ko_entries(response_text))

    return pd.DataFrame(rows, columns=["ko_term", "symbol", "common_description"])


def _fetch_kegg_batch(ko_terms: list[str], timeout: float) -> str:
    batch_arg = "+".join(ko_terms)
    url = f"{KEGG_API_BASE_URL}/get/{batch_arg}"
    try:
        with request.urlopen(url, timeout=timeout) as response:
            return response.read().decode("utf-8")
    except error.URLError as exc:
        raise RuntimeError(f"Failed to fetch KEGG KO data from {url}") from exc


def _parse_kegg_ko_entries(response_text: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for entry_text in response_text.split("///"):
        stripped_entry = entry_text.strip()
        if not stripped_entry:
            continue
        fields = _parse_kegg_flat_file_entry(stripped_entry)
        entry_id = fields.get("ENTRY", "").split()[0]
        if not entry_id:
            continue
        rows.append(
            {
                "ko_term": f"ko:{entry_id}",
                "symbol": fields.get("SYMBOL", ""),
                "common_description": fields.get("NAME", ""),
            }
        )
    return rows


def _parse_kegg_flat_file_entry(entry_text: str) -> dict[str, str]:
    parsed_fields: dict[str, list[str]] = {}
    current_field = ""

    for line in entry_text.splitlines():
        field_name = line[:12].strip()
        field_value = line[12:].strip()
        if field_name:
            current_field = field_name
            parsed_fields.setdefault(current_field, []).append(field_value)
            continue
        if current_field:
            parsed_fields[current_field].append(field_value)

    return {
        field_name: " ".join(values).strip()
        for field_name, values in parsed_fields.items()
    }


def _normalize_ko_term(ko_term: str) -> str:
    stripped_term = ko_term.strip()
    match = _KO_TERM_PATTERN.fullmatch(stripped_term)
    if not match:
        raise ValueError(
            f"Invalid KEGG KO term {ko_term!r}. Expected values like 'K03007' or "
            "'ko:K03007'."
        )
    return f"ko:{match.group(1).upper()}"


def _unique_in_order(values: Iterable[str]) -> list[str]:
    return list(dict.fromkeys(values))


def _batched(values: list[str], batch_size: int) -> Iterable[list[str]]:
    for index in range(0, len(values), batch_size):
        yield values[index : index + batch_size]


# endregion

if __name__ == "__main__":
    # Example KEGG gene IDs for testing (fetched from UniProt)
    kegg_genes = [
        "yli:7009397",
        "yli:7009411",
        "yli:2910294",
        "yli:2912002",
        "hsa:3099",
    ]
    results = link_kegg_batch("ko", kegg_genes)
    print(results)
    pathways = link_kegg_batch("pathway", kegg_genes)
    print(pathways)
    # https://rest.kegg.jp/list/path:hsa00010+path:hsa00500
    # curl -fsSL https://rest.kegg.jp/link/pathway/yli:2912002
    # curl -fsSL https://rest.kegg.jp/get/path:yli00592
    # %%
    df = fetch_kegg_ko_descriptions(["ko:K03007", "K02143", "ko:K00844"])
    print(df)

    # %%
    pubchem_id = 3323
    kegg_id = cid_to_kegg_id(pubchem_id)
    print(kegg_id)
