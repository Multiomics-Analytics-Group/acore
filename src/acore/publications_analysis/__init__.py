import warnings
from urllib import error

import pandas as pd

try:
    from Bio import Entrez, Medline
except ImportError as e:
    raise ImportError(
        "Error importing Bio modules. Make sure biopython is installed. "
        "Install it with: pip install biopython"
        f"\n\nError: {e}"
    ) from e


# TODO: This should probably be changed to the email of the person installing ckg?
Entrez.email = "kg@dtu.dk"


def _warn_entrez_failure(id_list, error_name, exc):
    warnings.warn(
        f"{error_name}: Request to Bio.Entrez for PubMed ids {id_list} failed, "
        f"returning an empty DataFrame. Error: {exc}",
        RuntimeWarning,
        stacklevel=3,
    )


def getMedlineAbstracts(idList: list[str]) -> pd.DataFrame:
    fields = {
        "TI": "title",
        "AU": "authors",
        "JT": "journal",
        "DP": "date",
        "MH": "keywords",
        "AB": "abstract",
        "PMID": "PMID",
    }
    pubmedUrl = "https://www.ncbi.nlm.nih.gov/pubmed/"
    abstracts = pd.DataFrame()
    try:
        handle = Entrez.efetch(
            db="pubmed", id=idList, rettype="medline", retmode="json"
        )
        records = Medline.parse(handle)
        results = []
        for record in records:
            aux = {}
            for field, col in fields.items():
                if field in record:
                    aux[col] = record[field]

            if "PMID" in aux:
                aux["url"] = pubmedUrl + aux["PMID"]
            else:
                aux["url"] = ""
            results.append(aux)

        abstracts = pd.DataFrame.from_dict(results)
    except error.HTTPError as e:
        _warn_entrez_failure(idList, "HTTPError", e)
    except error.URLError as e:
        _warn_entrez_failure(idList, "URLError", e)
    except Exception as e:  # noqa: BLE001
        _warn_entrez_failure(idList, type(e).__name__, e)

    return abstracts


def get_publications_abstracts(
    data: pd.DataFrame,
    publication_col: str = "publication",
    join_by: list[str] | None = None,
    index: str = "PMID",
) -> pd.DataFrame:
    """
    Accesses NCBI PubMed over the WWW and retrieves the abstracts corresponding
    to a list of one or more PubMed IDs.

    :param data: pandas dataframe of diseases and publications linked to a list of
                proteins (columns: 'Diseases', 'Proteins', 'linkout' and 'publication').
    :param str publication_col: column label containing PubMed ids.
    :param list join_by: column labels to be kept from the input dataframe.
                         Default is ['publication','Proteins','Diseases'] if None.
    :param str index: column label containing PubMed ids from the NCBI retrieved data.
    :return: Pandas dataframe with publication information and columns 'PMID', 'abstract',
     'authors', 'date', 'journal', 'keywords', 'title', 'url', 'Proteins' and 'Diseases'.

    Example::

        result = get_publications_abstracts(data,
                    publication_col='publication',
                    join_by=['publication','Proteins','Diseases'],
                    index='PMID')
    """
    if join_by is None:
        join_by = ["publication", "Proteins", "Diseases"]
    abstracts = pd.DataFrame()
    if not data.empty:
        abstracts = getMedlineAbstracts(
            list(data.reset_index()[publication_col].unique())
        )
        if not abstracts.empty:
            abstracts = abstracts.set_index(index)
            abstracts = abstracts.join(
                data.reset_index()[join_by].set_index(publication_col)
            )
            abstracts.index.name = index
            abstracts = abstracts.reset_index()
    return abstracts
