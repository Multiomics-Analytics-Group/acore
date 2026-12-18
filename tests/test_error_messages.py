"""Exceptions raised from library code name what failed and for which input."""

import ftplib
import subprocess
from unittest import mock

import numpy as np
import pandas as pd
import pytest
import requests
from acore.differential_regulation import tests as dr_tests
from acore.enrichment_analysis import run_ssgsea
from acore.io import kegg, pride, uncompress
from acore.io.download import download_file
from acore.io.ftp import download_from_ftp
from acore.io.uniprot import uniprot as uniprot_api
from acore.permutation_test import paired_permutation
from acore.publications_analysis import getMedlineAbstracts
from acore.types import check_numeric_dataframe, select_numeric_columns


def _response(status_ok=True, text="", json_data=None, url="https://x.test/y"):
    response = mock.Mock()
    response.text = text
    response.url = url
    if status_ok:
        response.raise_for_status.return_value = None
    else:
        response.raise_for_status.side_effect = requests.HTTPError("503 error")
    if json_data is None:
        response.json.side_effect = ValueError("not json")
    else:
        response.json.return_value = json_data
    return response


# download_file
def test_download_file_names_url_and_target_when_request_fails(tmp_path):
    # Given a request that fails
    target = str(tmp_path / "out.bin")
    failing_get = mock.Mock(side_effect=requests.ConnectionError("boom"))

    # When downloading
    with mock.patch("acore.io.download.requests.get", failing_get):
        with pytest.raises(RuntimeError) as excinfo:
            download_file("https://x.test/file", target)

    # Then the message has URL and file, and the cause is chained
    assert "https://x.test/file" in str(excinfo.value)
    assert target in str(excinfo.value)
    assert isinstance(excinfo.value.__cause__, requests.ConnectionError)


# kegg
def test_cid_to_kegg_id_names_cid_when_http_error():
    # Given a failing KEGG response
    response = _response(status_ok=False)

    # When converting
    with mock.patch("acore.io.kegg.requests.get", return_value=response):
        with pytest.raises(RuntimeError, match="PubChem CID 3323"):
            kegg.cid_to_kegg_id(3323)


def test_cid_to_kegg_id_shows_unexpected_response():
    # Given a response without a tab
    response = _response(text="garbage")

    # When converting
    with mock.patch("acore.io.kegg.requests.get", return_value=response):
        with pytest.raises(ValueError, match="garbage"):
            kegg.cid_to_kegg_id(3323)


def test_link_kegg_batch_names_batch_and_url_when_http_error():
    # Given a failing KEGG response
    response = _response(status_ok=False)

    # When linking
    with mock.patch("acore.io.kegg.requests.get", return_value=response):
        with pytest.raises(RuntimeError, match=r"hsa:1\+hsa:2.*rest.kegg.jp"):
            kegg.link_kegg_batch("ko", ["hsa:1", "hsa:2"])


def test_parse_compound_pathway_mapping_names_malformed_line():
    # Given a mapping whose second line has no tab
    raw_mapping = "cpd:C1\tpath:map1\nbroken-line"

    # When parsing
    with pytest.raises(ValueError) as excinfo:
        kegg.parse_compound_pathway_mapping(raw_mapping)

    # Then the line number and content are named
    assert "line 2" in str(excinfo.value)
    assert "broken-line" in str(excinfo.value)


def test_lookup_cid_to_kegg_id_names_dump_when_unreadable():
    # Given an unreadable bundled file
    with mock.patch("acore.io.kegg.pd.read_csv", side_effect=OSError("denied")):
        # When looking up
        with pytest.raises(RuntimeError, match="pubchem_to_kegg_ids.csv"):
            kegg.lookup_cid_to_kegg_id([1])


# pride
def test_download_pride_data_names_project_when_http_error():
    # Given a failing PRIDE API
    response = _response(status_ok=False)

    # When downloading
    with mock.patch("acore.io.pride.requests.get", return_value=response):
        with pytest.raises(RuntimeError, match="PXD000001"):
            pride.download_PRIDE_data("PXD000001", "f.raw")


def test_download_pride_data_names_missing_date_field():
    # Given a project without the requested date field
    response = _response(json_data={"title": "x"})

    # When downloading
    with mock.patch("acore.io.pride.requests.get", return_value=response):
        with pytest.raises(KeyError, match="publicationDate"):
            pride.download_PRIDE_data("PXD000001", "f.raw")


# uniprot
def test_check_response_reports_non_json_body():
    # Given a failing response with an HTML body
    response = _response(status_ok=False, text="<html>Bad gateway</html>")

    # When checking
    with pytest.raises(requests.HTTPError, match="Bad gateway"):
        uniprot_api.check_response(response)


def test_submit_id_mapping_names_databases_when_request_fails():
    # Given a connection error
    failing_post = mock.Mock(side_effect=requests.Timeout("slow"))

    # When submitting
    with mock.patch("acore.io.uniprot.uniprot.requests.post", failing_post):
        with pytest.raises(RuntimeError, match="UniProtKB_AC-ID -> UniProtKB"):
            uniprot_api.submit_id_mapping("UniProtKB_AC-ID", "UniProtKB", ["P1"])

    # Then a timeout was passed
    assert "timeout" in failing_post.call_args.kwargs


def test_id_mapping_job_failure_names_job_and_status():
    # Given a job that ended in an error state
    response = _response(json_data={"jobStatus": "ERROR"})

    # When waiting for results
    with mock.patch.object(uniprot_api.session, "get", return_value=response):
        with pytest.raises(RuntimeError, match="job abc123.*'ERROR'"):
            uniprot_api.check_id_mapping_results_ready("abc123")


def test_annotation_nan_error_counts_values():
    # Given an annotation frame whose NaN survives the cleaning steps
    from acore.io.uniprot import process_annotations

    annotations = pd.DataFrame({"From": ["P1", "P2"], "x": ["a", "b"]})
    keep_nan = mock.patch.object(pd.DataFrame, "dropna", lambda self, *a, **k: self)
    nan_to_na = mock.patch.object(
        pd.DataFrame, "replace", lambda self, *a, **k: self.mask(self == "a")
    )

    # When processing
    with keep_nan, nan_to_na:
        with pytest.raises(ValueError, match="1 NaN values"):
            process_annotations(annotations, "x")


# uncompress
def test_unrar_raises_error_naming_file_without_printing(tmp_path, capsys):
    # Given unrar failing
    archive = tmp_path / "a.rar"
    failure = subprocess.CalledProcessError(1, "unrar", stderr="corrupt")

    # When extracting
    with mock.patch("acore.io.uncompress._find_unrar", return_value="/bin/unrar"):
        with mock.patch("acore.io.uncompress.subprocess.run", side_effect=failure):
            with pytest.raises(RuntimeError, match="a.rar.*corrupt"):
                uncompress.unrar(archive, tmp_path / "out")

    # Then nothing was printed
    assert capsys.readouterr().out == ""


# ftp
def test_download_from_ftp_keeps_type_and_adds_url(tmp_path):
    # Given a permanent FTP error
    ftp = mock.MagicMock()
    ftp.__enter__.return_value.login.side_effect = ftplib.error_perm("550 nope")

    # When downloading
    with mock.patch("acore.io.ftp.ftplib.FTP", return_value=ftp):
        with pytest.raises(ftplib.error_perm) as excinfo:
            download_from_ftp("ftp://h.test/a/b.txt", "", "", str(tmp_path), "b.txt")

    # Then the URL is in the message once, with no boilerplate
    assert "ftp://h.test/a/b.txt" in str(excinfo.value)
    assert "550 nope" in str(excinfo.value)


# enrichment
def test_run_ssgsea_rejects_outdir_none():
    # Given outdir=None, which has no directory to create
    data = pd.DataFrame({"a": [1.0]})

    # When running
    with pytest.raises(ValueError, match="outdir"):
        run_ssgsea(data, pd.DataFrame(), "annotation", "identifier", outdir=None)


# warnings instead of print
def test_repeated_measures_anova_warns_when_it_fails():
    # Given a frame lacking the required columns
    df = pd.DataFrame({"x": [1.0, 2.0]})

    # When calculating
    with pytest.warns(RuntimeWarning, match="column: x"):
        result = dr_tests.calculate_repeated_measures_anova(df, "x")

    # Then NaN values are still returned
    assert result[0] == "x"


def test_get_medline_abstracts_warns_and_returns_empty_on_failure():
    # Given Entrez failing
    with mock.patch(
        "acore.publications_analysis.Entrez.efetch", side_effect=OSError("down")
    ):
        # When fetching
        with pytest.warns(RuntimeWarning, match="PubMed ids.*down"):
            result = getMedlineAbstracts(["1"])

    # Then the old contract holds
    assert result.empty


# types and permutation
def test_check_numeric_dataframe_names_actual_type():
    with pytest.raises(TypeError, match="got list"):
        check_numeric_dataframe([1, 2])


def test_select_numeric_columns_names_actual_type():
    with pytest.raises(TypeError, match="got dict"):
        select_numeric_columns({})


def test_paired_permutation_reports_shapes():
    with pytest.raises(ValueError, match=r"\(3,\).*\(4,\)"):
        paired_permutation(np.zeros(3), np.zeros(4))
