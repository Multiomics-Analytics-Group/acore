"""Download files from the internet."""

import requests


def download_file(url: str, local_filename: str) -> None:
    """Download a file from the internet.

    Raises
    ------
    RuntimeError
        If the request fails or the file cannot be written. The message names
        the URL and the local file.
    """
    try:
        with requests.get(url, stream=True, timeout=60) as response:
            response.raise_for_status()
            with open(local_filename, "wb") as local_file:
                local_file.writelines(response.iter_content(chunk_size=8192))
    except (requests.RequestException, OSError) as error:
        raise RuntimeError(
            f"Could not download {url!r} to {local_filename!r}: {error}. "
            "Check the URL, your network connection and that the target "
            "directory exists and is writable."
        ) from error
