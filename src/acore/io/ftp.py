import ftplib
from pathlib import Path


def download_from_ftp(
    ftp_url: str, user: str, password: str, to: str | Path, file_name: str
) -> str:
    """Download a file from an FTP server."""
    to = Path(to)
    to.mkdir(parents=True, exist_ok=True)
    try:
        domain = ftp_url.split("/")[2]
        ftp_file = "/".join(ftp_url.split("/")[3:])
        with ftplib.FTP(domain) as ftp:
            ftp.login(user=user, passwd=password)
            with open(to / file_name, "wb") as fp:
                ftp.retrbinary("RETR " + ftp_file, fp.write)
    except (
        ftplib.error_reply,
        ftplib.error_temp,
        ftplib.error_perm,
        ftplib.error_proto,
    ) as err:
        # Keep the ftplib exception type so callers can still catch it.
        raise type(err)(f"{err} (URL: {ftp_url})") from err
