"""Download the cited files from their publishers to a user-selected directory.

This opt-in step uses Python over HTTPS. No executable or workbook code is run.
Exact byte hashes guard against silently substituting newer source snapshots.
"""
from pathlib import Path
from urllib.parse import urlsplit
import argparse
import hashlib
import json
import urllib.request
import urllib.error
import time

ROOT = Path(__file__).resolve().parent
SOURCES = ("inputs/itp_sources.json", "inputs/c3_source.json")
ALLOWED = {"phenome.jax.org", "pmc-oa-opendata.s3.amazonaws.com"}


def sources(include_report):
    records = {}
    paths = SOURCES + (("verification/primary2009.json",) if include_report else ())
    for path in paths:
        data = json.loads((ROOT / path).read_text(encoding="utf-8"))
        for item in data if isinstance(data, list) else [data]:
            name = item["file"]
            url = urlsplit(item["url"])
            if (not name or Path(name).name != name or not name.endswith((".xlsx", ".xml", ".docx"))
                    or url.scheme != "https" or url.netloc not in ALLOWED):
                raise ValueError("Unexpected input name or source")
            pair = item["url"], item["sha256"]
            if records.setdefault(name, pair) != pair:
                raise ValueError("Conflicting digests or URLs for " + name)
    return records


def retrieve(directory, name, url, expected):
    path = directory / name
    if path.exists() or path.is_symlink():
        if path.is_symlink() or not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"{name} already exists and does not match. Use a fresh directory.")
        return "verified existing"
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=50) as response:
                if urlsplit(response.geturl()).scheme != "https":
                    raise ValueError("HTTPS required")
                data = response.read(32_000_001)
            break
        except urllib.error.HTTPError as exc:
            if exc.code not in (429, 500, 502, 503, 504) or attempt == 2:
                raise
        except (urllib.error.URLError, TimeoutError):
            if attempt == 2:
                raise
        time.sleep(2 ** (attempt + 1))
    if len(data) > 32_000_000 or hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"Digest mismatch for {name}. Check the publisher's version.")
    with path.open("xb") as stream:
        stream.write(data)
    return "downloaded and verified"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Directory outside this repository for the original files")
    parser.add_argument("--report", action="store_true", help="Also fetch the 2009 report XML and supplementary DOCX")
    args = parser.parse_args()
    folder = args.folder.resolve()
    if folder.is_relative_to(ROOT):
        parser.error("Select a directory outside the repository")
    folder.mkdir(parents=True, exist_ok=True)
    for name, (url, digest) in sources(args.report).items():
        print(name, retrieve(folder, name, url, digest), flush=True)


if __name__ == "__main__":
    main()
