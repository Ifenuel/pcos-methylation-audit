#!/usr/bin/env python3
"""Download GSE213363 and GSE80468 from NCBI GEO and build metadata.csv.

Requires only Python 3.8+ (standard library) and curl.
Usage: python3 scripts/00_download_data.py [--https] [--metadata-only]
"""

import argparse
import csv
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

# SHA-256 values of the raw archives used for the reported analysis.
DATASETS = {
    "GSE213363": {"samples": 112, "sha256": "88788de83a9af04eb801f889bca7a584ec00308027e915eb1239fb89731a84ff"},
    "GSE80468": {"samples": 60, "sha256": "759cec9bd91d9903606697834bc399bdc802076aac35ac5a94f505bf382dfb93"},
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def series_path(gse):
    return f"/geo/series/{gse[:-3]}nnn/{gse}"


def fetch_header(url):
    """Read only the sample metadata, stopping before the processed data matrix."""
    is_ftp = url.startswith("ftp:")
    child = r"""
import gzip, sys, urllib.request
with urllib.request.urlopen(sys.argv[1], timeout=float(sys.argv[2])) as response:
    with gzip.GzipFile(fileobj=response) as stream:
        lines = []
        for line in stream:
            if line.startswith(b"!series_matrix_table_begin"):
                sys.stdout.buffer.write(b"".join(lines))
                sys.exit(0)
            lines.append(line)
sys.exit("Series metadata header not found")
"""
    result = subprocess.run(
        [sys.executable, "-c", child, url, "10" if is_ftp else "30"],
        stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        timeout=20 if is_ftp else 120,
    )
    if result.returncode != 0:
        err = result.stderr.decode("utf-8", errors="replace").strip().splitlines()
        raise RuntimeError(err[-1] if err else f"Metadata reader exited with {result.returncode}")
    return result.stdout


def fetch(remote, dest, https_only=False, metadata=False):
    """Try GEO FTP first, then the same path on NCBI's HTTPS mirror."""
    schemes = ["https"] if https_only else ["ftp", "https"]
    dest.parent.mkdir(parents=True, exist_ok=True)
    errors = []
    for scheme in schemes:
        url = f"{scheme}://ftp.ncbi.nlm.nih.gov{remote}"
        part = dest.with_name(dest.name + ".part")
        print(f"Downloading {url}", flush=True)
        is_ftp = scheme == "ftp"
        cmd = [
            "curl", "--fail", "--location", "--silent", "--show-error",
            "--connect-timeout", "10" if is_ftp else "30",
            "--retry", "0" if is_ftp else "2",
            "--speed-limit", "1024", "--speed-time", "20" if is_ftp else "90",
            url, "--output", str(part),
        ]
        try:
            if metadata:
                part.write_bytes(fetch_header(url))
            else:
                subprocess.run(cmd, check=True)
            os.replace(part, dest)
            return
        except (RuntimeError, OSError, subprocess.CalledProcessError,
                subprocess.TimeoutExpired, EOFError) as e:
            errors.append(f"{url}: {e}")
            print(f"Transfer failed: {e}", file=sys.stderr, flush=True)
            if part.exists():
                part.unlink()
    raise RuntimeError("All downloads failed:\n" + "\n".join(errors))


def parse_metadata(gse, header_path):
    sample_fields = []
    with open(header_path, encoding="utf-8", newline="") as f:
        for row in csv.reader(f, delimiter="\t"):
            if row and row[0] == "!series_matrix_table_begin":
                break
            if row and row[0].startswith("!Sample_"):
                sample_fields.append(row)

    def get(name):
        matches = [r[1:] for r in sample_fields if r[0] == name]
        if len(matches) != 1:
            raise ValueError(f"{gse}: expected one {name} row, found {len(matches)}")
        return matches[0]

    gsms = get("!Sample_geo_accession")
    titles = get("!Sample_title")
    rows = []
    for i, gsm in enumerate(gsms):
        chars = {}
        bases = set()
        for field in sample_fields:
            value = field[i + 1]
            if field[0].startswith("!Sample_characteristics"):
                key, sep, val = value.partition(":")
                if sep:
                    chars[key.strip().lower()] = val.strip()
            elif field[0].startswith("!Sample_supplementary_file"):
                m = re.search(r"/?(GSM\d+_\d+_R\d+C\d+)_(Grn|Red)\.idat\.gz$", value)
                if m:
                    bases.add((m.group(1), m.group(2)))
        green = [b for b, c in bases if c == "Grn"]
        red = [b for b, c in bases if c == "Red"]
        if len(green) != 1 or green != red or not green[0].startswith(gsm + "_"):
            raise ValueError(f"{gse}: unexpected IDAT files for {gsm}: {sorted(bases)}")
        base = green[0]
        sentrix_full = base[len(gsm) + 1:]
        sentrix_id, sentrix_pos = sentrix_full.split("_")
        title = titles[i]

        if gse == "GSE213363":
            m = re.search(r"\[(\d+)([AB])\]", title)
            if not m:
                raise ValueError(f"Unrecognised sample title: {title}")
            arms = {"Resistance Training": "Resistance", "Aerobic Continuous Training": "Aerobic"}
            rows.append({
                "gsm": gsm,
                "title": title,
                "subject_id": "S" + m.group(1),
                "timepoint": {"B": "Pre", "A": "Post"}[m.group(2)],
                "arm": arms[chars["group"]],
                "sentrix_full": sentrix_full,
                "sentrix_id": sentrix_id,
                "sentrix_pos": sentrix_pos,
                "idat_basename": base,
            })
        else:
            if chars["sentrix_id"] != sentrix_id or chars["sentrix_position"] != sentrix_pos:
                raise ValueError(f"Chip metadata disagree with IDAT filename for {gsm}")
            diagnoses = {"healthy control": "Control", "PCOS": "PCOS"}
            rows.append({
                "gsm": gsm,
                "title": title,
                "diagnosis": diagnoses[chars["diagnosis"]],
                "sentrix_id": sentrix_id,
                "sentrix_pos": sentrix_pos,
                "idat_basename": base,
            })

    expected = DATASETS[gse]["samples"]
    if len(rows) != expected or len(set(gsms)) != expected:
        raise ValueError(f"{gse}: expected {expected} unique samples, found {len(rows)}")
    return rows


def extract_idats(archive, dest, rows):
    dest.mkdir(parents=True, exist_ok=True)
    expected = {
        f"{r['idat_basename']}_{channel}.idat.gz"
        for r in rows for channel in ("Grn", "Red")
    }
    extracted = set()
    with tarfile.open(archive, "r") as tar:
        for member in tar:
            if not member.name.endswith(".idat.gz"):
                continue  # GEO archives also contain array manifest files.
            name = member.name
            if not member.isfile() or name not in expected or name in extracted:
                raise ValueError(f"Unexpected archive member: {name}")
            target = dest / name
            part = dest / (name + ".part")
            with tar.extractfile(member) as src, open(part, "wb") as out:
                shutil.copyfileobj(src, out)
            os.replace(part, target)
            extracted.add(name)
    missing = expected - extracted
    if missing:
        raise ValueError(f"Archive is missing {len(missing)} IDAT files, e.g. {sorted(missing)[0]}")
    print(f"Extracted {len(extracted)} IDAT files to {dest}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--https", action="store_true", help="Use NCBI HTTPS directly instead of trying FTP first")
    parser.add_argument("--metadata-only", action="store_true", help="Download and build sample metadata only")
    args = parser.parse_args()
    if shutil.which("curl") is None:
        parser.error("curl is required")

    for gse, info in DATASETS.items():
        folder = ROOT / "data" / gse
        folder.mkdir(parents=True, exist_ok=True)
        header = folder / "series_metadata.txt"
        if not header.exists():
            fetch(f"{series_path(gse)}/matrix/{gse}_series_matrix.txt.gz",
                  header, args.https, metadata=True)
        rows = parse_metadata(gse, header)
        with open(folder / "metadata.csv", "w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), quoting=csv.QUOTE_MINIMAL, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(f"{gse}: wrote metadata for {len(rows)} samples", flush=True)
        if args.metadata_only:
            continue

        archive = folder / f"{gse}_RAW.tar"
        if archive.exists() and sha256(archive) != info["sha256"]:
            raise RuntimeError(f"{archive} does not match the expected SHA-256. Remove it and rerun.")
        if not archive.exists():
            fetch(f"{series_path(gse)}/suppl/{gse}_RAW.tar", archive, args.https)
            actual = sha256(archive)
            if actual != info["sha256"]:
                archive.unlink()
                raise RuntimeError(f"{gse}: SHA-256 mismatch (downloaded file {actual})")
        extract_idats(archive, folder / "idats", rows)


if __name__ == "__main__":
    main()
