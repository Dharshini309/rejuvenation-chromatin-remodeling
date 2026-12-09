"""
Step 1 - Download the processed ChIP-seq peak files for GSE67520.

For each histone mark and time point we fetch the authors' peak BED file,
store it uncompressed under data/raw/GSE67520/, check that it parses as BED,
and write a manifest (source URL, size, MD5, number of peaks) so the exact
inputs used for the figure are documented.

Files that are already present are not downloaded again, so the step is
safe to re-run. If the computer has no internet access, download the 18
files listed in config.SAMPLES by hand and place them in data/raw/GSE67520/
(either .bed or .bed.gz); this step will then just validate them.
"""

import gzip
import hashlib
import shutil
import sys
import urllib.request
from pathlib import Path

import pandas as pd

if __package__ in (None, ""):  # allow `python pipeline/step01_download.py`
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pipeline import config


def _md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _looks_like_bed(path: Path) -> int:
    """Return the number of interval lines; raise if the file is not BED-like."""
    n = 0
    with open(path, "rt") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                fields = line.split()
            int(fields[1]), int(fields[2])  # raises ValueError if not BED
            n += 1
    if n == 0:
        raise ValueError(f"{path.name} contains no intervals")
    return n


def _fetch(url: str, dest: Path) -> None:
    """Download url to dest, decompressing on the fly if it is gzipped."""
    tmp = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": "BIOM5350-pipeline"})
    with urllib.request.urlopen(req, timeout=120) as resp, open(tmp, "wb") as out:
        shutil.copyfileobj(resp, out)
    with open(tmp, "rb") as fh:
        is_gz = fh.read(2) == b"\x1f\x8b"
    if is_gz:
        with gzip.open(tmp, "rb") as src, open(dest, "wb") as out:
            shutil.copyfileobj(src, out)
        tmp.unlink()
    else:
        tmp.replace(dest)


def fetch_any(urls, dest: Path) -> str:
    """
    Save the first URL that works to dest, byte for byte (no decompression),
    unless dest already exists. Returns the URL used (or 'already present').
    Shared by the later steps that download expression / annotation files.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return "already present"
    errors = []
    for url in urls:
        tmp = dest.with_suffix(dest.suffix + ".part")
        try:
            print(f"  downloading {dest.name} <- {url}")
            req = urllib.request.Request(url, headers={"User-Agent": "BIOM5350-pipeline"})
            with urllib.request.urlopen(req, timeout=300) as resp, open(tmp, "wb") as out:
                shutil.copyfileobj(resp, out)
            tmp.replace(dest)
            return url
        except Exception as exc:
            errors.append(f"{url}: {exc}")
            if tmp.exists():
                tmp.unlink()
    raise RuntimeError(f"Could not download {dest.name}. Tried:\n  " + "\n  ".join(errors)
                       + f"\nDownload it manually to {dest} and re-run.")


def download_all(raw_dir: Path = config.RAW_DIR) -> pd.DataFrame:
    raw_dir.mkdir(parents=True, exist_ok=True)
    records = []
    for mark, by_day in config.SAMPLES.items():
        for day, (gsm, fname) in by_day.items():
            dest = raw_dir / fname
            gz_copy = raw_dir / (fname + ".gz")
            source = "already present"

            # A manually supplied .bed.gz is accepted and unpacked.
            if not dest.exists() and gz_copy.exists():
                with gzip.open(gz_copy, "rb") as src, open(dest, "wb") as out:
                    shutil.copyfileobj(src, out)
                source = "local .gz"

            if not dest.exists():
                errors = []
                for template in config.DOWNLOAD_URLS:
                    url = template.format(gsm=gsm, fname=fname)
                    try:
                        print(f"  downloading {fname} <- {url}")
                        _fetch(url, dest)
                        source = url
                        break
                    except Exception as exc:  # try the next mirror
                        errors.append(f"{url}: {exc}")
                        if dest.exists():
                            dest.unlink()
                if not dest.exists():
                    raise RuntimeError(
                        f"Could not download {fname}. Tried:\n  " + "\n  ".join(errors)
                        + f"\nDownload it manually into {raw_dir} and re-run."
                    )

            n_peaks = _looks_like_bed(dest)
            records.append(dict(mark=mark, day=day, gsm=gsm, file=fname,
                                source=source, bytes=dest.stat().st_size,
                                md5=_md5(dest), n_peaks=n_peaks))
            print(f"  ok  {mark:9s} {day:5s} {gsm}  {n_peaks:>7,} peaks")

    manifest = pd.DataFrame(records)
    config.TABLE_DIR.mkdir(parents=True, exist_ok=True)
    manifest.to_csv(config.TABLE_DIR / "step01_download_manifest.tsv", sep="\t", index=False)
    return manifest


if __name__ == "__main__":
    download_all()
