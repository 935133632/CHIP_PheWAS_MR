"""Parallel, resumable download of harmonised GWAS Catalog summary statistics.

Usage: python download_gwascat.py <out_dir> <accession> [<accession> ...]
Each accession is fetched in order: .h.tsv.gz (ranged chunks, N workers), .tbi, -meta.yaml,
then the gz is checked against data_file_md5sum from the meta file.
"""
import hashlib
import os
import re
import sys
import threading
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

BASE = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90165001-GCST90166000"
CHUNK = 32 * 1024 * 1024
WORKERS = 8
RETRIES = 8

lock = threading.Lock()


def log(out_dir, msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(os.path.join(out_dir, "download_log.txt"), "a", encoding="utf-8") as fh:
        fh.write(line + "\n")


def open_url(url, headers=None, method="GET", timeout=90):
    req = urllib.request.Request(url, headers=headers or {}, method=method)
    return urllib.request.urlopen(req, timeout=timeout)


def remote_size(url):
    with open_url(url, method="HEAD") as r:
        return int(r.headers["Content-Length"])


def fetch_small(url, path):
    if os.path.exists(path):
        return
    with open_url(url) as r, open(path + ".part", "wb") as fh:
        fh.write(r.read())
    os.replace(path + ".part", path)


def fetch_chunk(url, path, idx, size, state_path):
    start = idx * CHUNK
    end = min(start + CHUNK, size) - 1
    for attempt in range(RETRIES):
        try:
            with open_url(url, headers={"Range": f"bytes={start}-{end}"}) as r:
                data = r.read()
            if len(data) != end - start + 1:
                raise IOError(f"short read {len(data)} != {end - start + 1}")
            with lock:
                with open(path, "r+b") as fh:
                    fh.seek(start)
                    fh.write(data)
                with open(state_path, "a") as sf:
                    sf.write(f"{idx}\n")
            return len(data)
        except Exception:
            time.sleep(2 + attempt * 3)
    raise RuntimeError(f"chunk {idx} failed after {RETRIES} attempts")


def download_gz(url, path, out_dir, label):
    size = remote_size(url)
    n_chunks = (size + CHUNK - 1) // CHUNK
    state_path = path + ".done"
    if not os.path.exists(path) or os.path.getsize(path) != size:
        with open(path, "wb") as fh:
            fh.truncate(size)
        open(state_path, "w").close()
    done = set()
    if os.path.exists(state_path):
        done = {int(x) for x in open(state_path).read().split()}
    todo = [i for i in range(n_chunks) if i not in done]
    log(out_dir, f"{label}: {size / 1e9:.2f} GB, {len(done)}/{n_chunks} chunks already done")
    t0 = time.time()
    got = 0
    with ThreadPoolExecutor(max_workers=WORKERS) as ex:
        futs = [ex.submit(fetch_chunk, url, path, i, size, state_path) for i in todo]
        for k, f in enumerate(futs, 1):
            got += f.result()
            if k % 20 == 0 or k == len(futs):
                rate = got / max(time.time() - t0, 1) / 1e6
                log(out_dir, f"{label}: {len(done) + k}/{n_chunks} chunks, {rate:.2f} MB/s")


def md5_of(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    out_dir = sys.argv[1]
    os.makedirs(out_dir, exist_ok=True)
    for acc in sys.argv[2:]:
        _n = int(acc[4:]); _lo = (_n - 1) // 1000 * 1000 + 1
        folder = f"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{_lo}-GCST{_lo + 999}/{acc}/harmonised"
        fname = f"{acc}.h.tsv.gz"
        try:
            fetch_small(f"{folder}/{fname}-meta.yaml", os.path.join(out_dir, fname + "-meta.yaml"))
            fetch_small(f"{folder}/{fname}.tbi", os.path.join(out_dir, fname + ".tbi"))
            meta = open(os.path.join(out_dir, fname + "-meta.yaml"), encoding="utf-8").read()
            expected = re.search(r"data_file_md5sum:\s*(\w+)", meta).group(1)
            gz = os.path.join(out_dir, fname)
            download_gz(f"{folder}/{fname}", gz, out_dir, acc)
            actual = md5_of(gz)
            status = "OK" if actual == expected else f"MD5_MISMATCH expected={expected} actual={actual}"
            log(out_dir, f"{acc}: {status}")
        except Exception as exc:
            log(out_dir, f"{acc}: FAILED {exc!r}")
    log(out_dir, "ALL DONE")


if __name__ == "__main__":
    main()
