"""Parallel resumable download of one URL, md5-checked. Usage: python dl_url.py <url> <out_path> <md5>"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import download_gwascat as d
url, path, md5 = sys.argv[1:4]
out_dir = os.path.dirname(path)
d.download_gz(url, path, out_dir, os.path.basename(path))
act = d.md5_of(path)
print("md5", "OK" if act == md5 else f"MISMATCH expected={md5} actual={act}")
