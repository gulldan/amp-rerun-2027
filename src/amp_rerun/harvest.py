"""Discovery and retrieval of public AMP Challenge 2027 submissions.

Submissions are not redistributed here. Only a manifest of repository names and
commit SHAs is stored, and the sequence files are fetched from GitHub on demand,
so every run is pinned to the exact commit that was analysed.
"""
from __future__ import annotations

import os
import pathlib
import re
import json
from concurrent.futures import ThreadPoolExecutor

import requests

API = "https://api.github.com"
SEARCH_QUERY = '"AMP Challenge 2027" in:name,description,readme'
LIBRARY_RE = re.compile(r"librar", re.I)
FASTA_SUFFIXES = (".fasta", ".fa", ".fas", ".faa")


def _headers(raw: bool = False) -> dict[str, str]:
    accept = "application/vnd.github.raw" if raw else "application/vnd.github+json"
    head = {"Accept": accept}
    token = os.environ.get("GITHUB_TOKEN")
    if token:
        head["Authorization"] = f"Bearer {token}"
    return head


def search_submissions(query: str = SEARCH_QUERY) -> list[str]:
    """Full names of repositories that mention the challenge."""
    names: list[str] = []
    for page in (1, 2):
        resp = requests.get(f"{API}/search/repositories", headers=_headers(),
                            params={"q": query, "per_page": 100, "page": page}, timeout=30)
        resp.raise_for_status()
        items = resp.json().get("items", [])
        names += [i["full_name"] for i in items]
        if len(items) < 100:
            break
    return sorted(set(names))


def inspect(full_name: str) -> dict | None:
    """Return repository metadata plus the FASTA files it ships, or None on error."""
    try:
        meta = requests.get(f"{API}/repos/{full_name}", headers=_headers(), timeout=30).json()
        branch = meta["default_branch"]
        tree = requests.get(f"{API}/repos/{full_name}/git/trees/{branch}", headers=_headers(),
                            params={"recursive": 1}, timeout=30).json()
    except Exception:
        return None
    blobs = [(x["path"], x.get("size", 0)) for x in tree.get("tree", []) if x["type"] == "blob"]
    paths = [p for p, _ in blobs]
    return {
        "repo": full_name,
        "license": (meta.get("license") or {}).get("spdx_id"),
        "branch": branch,
        "has_generate": any(p.endswith("generate.py") for p in paths),
        "has_uv_lock": any(p.endswith("uv.lock") for p in paths),
        "fasta": [(p, s) for p, s in blobs if p.lower().endswith(FASTA_SUFFIXES)],
    }


def select_pair(entry: dict) -> tuple[str, str] | None:
    """Pick the library and top FASTA a repository ships, if it ships both."""
    lib = [(p, s) for p, s in entry["fasta"] if LIBRARY_RE.search(p)]
    top = [(p, s) for p, s in entry["fasta"] if "top" in p.split("/")[-1].lower()]
    if not (lib and top):
        return None
    return max(lib, key=lambda z: z[1])[0], max(top, key=lambda z: z[1])[0]


def build_manifest(out_path: str | pathlib.Path = "data/manifest.json",
                   workers: int = 8) -> list[dict]:
    """Discover submissions that ship both files and pin each to a commit."""
    names = search_submissions()
    with ThreadPoolExecutor(workers) as pool:
        entries = [e for e in pool.map(inspect, names) if e]
    manifest = []
    for e in entries:
        if not (e["has_generate"] and e["has_uv_lock"]):
            continue
        pair = select_pair(e)
        if pair is None:
            continue
        sha = requests.get(f"{API}/repos/{e['repo']}/commits/{e['branch']}",
                           headers=_headers(), timeout=30).json()["sha"]
        manifest.append({"repo": e["repo"], "license": e["license"], "commit": sha,
                         "library_path": pair[0], "top_path": pair[1]})
    out = pathlib.Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(manifest, indent=1))
    return manifest


def fetch_pair(record: dict, cache_dir: str | pathlib.Path = "data/raw") -> dict:
    """Download one submission's library and top FASTA at its pinned commit."""
    cache = pathlib.Path(cache_dir)
    cache.mkdir(parents=True, exist_ok=True)
    slug = record["repo"].replace("/", "__")
    files = {}
    for kind in ("library", "top"):
        dest = cache / f"{slug}.{kind}.fasta"
        if not dest.exists():
            resp = requests.get(f"{API}/repos/{record['repo']}/contents/{record[kind + '_path']}",
                                headers=_headers(raw=True),
                                params={"ref": record["commit"]}, timeout=180)
            resp.raise_for_status()
            dest.write_bytes(resp.content)
        files[kind] = str(dest)
    return files
