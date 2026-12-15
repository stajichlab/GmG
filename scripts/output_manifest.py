#!/usr/bin/env python3
"""Write or check a manifest (path, size, SHA-256) of output files, for validation outputs that stay on the HPCC.

usage:
  output_manifest.py [--root DIR] [--binary GMG] [--index INDEX] [--list FILE] PATH ... > manifest.tsv
  output_manifest.py --check manifest.tsv [--root DIR]

Each PATH is a file or a folder (folders are walked, files sorted). --list FILE adds one path per line (blank lines and
lines starting with # skipped). Paths in the manifest are relative to --root (default: the current folder) when they are
under it, else absolute. The manifest is a TSV with the columns path, size, sha256, preceded by `# key: value` lines that
name the binary and index the outputs were made with (`# binary:`, `# binary_sha256:`, `# index:`, `# index_sha256:`) when
given, so a committed report can name the manifest of the per-genome outputs it was made from.

--check re-hashes every listed file and prints one line per mismatch or missing file; exit 1 if any, else 0.
"""
import argparse
import hashlib
import os
import sys


def sha256(path, bufsize=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(bufsize)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def expand(paths):
    """Files named by paths, folders walked in sorted order; duplicates dropped, order kept."""
    seen, out = set(), []
    for p in paths:
        if os.path.isdir(p):
            found = []
            for d, dirs, files in os.walk(p):
                dirs.sort()
                found.extend(os.path.join(d, f) for f in sorted(files))
        elif os.path.isfile(p):
            found = [p]
        else:
            raise FileNotFoundError(f"no such file or folder: {p}")
        for f in found:
            a = os.path.abspath(f)
            if a not in seen:
                seen.add(a)
                out.append(a)
    return out


def rel(path, root):
    r = os.path.relpath(path, root)
    return path if r.startswith("..") else r


def write(files, root, out, binary=None, index=None):
    for key, val in (("binary", binary), ("index", index)):
        if val:
            out.write(f"# {key}: {os.path.abspath(val)}\n")
            out.write(f"# {key}_sha256: {sha256(val)}\n")
    out.write("path\tsize\tsha256\n")
    for f in files:
        out.write(f"{rel(f, root)}\t{os.path.getsize(f)}\t{sha256(f)}\n")


def check(manifest, root, out):
    bad = 0
    with open(manifest) as fh:
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip() and not ln.startswith("#")]
    if not rows or rows[0] != ["path", "size", "sha256"]:
        raise ValueError(f"{manifest}: no 'path size sha256' header")
    for path, size, digest in rows[1:]:
        full = path if os.path.isabs(path) else os.path.join(root, path)
        if not os.path.isfile(full):
            out.write(f"missing\t{path}\n")
            bad += 1
        elif str(os.path.getsize(full)) != size or sha256(full) != digest:
            out.write(f"changed\t{path}\n")
            bad += 1
    return bad


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="*")
    ap.add_argument("--root", default=".")
    ap.add_argument("--list")
    ap.add_argument("--binary")
    ap.add_argument("--index")
    ap.add_argument("--check", metavar="MANIFEST")
    a = ap.parse_args(argv)
    root = os.path.abspath(a.root)
    try:
        if a.check:
            return 1 if check(a.check, root, sys.stdout) else 0
        paths = list(a.paths)
        if a.list:
            with open(a.list) as fh:
                paths += [ln.strip() for ln in fh if ln.strip() and not ln.startswith("#")]
        if not paths:
            ap.error("no paths given")
        write(expand(paths), root, sys.stdout, a.binary, a.index)
    except (OSError, ValueError) as exc:
        print(exc, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
