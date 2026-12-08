#!/usr/bin/env python3
"""verify_md5.py -- rebuild of the checksum verifier referenced by
Supplementary_Methods_BLAST.md. NOT the original (not found on disk).

Usage:
  verify_md5.py <manifest.tsv>      # each line: <md5>  <path>
  verify_md5.py --emit <files...>   # print a manifest for the given files

Exit status 1 if any checksum mismatches or a file is missing.
"""
import hashlib
import sys


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    if sys.argv[1] == "--emit":
        for p in sys.argv[2:]:
            print("%s  %s" % (md5(p), p))
        return
    bad = 0
    total = 0
    for line in open(sys.argv[1]):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        want, path = parts[0], parts[-1]
        total += 1
        try:
            got = md5(path)
        except OSError as e:
            print("MISSING  %s  (%s)" % (path, e))
            bad += 1
            continue
        if got == want:
            print("OK       %s" % path)
        else:
            print("MISMATCH %s  expected %s got %s" % (path, want, got))
            bad += 1
    print("--\n%d/%d ok, %d problem(s)" % (total - bad, total, bad))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
