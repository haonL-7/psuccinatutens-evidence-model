#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Round-trip proof that assumptions.tsv is an INPUT, not an output.

Run 1: nominal register (q_transfer = 0.28 as shipped)
Run 2: q_transfer edited to 0.38 in assumptions.tsv, model.py re-run unchanged
Run 3: q_transfer restored to 0.28, model.py re-run unchanged

Run 2 must change the results; run 3 must reproduce run 1 exactly.  The script
edits exactly one field, restores it, and verifies the restored file is
byte-identical to the original.
"""
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ASSUM = ROOT / "assumptions.tsv"
MAN = ROOT / "results" / "run_manifest.json"
BACKUP = ROOT / "_assumptions_backup.tsv"


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def set_q(value):
    lines = ASSUM.split("\t") if False else None
    with open(ASSUM, encoding="utf-8", newline="") as fh:
        text = fh.read().splitlines()
    n = 0
    for i, ln in enumerate(text):
        f = ln.split("\t")
        if f[0] == "q_transfer":
            f[2] = value
            text[i] = "\t".join(f)
            n += 1
    assert n == 1, "expected exactly one q_transfer row, found %d" % n
    with open(ASSUM, "w", encoding="utf-8", newline="") as fh:
        fh.write("\n".join(text) + "\n")


def run(label):
    r = subprocess.run([sys.executable, str(ROOT / "model.py")], capture_output=True, text=True)
    if r.returncode != 0:
        print(r.stdout[-3000:], r.stderr[-3000:])
        raise SystemExit("model.py failed on %s" % label)
    m = json.loads(MAN.read_text(encoding="utf-8"))
    m["_label"] = label
    m["_stdout"] = r.stdout.strip()
    m["_assumptions_sha"] = sha(ASSUM)
    return m


def main():
    shutil.copy2(ASSUM, BACKUP)
    h0 = sha(ASSUM)
    try:
        r1 = run("run1 nominal q=0.28")
        set_q("0.38")
        r2 = run("run2 q=0.38")
        set_q("0.28")
        r3 = run("run3 restored q=0.28")
    finally:
        shutil.copy2(BACKUP, ASSUM)
        BACKUP.unlink()
    h1 = sha(ASSUM)

    def strip(m):
        return {k: v for k, v in m.items() if not k.startswith("_")}

    d13 = {k: (strip(r1).get(k), strip(r3).get(k)) for k in strip(r1)
           if strip(r1).get(k) != strip(r3).get(k)}
    same13 = not d13
    print("DIFF run1 vs run3:", json.dumps(d13, indent=2)[:2000])
    diff12 = strip(r1) != strip(r2)
    rows = []
    for m in (r1, r3, r2):
        rows.append([m["_label"], m["q_transfer"], m["order"],
                     ";".join("%s:%.10g" % (d, m["totals"][d]) for d in m["order"]),
                     ";".join("%s:%.10g" % (c, m["claim_posteriors"][c]) for c in sorted(m["claim_posteriors"])),
                     m["results_hash"], "baseline" if m is r1 else ("identical to baseline" if m is r3 else "changed")])
    with open(ROOT / "results" / "roundtrip.tsv", "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(["run", "q_transfer_in_assumptions_tsv", "ordering_by_EIG",
                            "EIG_total_weighted", "claim_posteriors", "results_hash", "verdict"]) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    summary = dict(
        assumptions_sha_before=h0, assumptions_sha_after=h1, restored_byte_identical=(h0 == h1),
        run1_vs_run2_differ=diff12, run1_vs_run3_identical=same13,
        run1_hash=r1["results_hash"], run2_hash=r2["results_hash"], run3_hash=r3["results_hash"],
        q_values=[r1["q_transfer"], r2["q_transfer"], r3["q_transfer"]],
        order=[r1["order"], r2["order"], r3["order"]],
        totals=[r1["totals"], r2["totals"], r3["totals"]],
        claims=[r1["claim_posteriors"], r2["claim_posteriors"], r3["claim_posteriors"]],
    )
    (ROOT / "results" / "roundtrip.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k not in ("totals", "claims")}, indent=2))
    if not (same13 and diff12 and h0 == h1):
        raise SystemExit("ROUND TRIP FAILED")
    print("round trip verified")


if __name__ == "__main__":
    main()
