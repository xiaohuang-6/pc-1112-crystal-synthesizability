#!/usr/bin/env python3
"""Tamper tests ensuring verify.py catches data, analytic, and summary corruptions."""
import copy
import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW_SRC = os.path.join(ROOT, "submission", "raw_metrics.json.gz")
SUM_SRC = os.path.join(ROOT, "submission", "summary.json")
VERIFY = os.path.join(ROOT, "verify.py")


def load_pair():
    with gzip.open(RAW_SRC, "rb") as gf:
        raw = json.loads(gf.read().decode("utf-8"))
    with open(SUM_SRC, "r") as sf:
        summ = json.load(sf)
    return raw, summ


def run_verify(raw_obj, sum_obj, tmpdir):
    rp = os.path.join(tmpdir, "raw.json.gz")
    sp = os.path.join(tmpdir, "summary.json")
    with gzip.open(rp, "wb", compresslevel=1) as gf:
        gf.write(json.dumps(raw_obj, separators=(",", ":")).encode("utf-8"))
    with open(sp, "w") as sf:
        json.dump(sum_obj, sf)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    p = subprocess.run([sys.executable, VERIFY, rp, sp], stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    return p.returncode, p.stdout.decode("utf-8", errors="replace")


def main():
    base_raw, base_sum = load_pair()
    cases = []

    def make(name, fn):
        cases.append((name, fn))

    make("corrupt_log_jss_adapt", lambda r, s: r["candidates"][0].__setitem__(11, r["candidates"][0][11] + 0.5))
    make("corrupt_regime_flag", lambda r, s: r["candidates"][next(i for i, c in enumerate(r["candidates"]) if c[19] == 1)].__setitem__(19, 0))
    make("corrupt_summary_lowest_eq_fastest", lambda r, s: s["archive_audit"].__setitem__("lowest_eq_fastest_orig", 91))
    make("corrupt_persistence_count", lambda r, s: s["persistence_window"].__setitem__("metastable_isolated_above_0p05", 4964))
    make("corrupt_kramers_entry", lambda r, s: s["analytic_checks"]["kramers_convergence"][-1].__setitem__("log_jss", -422.37))
    make("inject_nan_in_I_to", lambda r, s: r["candidates"][123].__setitem__(16, float("nan")))
    make("drop_one_candidate_row", lambda r, s: r["candidates"].pop())
    make("swap_dg_two_candidates", lambda r, s: (
        r["candidates"][0].__setitem__(6, r["candidates"][1][6]),
        r["candidates"][1].__setitem__(6, base_raw["candidates"][0][6]),
    ))

    caught = 0
    for name, fn in cases:
        r = copy.deepcopy(base_raw)
        s = copy.deepcopy(base_sum)
        fn(r, s)
        tmpdir = tempfile.mkdtemp(prefix="pc1112_tamper_")
        try:
            rc, out = run_verify(r, s, tmpdir)
            ok = (rc != 0 and '"status": "FAIL"' in out)
            if ok:
                caught += 1
            print("{0} | {1} | rc={2}".format("CAUGHT" if ok else "MISSED", name, rc))
        finally:
            shutil.rmtree(tmpdir, ignore_errors=True)

    print("TAMPER_SUMMARY: {0}/{1} caught".format(caught, len(cases)))
    sys.exit(0 if caught == len(cases) else 1)


if __name__ == "__main__":
    main()
