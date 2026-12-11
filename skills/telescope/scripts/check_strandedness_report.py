#!/usr/bin/env python3
"""Report the strandedness calls in qc/strandedness.tsv, to the screen or a file.

    python check_strandedness_report.py --config cfg                      # summary
    python check_strandedness_report.py --config cfg --out qc/strandedness_report.txt
    python check_strandedness_report.py --config cfg --list               # one line per sample
    python check_strandedness_report.py --config cfg --list --strand None,UNCLEAR
    python check_strandedness_report.py --config cfg --list --format tsv --out rf_samples.tsv --strand RF
    python check_strandedness_report.py --config cfg --manifests          # modes per manifest

The summary is the one check_strandedness.py prints after a run: calls per
Telescope --stranded_mode, the UNCLEAR samples, calls by sequencing center
(BAM @RG CN), overrides in effect, failed checks. --list adds a per-sample
table with the effective mode (an override wins over the measured call) and
its source; --strand filters it. --manifests shows each manifest's mode
composition and flags manifests that mix modes -- those cannot be selected by
`submit.py --strand` (make_manifests.py keeps modes apart; mixed ones predate that).

Reads only; never runs a check. Python 3.6 compatible.
"""

import argparse
import os
import signal
import sys
from collections import Counter

signal.signal(signal.SIGPIPE, signal.SIG_DFL)      # `| head` must not print a traceback

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import (add_config_arg, load_config, strand_table_path, overrides_path,  # noqa: E402
                     load_strand_table, load_overrides, effective_calls, existing_manifest_ids,
                     manifest_modes, parse_modes)

LIST_COLS = ("sample", "mode", "source", "call", "frac_rf", "frac_fr", "n_reads", "centers", "note")


def write_summary(cfg, rows, out):
    """The summary check_strandedness.py prints. rows = {sample: table row}.
    -> number of failed checks."""
    ok = [r for r in rows.values() if r["status"] == "OK"]
    bad = [r for r in rows.values() if r["status"] != "OK"]
    out.write(f"called : {len(ok)}\n")
    for mode, n in sorted(Counter(r["telescope_mode"] for r in ok).items()):
        out.write(f"  telescope --stranded_mode {mode:<5} {n}\n")
    unclear = [r for r in ok if r["stranded_mode"] == "UNCLEAR"]
    if unclear:
        out.write(f"\nUNCLEAR ({len(unclear)}; will run as None unless overridden in "
                  f"{os.path.relpath(overrides_path(cfg), cfg['project'])}):\n")
        for r in unclear[:20]:
            out.write(f"  {r['sample']}  RF {r['frac_rf']}  FR {r['frac_fr']}  {r['note']}\n")
        if len(unclear) > 20:
            out.write(f"  ... and {len(unclear) - 20} more (--list --strand UNCLEAR shows all)\n")
    by_center = Counter((r["centers"], r["telescope_mode"]) for r in ok if r["centers"])
    if by_center:
        out.write("\nby sequencing center (BAM @RG CN):\n")
        for (c, m), n in sorted(by_center.items()):
            out.write(f"  {c:<24} {m:<5} {n}\n")
    ov = load_overrides(cfg)
    if ov:
        out.write(f"\noverrides in effect: {len(ov)}\n")
        for s, m in sorted(ov.items())[:20]:
            was = rows.get(s, {}).get("telescope_mode", "")
            out.write(f"  {s}  -> {m}" + (f"  (measured {was})" if was else "") + "\n")
        if len(ov) > 20:
            out.write(f"  ... and {len(ov) - 20} more\n")
    if bad:
        out.write(f"\nFAILED ({len(bad)}):\n")
        for r in bad[:20]:
            out.write(f"  {r['sample']}: {r['detail']}\n")
        if len(bad) > 20:
            out.write(f"  ... and {len(bad) - 20} more\n")
    return len(bad)


def select(calls, modes):
    """Samples whose effective mode, or whose measured call for UNCLEAR, is in modes."""
    if not modes:
        return calls
    want = set(modes)
    return {s: c for s, c in calls.items()
            if c["mode"] in want or ("UNCLEAR" in want and c["call"] == "UNCLEAR")}


def write_list(calls, out, fmt):
    rows = []
    for s in sorted(calls):
        c = calls[s]
        r = c["row"]
        rows.append((s, c["mode"] or "-", c["source"], c["call"] or "-",
                     r.get("frac_rf", ""), r.get("frac_fr", ""), r.get("n_reads", ""),
                     r.get("centers", ""), r.get("note", "") or r.get("detail", "")))
    if fmt == "tsv":
        out.write("\t".join(LIST_COLS) + "\n")
        for r in rows:
            out.write("\t".join(str(x) for x in r) + "\n")
        return
    widths = [max(len(str(x)) for x in col) for col in zip(LIST_COLS, *rows)] if rows else [len(c) for c in LIST_COLS]
    widths = [min(w, 40) for w in widths]
    line = "  ".join(f"{c:<{w}}" for c, w in zip(LIST_COLS, widths))
    out.write(line.rstrip() + "\n")
    for r in rows:
        out.write("  ".join(f"{str(x)[:w]:<{w}}" for x, w in zip(r, widths)).rstrip() + "\n")
    out.write(f"\n{len(rows)} sample(s)\n")


def write_manifests(cfg, modes, out, fmt):
    ids = existing_manifest_ids(cfg)
    if not ids:
        out.write("no manifests yet (make_manifests.py has not run)\n")
        return
    rows, mixed, matched = [], 0, 0
    want = set(modes) if modes else None
    for i in ids:
        mm = manifest_modes(cfg, i, step=1)
        comp = Counter(m or "?" for m in mm.values())
        kinds = set(comp)
        is_mixed = len(kinds) > 1
        mixed += is_mixed
        sel = want is not None and kinds <= want
        matched += sel
        if want is not None and not sel and not is_mixed and not (kinds & want):
            continue                      # --strand given: show matches and mixed ones only
        rows.append((i, len(mm), ",".join(f"{m}:{n}" for m, n in sorted(comp.items())),
                     "MIXED" if is_mixed else (next(iter(kinds)) if kinds else "-"),
                     "yes" if sel else ("" if want is None else "no")))
    cols = ("manifest", "samples", "modes", "kind") + (("selected",) if want is not None else ())
    if fmt == "tsv":
        out.write("\t".join(cols) + "\n")
        for r in rows:
            out.write("\t".join(str(x) for x in r[:len(cols)]) + "\n")
    else:
        out.write("  ".join(f"{c:<10}" for c in cols).rstrip() + "\n")
        for r in rows:
            out.write("  ".join(f"{str(x):<10}" for x in r[:len(cols)]).rstrip() + "\n")
    out.write(f"\n{len(ids)} manifest(s), {mixed} mixed")
    if want is not None:
        out.write(f", {matched} selectable with --strand {','.join(modes)}")
    out.write("\n")
    if mixed:
        out.write("mixed manifests cannot be picked by submit.py --strand "
                  "(make_manifests.py now keeps modes apart; these predate that)\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    add_config_arg(ap)
    ap.add_argument("--out", default="-", help="write here instead of stdout ('-')")
    ap.add_argument("--format", choices=["text", "tsv"], default="text",
                    help="--list/--manifests as aligned text (default) or TSV")
    ap.add_argument("--list", action="store_true", help="one line per sample with its effective mode")
    ap.add_argument("--manifests", action="store_true", help="mode composition of each manifest")
    ap.add_argument("--strand", help="only samples/manifests with these modes, e.g. RF or None,UNCLEAR")
    ap.add_argument("--no-summary", action="store_true", help="omit the summary block")
    args = ap.parse_args()

    cfg = load_config(args.config)
    table = load_strand_table(strand_table_path(cfg))
    if not table and not load_overrides(cfg):
        sys.exit(f"nothing to report: {strand_table_path(cfg)} does not exist\n"
                 f"  run check_strandedness.py first")
    modes = parse_modes(args.strand) if args.strand else None
    if args.format == "tsv" and not (args.list or args.manifests):
        args.list = True                  # a TSV of the summary makes no sense; give the table

    out = sys.stdout if args.out == "-" else open(args.out, "w")
    try:
        if not args.no_summary and not (args.format == "tsv"):
            out.write(f"strandedness report  ({strand_table_path(cfg)})\n\n")
            write_summary(cfg, table, out)
        if args.list:
            if not args.no_summary and args.format != "tsv":
                out.write(f"\nsamples{' with --strand ' + ','.join(modes) if modes else ''}:\n")
            write_list(select(effective_calls(cfg), modes), out, args.format)
        if args.manifests:
            if args.format != "tsv":
                out.write("\nmanifests:\n")
            write_manifests(cfg, modes, out, args.format)
    finally:
        if out is not sys.stdout:
            out.close()
            print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
