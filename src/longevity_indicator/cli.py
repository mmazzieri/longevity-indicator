"""Command line: longevity-indicator <input.json> [-o report.txt] [--draws N]."""
from __future__ import annotations

import argparse
import json
import sys

from .report import build_report
from .validation import InputError, parse_person


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(prog="longevity-indicator", description=__doc__)
    parser.add_argument("input", help="JSON file (see examples/synthetic_person.json)")
    parser.add_argument("-o", "--output", help="write the report to this file")
    parser.add_argument("--draws", type=int, default=2000, help="Monte Carlo draws (default 2000)")
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args(argv)
    with open(args.input, encoding="utf-8") as fh:
        data = json.load(fh)
    try:
        person = parse_person(data)
    except InputError as exc:
        print(exc, file=sys.stderr)
        return 2
    scenarios = [(s["name"], s["strategy"]) for s in data.get("scenarios", [])]
    try:
        text = build_report(person, scenarios, n_draws=args.draws, seed=args.seed)
    except ValueError as exc:
        print(f"input rejected: {exc}", file=sys.stderr)
        return 2
    if args.output:
        with open(args.output, "w", encoding="utf-8") as fh:
            fh.write(text)
    print(text, end="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
