"""Generate the self-contained Proof of Annoyance map from the reference windows."""

import argparse
import csv
import json
from pathlib import Path

from prime_polarity.harmonics import cosine_profile, rational_polarity

HERE = Path(__file__).resolve().parent


def read_rows(stem):
    with (HERE / (stem + ".csv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def render():
    """Embed the score measurements and exact fractions without a runtime data fetch."""
    datasets = {
        "SUMMARY": read_rows("irrational_summary"),
        "WINDOWS": read_rows("irrational_windows"),
        "QVALUES": [
            [str(rational_polarity(q)), str(cosine_profile(q)), str(cosine_profile(q, 2))]
            for q in range(1, 1025)
        ],
    }
    doc = (HERE / "map.template").read_text(encoding="utf-8")
    for key, values in datasets.items():
        marker = "@@" + key + "@@"
        if doc.count(marker) != 1:
            raise ValueError(f"Expected a single {marker} in map.template")
        payload = json.dumps(values, ensure_ascii=False, separators=(",", ":"))
        doc = doc.replace(marker, payload.replace("<", r"\u003c"))
    return doc


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Verify without rewriting")
    args = parser.parse_args()
    page = HERE / "index.html"
    html = render()
    if args.check:
        if page.read_text(encoding="utf-8") != html:
            raise SystemExit("Map differs from the checked data or template. Run build_map.py.")
    else:
        page.write_text(html, encoding="utf-8")


if __name__ == "__main__":
    main()
