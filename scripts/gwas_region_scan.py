#!/usr/bin/env python3
"""Collect GWAS Catalog associations for diet, coffee, alcohol, sleep and taste traits that fall
inside the loci of a regions CSV (GRCh38), and write them as one table.

Uses the GWAS Catalog REST API v2 (https://www.ebi.ac.uk/gwas/rest/api/v2). The API has no
positional filter, so every selected trait is fetched and filtered locally.
"""

import argparse
import csv
import json
import re
import time
import urllib.parse
import urllib.request

API = "https://www.ebi.ac.uk/gwas/rest/api/v2"
TRAIT_PATTERN = re.compile(
    r"vegetable|fruit|diet|food|coffee|caffeine|tea\b|alcohol|sleep|chronotype|insomnia|bitter|taste|"
    r"lactose|milk|fish|sugar|vitamin|beverage|cheese|bread|meat", re.I)
TRAIT_EXCLUDE = re.compile(
    r"^(amount of|OBA_2)|dehydrogenase|sulfotransferase|lipase|ADP-sugar|galactose-3|protein [CS]|"
    r"D-binding|receptor|crosslinked|arsonic|Taurocholic|vanillic|epichlorohydrin|REM sleep behavior|apnea",
    re.I)
CATEGORIES = [
    ("Coffee and caffeine", re.compile(r"coffee|caffeine|tea consumption|cups of", re.I)),
    ("Alcohol", re.compile(r"alcohol|addictive", re.I)),
    ("Sleep and chronotype", re.compile(r"sleep|insomnia|chronotype|circadian", re.I)),
    ("Taste and food liking", re.compile(r"taste|bitter|sweet|sugar|beverage|fat liking", re.I)),
    ("Vitamins", re.compile(r"vitamin", re.I)),
    ("Diet and intake", re.compile(r"diet|dietary|fish|food|milk|lactose", re.I)),
]


def get_json(url, retries=3):
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=90) as response:
                return json.load(response)
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))


def pages(url_base, params, page_size=500, max_pages=60):
    page = 0
    while page < max_pages:
        data = get_json(f"{url_base}?{urllib.parse.urlencode({**params, 'size': page_size, 'page': page})}")
        yield from data.get("_embedded", {})
        yield data
        page += 1
        if page >= data["page"]["totalPages"]:
            return
        time.sleep(0.07)


def direction(assoc):
    """+1 / -1 when the catalog states that the effect allele raises / lowers the trait, else empty."""
    beta = (assoc.get("beta") or "").lower()
    if "increase" in beta:
        return "1"
    if "decrease" in beta:
        return "-1"
    odds = assoc.get("or_per_copy_num")
    try:
        return "1" if float(odds) > 1 else "-1" if float(odds) < 1 else ""
    except (TypeError, ValueError):
        return ""


OLS = "https://www.ebi.ac.uk/ols4/api/ontologies/efo/terms"
_descriptions = {}


def describe(efo_id):
    """Ontology definition of a trait (EFO), cached; empty string when none is published."""
    if efo_id not in _descriptions:
        try:
            data = get_json(f"{OLS}?{urllib.parse.urlencode({'short_form': efo_id})}")
            terms = data.get("_embedded", {}).get("terms", [])
            text = terms[0].get("description") if terms else None
            _descriptions[efo_id] = (text[0] if isinstance(text, list) and text else text or "")
        except Exception:
            _descriptions[efo_id] = ""
    return _descriptions[efo_id]


def category(trait):
    for name, pattern in CATEGORIES:
        if pattern.search(trait):
            return name
    return "Other"


def read_regions(path):
    with open(path, newline="") as handle:
        return [dict(row, start=int(row["start"]), end=int(row["end"])) for row in csv.DictReader(handle)]


def selected_traits():
    traits = []
    for data in pages(f"{API}/efo-traits", {}):
        if isinstance(data, dict) and "page" in data:
            traits += [(t["efo_id"], t["efo_trait"]) for t in data.get("_embedded", {}).get("efo_traits", [])]
    return [(i, t) for i, t in traits
            if TRAIT_PATTERN.search(t) and not TRAIT_EXCLUDE.search(t) and not TRAIT_EXCLUDE.search(i)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regions", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--only-traits-from", help="existing output TSV; re-query only the traits it contains")
    args = parser.parse_args()

    regions = read_regions(args.regions)
    rows = {}
    known = None
    if args.only_traits_from:
        with open(args.only_traits_from, newline="") as handle:
            known = {row["trait"] for row in csv.DictReader(handle, delimiter="\t")}
    for efo_id, trait in selected_traits():
        if known is not None and trait not in known:
            continue
        for data in pages(f"{API}/associations", {"efo_id": efo_id, "show_child_traits": "false"}):
            if not (isinstance(data, dict) and "page" in data):
                continue
            for assoc in data.get("_embedded", {}).get("associations", []):
                for location in assoc.get("locations", []):
                    chrom, _, pos = location.partition(":")
                    if not pos.isdigit():
                        continue
                    for region in regions:
                        if f"chr{chrom}" == region["chr"] and region["start"] <= int(pos) <= region["end"]:
                            for allele in assoc.get("snp_allele", [{}]):
                                key = (region["id"], int(pos), allele.get("rs_id"), efo_id,
                                       assoc.get("pubmed_id"), assoc.get("accession_id"))
                                rows[key] = {
                                    "region": region["id"], "locus": region.get("locus", ""), "chrom": region["chr"],
                                    "pos": int(pos), "rsid": allele.get("rs_id", ""),
                                    "effect_allele": allele.get("effect_allele", ""),
                                    "category": category(trait), "trait": trait,
                                    "reported_trait": "; ".join(assoc.get("reported_trait", [])),
                                    "p_value": assoc.get("p_value", ""), "pubmed_id": assoc.get("pubmed_id", ""),
                                    "accession_id": assoc.get("accession_id", ""),
                                    "direction": direction(assoc), "description": describe(efo_id),
                                    "mapped_genes": ",".join(assoc.get("mapped_genes", [])),
                                }
    columns = ["region", "locus", "chrom", "pos", "rsid", "effect_allele", "category", "trait",
               "reported_trait", "p_value", "pubmed_id", "accession_id", "direction", "description", "mapped_genes"]
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for row in sorted(rows.values(), key=lambda r: (r["region"], r["pos"], r["trait"])):
            writer.writerow(row)


if __name__ == "__main__":
    main()
