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
    args = parser.parse_args()

    regions = read_regions(args.regions)
    rows = {}
    for efo_id, trait in selected_traits():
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
                                    "mapped_genes": ",".join(assoc.get("mapped_genes", [])),
                                }
    columns = ["region", "locus", "chrom", "pos", "rsid", "effect_allele", "category", "trait",
               "reported_trait", "p_value", "pubmed_id", "accession_id", "mapped_genes"]
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for row in sorted(rows.values(), key=lambda r: (r["region"], r["pos"], r["trait"])):
            writer.writerow(row)


if __name__ == "__main__":
    main()
