#!/usr/bin/env python3
"""Build a personal trait-tendency report (self-contained HTML/SVG, no scripts) for one sample per super-population."""

import argparse
import csv
import glob
import gzip
import html
import math
import os
import random
import re
import zlib

POPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
POP_NAME = {"AFR": "African", "AMR": "Admixed American", "EAS": "East Asian", "EUR": "European", "SAS": "South Asian"}
CATEGORIES = [
    ("Coffee and caffeine", "Coffee & caffeine", "#257de0"),
    ("Alcohol", "Alcohol", "#f47230"),
    ("Sleep and chronotype", "Sleep & body clock", "#00b894"),
    ("Taste and food liking", "Taste & food choices", "#f2a600"),
    ("Diet and intake", "Diet & eating habits", "#ee7fac"),
]
PER_CATEGORY = 4
# Disease-like or clinical traits are left out of the client page, which is about everyday tendencies only.
EXCLUDED_TRAITS = re.compile(r"disorder|dependence|addict|liver|allergy|hypertension|disease", re.I)
EXPLAINERS = [
    (r"cups of coffee", "how many cups of coffee people say they drink per day"),
    (r"coffee consumption", "how much coffee people say they drink"),
    (r"tea consumption", "how much tea people say they drink"),
    (r"caffeine", "how the body processes caffeine (levels of caffeine breakdown products in blood)"),
    (r"alcohol sensitivity", "flushing and discomfort after drinking alcohol"),
    (r"alcohol", "how much alcohol people say they drink"),
    (r"chronotype", "whether people are naturally morning or evening types"),
    (r"insomnia", "difficulty falling or staying asleep"),
    (r"bitter", "how much people drink bitter beverages (such as coffee, tea or beer)"),
    (r"sugar|sweet", "how often people choose sugary or sweet drinks and foods"),
    (r"taste liking", "how much people like certain foods and tastes"),
    (r"fish", "how much fish people say they eat"),
    (r"juice", "how much fruit juice people say they drink"),
    (r"diet", "general food choices and eating habits"),
]
INK, INK2 = "#0b0b0b", "#52525b"


def read_tsv(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def pick_snps(sites, traits):
    """Strongest reported variant per category that is present in the panel with a usable effect allele."""
    by_pos = {int(s["pos"]): s for s in sites}
    best = {}
    for t in traits:
        site = by_pos.get(int(t["pos"]))
        try:
            pval = float(t["p_value"])
        except ValueError:
            continue
        if EXCLUDED_TRAITS.search(t["trait"]) or EXCLUDED_TRAITS.search(t["reported_trait"]):
            continue
        if not site or t["effect_allele"] not in (site["ref"], site["alt"]):
            continue
        key = (t["category"], t["rsid"])
        if key not in best or pval < best[key][0]:
            best[key] = (pval, t, site)
    chosen = {}
    for category, _, _ in CATEGORIES:
        items = sorted((v for k, v in best.items() if k[0] == category), key=lambda v: v[0])
        chosen[category] = items[:PER_CATEGORY]
    return chosen


def effect_copies(genotype_char, site, effect):
    if genotype_char not in "012":
        return None
    alt_copies = int(genotype_char)
    return alt_copies if effect == site["alt"] else 2 - alt_copies


def carrier_share(site, effect, population):
    alt = float(site[f"af_{population}"])
    freq = alt if effect == site["alt"] else 1 - alt
    return 1 - (1 - freq) ** 2, freq


def clean_trait(text):
    for suffix in (" measurement", " consumption measurement"):
        if text.endswith(suffix) and text != suffix.strip():
            text = text[: -len(" measurement")]
    return text


def explain(trait):
    for pattern, text in EXPLAINERS:
        if re.search(pattern, trait, re.I):
            return text
    return trait.lower()


def strength(pval):
    exponent = -math.log10(max(pval, 1e-300))
    return "very solid" if exponent >= 30 else "solid" if exponent >= 15 else "reliable"


def polar(cx, cy, r, deg):
    a = math.radians(deg)
    return cx + r * math.cos(a), cy + r * math.sin(a)


def wedge(cx, cy, r0, r1, a0, a1):
    x0, y0 = polar(cx, cy, r1, a0)
    x1, y1 = polar(cx, cy, r1, a1)
    x2, y2 = polar(cx, cy, r0, a1)
    x3, y3 = polar(cx, cy, r0, a0)
    return f"M{x0:.1f},{y0:.1f} A{r1},{r1} 0 0 1 {x1:.1f},{y1:.1f} L{x2:.1f},{y2:.1f} A{r0},{r0} 0 0 0 {x3:.1f},{y3:.1f} Z"


def group_ring(rows, color):
    """One glass per variant: filled with bubbles for each copy carried (two copies = full, one = half, none = empty)."""
    r, gap = 64, 36
    width = len(rows) * (2 * r + gap) + gap
    parts = [f"<svg viewBox='0 0 {width} 270' role='img' xmlns='http://www.w3.org/2000/svg'>"]
    for j, row in enumerate(rows):
        cx = gap + r + j * (2 * r + gap)
        cy = 112
        copies = row["copies"] or 0
        uid = f"g{zlib.crc32(((row['rsid'] or '') + str(j) + row['gene']).encode())}"
        parts.append(f"<defs><clipPath id='{uid}'><circle cx='{cx}' cy='{cy}' r='{r - 3}'/></clipPath></defs>")
        parts.append(f"<circle cx='{cx}' cy='{cy}' r='{r}' fill='#fff' stroke='{color if copies else '#d4d4da'}' stroke-width='3'/>")
        if copies:
            level = copies / 2
            top = cy + r - 2 * r * level
            parts.append(f"<g clip-path='url(#{uid})'><rect class='liquid' x='{cx - r}' y='{top:.1f}' width='{2 * r}' height='{2 * r * level + 4:.1f}' "
                         f"fill='{color}' fill-opacity='.16'/>")
            rng = random.Random(row["rsid"] or str(j))
            target = 30 if copies == 2 else 13
            placed = []
            tries = 0
            while len(placed) < target and tries < 900:
                tries += 1
                size = rng.choice((3, 4, 5, 6, 8, 10, 13))
                x = cx + rng.uniform(-r, r)
                y = rng.uniform(top + size, cy + r - size)
                if (x - cx) ** 2 + (y - cy) ** 2 > (r - 5 - size) ** 2:
                    continue
                if any((x - px) ** 2 + (y - py) ** 2 < (size + ps + 1.5) ** 2 for px, py, ps in placed):
                    continue
                placed.append((x, y, size))
            for k, (x, y, size) in enumerate(placed):
                delay = rng.uniform(0, 2.2)
                parts.append(f"<circle class='bub' cx='{x:.1f}' cy='{y:.1f}' r='{size}' fill='{color}' fill-opacity='{rng.uniform(.35, .85):.2f}' "
                             f"style='animation-delay:{delay:.2f}s;animation-duration:{rng.uniform(2.4, 4.6):.1f}s'/>"
                             f"<circle cx='{x - size * .3:.1f}' cy='{y - size * .3:.1f}' r='{size * .28:.1f}' fill='#fff' fill-opacity='.7'/>")
            parts.append("</g>")
        else:
            parts.append(f"<text x='{cx}' y='{cy + 14}' text-anchor='middle' font-size='44' fill='#d4d4da' font-weight='700'>&#10007;</text>")
        status = "not determined" if row["copies"] is None else ("not carried" if copies == 0 else f"{copies} of 2 copies")
        parts.append(f"<text x='{cx}' y='{cy + r + 30}' text-anchor='middle' font-size='16' font-weight='700' fill='{INK}'>{html.escape(row['gene'][:11])}</text>"
                     f"<text x='{cx}' y='{cy + r + 50}' text-anchor='middle' font-size='13' fill='{color if copies else INK2}' font-weight='{600 if copies else 400}'>{status}</text>")
    parts.append("</svg>")
    return "".join(parts)


def wheel(rows_by_category):
    cx = cy = 390
    parts = [f"<svg viewBox='-110 40 1000 700' role='img' aria-label='Trait wheel' xmlns='http://www.w3.org/2000/svg'>"]
    for ring in (150, 215, 280):
        parts.append(f"<circle cx='{cx}' cy='{cy}' r='{ring}' fill='none' stroke='#e6e6ea' stroke-dasharray='2 5'/>")
    for i, (category, label, color) in enumerate(CATEGORIES):
        a0 = -90 + 72 * i + 1.5
        a1 = -90 + 72 * (i + 1) - 1.5
        mid = (a0 + a1) / 2
        parts.append(f"<path d='{wedge(cx, cy, 96, 300, a0, a1)}' fill='{color}' fill-opacity='.07'/>")
        lx, ly = polar(cx, cy, 330, mid)
        anchor = "middle" if abs(math.cos(math.radians(mid))) < 0.25 else ("start" if math.cos(math.radians(mid)) > 0 else "end")
        parts.append(f"<text x='{lx:.0f}' y='{ly:.0f}' text-anchor='{anchor}' font-size='15' font-weight='700' fill='{INK}'>{html.escape(label)}</text>")
        rows = rows_by_category[category]
        n = len(rows)
        for j, row in enumerate(rows):
            angle = mid + ((j - (n - 1) / 2) * 15 if n > 1 else 0)
            radius = 135 + 135 * min(-math.log10(max(row["pval"], 1e-300)), 60) / 60
            x1, y1 = polar(cx, cy, 100, angle)
            x2, y2 = polar(cx, cy, radius, angle)
            parts.append(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{color}' stroke-width='3' stroke-linecap='round' stroke-opacity='.55'/>")
            tx, ty = -math.sin(math.radians(angle)), math.cos(math.radians(angle))
            title = (f"{row['gene']} {row['rsid']}: {row['copies']} of 2 copies of the {row['effect']} variant; "
                     f"{row['trait']}")
            for k, off in enumerate((-9, 9)):
                bx, by = x2 + tx * off, y2 + ty * off
                filled = row["copies"] is not None and k < row["copies"]
                fill = color if filled else "#fff"
                parts.append(f"<circle cx='{bx:.1f}' cy='{by:.1f}' r='8.5' fill='{fill}' stroke='{color}' stroke-width='2.5'>"
                             f"<title>{html.escape(title)}</title></circle>")
            gx, gy = polar(cx, cy, radius + 28, angle)
            parts.append(f"<text x='{gx:.0f}' y='{gy + 4:.0f}' text-anchor='middle' font-size='11' fill='{INK2}'>{html.escape(row['gene'][:9])}</text>")
    parts.append(f"<circle cx='{cx}' cy='{cy}' r='88' fill='#fff' stroke='#e6e6ea'/>")
    parts.append(f"<text x='{cx}' y='{cy - 6}' text-anchor='middle' font-size='13' fill='{INK2}'>reported</text>"
                 f"<text x='{cx}' y='{cy + 12}' text-anchor='middle' font-size='13' fill='{INK2}'>associations</text>")
    parts.append("</svg>")
    return "".join(parts)


def card(row, color):
    copies = row["copies"]
    dots = "".join(f"<i class='bead{' on' if copies is not None and k < copies else ''}' style='--c:{color}'></i>" for k in range(2))
    if copies is None:
        badge = "<span class='badge off'>Not determined</span>"
    elif copies == 0:
        badge = "<span class='badge off'>Not carried</span>"
    else:
        badge = f"<span class='badge on' style='background:{color}'>Carried &middot; {copies} of 2 copies</span>"
    share = "" if row["share"] is None else (
        f"<div class='bar'><span style='width:{row['share'] * 100:.0f}%;background:{color}'></span></div>"
        f"<p class='small'>About <b>{row['share']:.0%}</b> of people with {row['ancestry']} ancestry carry at least one copy.</p>")
    return (f"<div class='item'><div class='head'>{dots}<div><b>{html.escape(row['gene'] or row['rsid'])}</b> "
            f"<span class='muted'>{html.escape(row['rsid'])}</span></div></div>{badge}"
            f"<p class='trait'>{html.escape(row['trait'].capitalize())}</p>"
            f"<p class='small'>Researchers studied <b>{html.escape(row['study'])}</b> and found that people who carry the "
            f"<b>{html.escape(row['effect'])}</b> version of this spot in the DNA differ, on average, from people who do not. "
            f"This cannot tell what it means for one person. Strength of the finding: <b>{row['strength']}</b>.</p>{share}"
            f"<p class='src'><a href='https://pubmed.ncbi.nlm.nih.gov/{row['pmid']}/' target='_blank' rel='noopener'>Original study (PubMed {row['pmid']})</a></p></div>")


PAGE = """<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Your trait tendencies</title><style>
:root{{--ink:#0b0b0b;--ink2:#52525b;--bg:#fafaf8}}
*{{box-sizing:border-box}} body{{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 Inter,system-ui,-apple-system,Segoe UI,sans-serif}}
main{{max-width:1040px;margin:0 auto;padding:40px 24px 60px}}
.eyebrow{{letter-spacing:.14em;text-transform:uppercase;font-size:12px;color:var(--ink2)}} h1{{font-size:38px;line-height:1.15;margin:6px 0 10px;letter-spacing:-.02em}}
.lead{{max-width:680px;color:var(--ink2);font-size:17px}} .pill{{display:inline-block;background:#fff;border:1px solid #e6e6ea;border-radius:99px;padding:3px 12px;font-size:13px;color:var(--ink2);margin-right:6px}}
.wheel{{background:#fff;border:1px solid #ececf0;border-radius:24px;padding:10px;margin:26px 0 8px}} .wheel svg{{width:100%;height:auto;display:block;max-width:760px;margin:0 auto}}
.key{{display:flex;gap:22px;flex-wrap:wrap;color:var(--ink2);font-size:14px;margin:8px 4px 34px}} .key span{{display:inline-flex;align-items:center;gap:7px}}
h2{{font-size:24px;margin:40px 0 4px;display:flex;align-items:center;gap:10px}} h2 i{{width:14px;height:14px;border-radius:50%;display:inline-block}}
.grid{{display:grid;grid-template-columns:repeat(auto-fill,minmax(236px,1fr));gap:14px;margin-top:12px}}
.item{{background:#fff;border:1px solid #ececf0;border-radius:16px;padding:16px 18px}} .head{{display:flex;align-items:center;gap:12px}}
.bead{{display:inline-block;width:16px;height:16px;border-radius:50%;border:2.5px solid var(--c);background:#fff;margin-right:-6px}} .bead.on{{background:var(--c)}}
.muted{{color:var(--ink2);font-size:13px;font-weight:400}} .trait{{font-size:17px;font-weight:600;margin:10px 0 2px}} .small{{font-size:14px;color:var(--ink2);margin:4px 0}} .src{{font-size:12px;margin:8px 0 0}}
.bar{{height:8px;background:#eeeef2;border-radius:6px;overflow:hidden;margin-top:10px}} .bar span{{display:block;height:100%;border-radius:6px}}
.bub{{animation-name:drift;animation-iteration-count:infinite;animation-direction:alternate;animation-timing-function:ease-in-out}}
@keyframes drift{{from{{transform:translateY(7px)}}to{{transform:translateY(-9px)}}}}
.liquid{{transform-box:fill-box;transform-origin:bottom;animation:fill 1.6s ease-out both}} @keyframes fill{{from{{transform:scaleY(0)}}to{{transform:scaleY(1)}}}}
@media (prefers-reduced-motion:reduce){{.bub,.liquid{{animation:none}}}}
.chips{{display:flex;gap:10px;flex-wrap:wrap}} .chip{{background:#fff;border:1px solid #ececf0;border-radius:14px;padding:10px 16px;font-size:14px;color:var(--ink2)}} .chip b{{display:block;font-size:20px;color:var(--ink)}} .ring{{background:#fff;border:1px solid #ececf0;border-radius:20px;padding:6px;margin:12px 0 4px}} .ring svg{{width:100%;max-width:760px;display:block;margin:0 auto}}
.badge{{display:inline-block;margin-top:10px;padding:2px 10px;border-radius:99px;font-size:12.5px;font-weight:600}} .badge.on{{color:#fff}} .badge.off{{background:#eeeef2;color:var(--ink2)}} h2.first{{margin-top:34px}}
.note{{margin-top:48px;padding:20px 22px;background:#fff;border:1px solid #ececf0;border-left:4px solid #0b0b0b;border-radius:12px;color:var(--ink2);font-size:14px}}
a{{color:#1f6fe0}}
</style></head><body><main>
<div class="eyebrow">Genetic trait tendencies</div>
<h1>Your genetic fingerprint across everyday traits</h1>
<p class="lead">Published studies have linked small differences in DNA to everyday traits such as coffee, alcohol, sleep and taste.
This page shows which of those differences you carry, how solid each finding is, and what the original studies looked at.</p>
<p><span class="pill">Ancestry group: {ancestry_name}</span><span class="pill">Reference sample {sample}</span></p>
<h2 class="first">At a glance</h2>
<p class="lead">Each glass is one DNA spot that studies link to a trait. <b>A glass full of bubbles means you carry the studied version on both copies,
half full means one copy, and an empty glass means you do not carry it.</b></p>
<div class="chips">{chips}</div>
{sections}
<h2>How solid are the findings</h2>
<p class="lead">The same variants again. A longer spoke means the finding in the original study is statistically firmer (a smaller chance it is a fluke).
It says nothing about how big the effect is or how much it matters for you.</p>
<div class="wheel">{wheel}</div>
<div class="note"><b>Please read.</b> These are statistical tendencies seen in large groups of people. They do not say what you can or cannot eat or drink,
how you will behave, or anything about your health, and many other genes, habits and surroundings matter far more. Nothing here is medical advice or a diagnosis.
Data: 1000 Genomes Project (public reference sample); associations from the GWAS Catalog.</div>
</main></body></html>"""


def build_for_sample(sample_row, matrices_by_region, sites_by_region, traits_by_region, out_path):
    population = sample_row["superpopulation"]
    rows_by_category = {c: [] for c, _, _ in CATEGORIES}
    for region, sites in sites_by_region.items():
        sample = matrices_by_region[region][sample_row["sample"]]
        chosen = pick_snps(sites, traits_by_region[region])
        for category, items in chosen.items():
            for pval, t, site in items:
                share = carrier_share(site, t["effect_allele"], population)[0]
                rows_by_category[category].append(dict(
                    pval=pval, gene=(t["mapped_genes"].split(",")[0] if t["mapped_genes"] else ""), rsid=t["rsid"],
                    trait=clean_trait(t["trait"]), study=explain(t["trait"]), effect=t["effect_allele"], pmid=t["pubmed_id"], strength=strength(pval),
                    copies=effect_copies(sample["truth"][int(site["index"])], site, t["effect_allele"]),
                    share=share, ancestry=POP_NAME[population]))
    for category in rows_by_category:
        rows_by_category[category] = sorted(rows_by_category[category], key=lambda r: r["pval"])[:PER_CATEGORY]
    sections = []
    for category, label, color in CATEGORIES:
        rows = rows_by_category[category]
        if rows:
            sections.append(f"<h2><i style='background:{color}'></i>{html.escape(label)}</h2><div class='ring'>{group_ring(rows, color)}</div><div class='grid'>"
                            + "".join(card(r, color) for r in rows) + "</div>")
    with open(out_path, "w") as out:
        out.write(PAGE.format(wheel=wheel(rows_by_category), chips="".join(f"<div class='chip'><b style='color:{c}'>{sum(1 for r in rows_by_category[k] if r['copies'])} of {len(rows_by_category[k])}</b>{html.escape(l)}</div>" for k, l, c in CATEGORIES if rows_by_category[k]), sections="".join(sections), sample=html.escape(sample_row["sample"]),
                              ancestry_name=POP_NAME[population]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--indir", required=True)
    parser.add_argument("--regions", required=True)
    parser.add_argument("--traits", required=True)
    parser.add_argument("--outdir", default=".")
    args = parser.parse_args()
    with open(args.regions, newline="") as handle:
        regions = [r["id"] for r in csv.DictReader(handle)]
    all_traits = read_tsv(args.traits)
    sites_by_region, matrices_by_region, traits_by_region = {}, {}, {}
    for region in regions:
        sites_by_region[region] = read_tsv(f"{args.indir}/{region}.random.sites.tsv")
        matrices_by_region[region] = {r["sample"]: r for r in read_tsv(f"{args.indir}/{region}.random.matrix.tsv.gz")}
        traits_by_region[region] = [t for t in all_traits if t["region"] == region]
    reference = matrices_by_region[regions[0]]
    os.makedirs(args.outdir, exist_ok=True)
    for population in POPS:
        members = sorted(r["sample"] for r in reference.values() if r["superpopulation"] == population)
        if members:
            build_for_sample(reference[members[0]], matrices_by_region, sites_by_region, traits_by_region,
                             f"{args.outdir}/client_report_{population}.html")


if __name__ == "__main__":
    main()
