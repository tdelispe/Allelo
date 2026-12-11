#!/usr/bin/env python3
"""Build a personal trait-tendency report (self-contained HTML/SVG, no scripts) for one sample per super-population."""

import argparse
import csv
from collections import defaultdict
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
EXCLUDED_TRAITS = re.compile(r"disorder|dependence|addict|liver|allergy|hypertension|disease|\bx\b|interaction|environment|pressure|cancer|metabolite|caffeine$|levels|sensitivity|flush", re.I)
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


def first_sentence(text, limit=170):
    text = (text or "").strip()
    end = text.find(". ")
    text = text[: end + 1] if end != -1 else text
    return text if len(text) <= limit else text[: limit - 1].rstrip() + "…"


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


VESSEL_COLOR = {"Coffee and caffeine": "#7b4a2a", "Alcohol": "#e09a12", "Sleep and chronotype": "#5b5bd6",
                "Taste and food liking": "#ee7fac", "Diet and intake": "#00a37f"}
VESSEL_SHAPE = {
    "Coffee and caffeine": ("M45,70 H135 V150 Q135,172 113,172 H67 Q45,172 45,150 Z", "M135,88 H152 Q170,88 170,110 Q170,134 152,134 H135", (45, 70, 90, 102)),
    "Alcohol": ("M52,32 H148 L138,166 Q100,176 62,166 Z", "", (52, 32, 96, 144)),
    "Sleep and chronotype": ("M118,30 A72,72 0 1 0 170,128 A58,58 0 1 1 118,30 Z", "", (28, 30, 142, 142)),
    "Taste and food liking": ("M62,56 H138 Q150,56 150,70 V150 Q150,172 128,172 H72 Q50,172 50,150 V70 Q50,56 62,56 Z", "M60,42 H140", (50, 56, 100, 116)),
    "Diet and intake": ("M30,92 H170 A70,70 0 0 1 30,92 Z", "M62,176 H138", (30, 92, 140, 70)),
}


def verdict_for(category, candidates, copies_of):
    """Net lean of the carried variants for one category.

    Uses the trait with the most directional findings in the category; the direction comes from the catalog
    (effect allele raises or lowers the measured trait), so no wording is chosen by hand.
    """
    groups = defaultdict(dict)
    for t in candidates:
        if (t["category"] != category or t.get("direction") not in ("1", "-1")
                or EXCLUDED_TRAITS.search(t["trait"]) or EXCLUDED_TRAITS.search(t["reported_trait"])):
            continue
        try:
            pval = float(t["p_value"])
        except ValueError:
            continue
        key = clean_trait(t["trait"])
        if t["rsid"] not in groups[key] or pval < groups[key][t["rsid"]][0]:
            groups[key][t["rsid"]] = (pval, t)
    best_trait, best_items = None, {}
    for trait, items in groups.items():
        known = [(p_, t) for p_, t in items.values() if copies_of(t) is not None]
        if len(known) > len(best_items):
            best_trait, best_items = trait, dict((t["rsid"], (p_, t)) for p_, t in known)
    if len(best_items) < 2:
        return dict(level=0, text=None, up=None, down=None, chips=[], known=0, lean=0, trait=None)
    ranked = sorted(best_items.values(), key=lambda v: v[0])[:8]
    up_copies = down_copies = 0
    chips = []
    for pval, t in ranked:
        c = copies_of(t)
        sign = int(t["direction"])
        up_copies += c if sign > 0 else 0
        down_copies += c if sign < 0 else 0
        gene = t["mapped_genes"].split(",")[0] if t["mapped_genes"] else t["rsid"]
        chips.append((gene, c, sign))
    net = (up_copies - down_copies) / (2 * len(ranked))
    mag = abs(net)
    if mag < 0.15:
        text = f"No clear tendency in {best_trait}."
    else:
        word = "slight" if mag < 0.4 else "moderate" if mag < 0.7 else "clear"
        text = f"A {word} tendency towards {'higher' if net > 0 else 'lower'} {best_trait}."
    return dict(level=(max(mag, 0.3) if mag >= 0.15 else 0), text=text, up=up_copies, down=down_copies, chips=chips, known=len(ranked), lean=net, trait=best_trait)


def vessel(category, level, uid):
    outline, extra, (bx, by, bw, bh) = VESSEL_SHAPE[category]
    color = VESSEL_COLOR[category]
    shown = max(level, 0.06) if level > 0 else 0
    top = by + bh * (1 - shown)
    parts = [f"<svg viewBox='0 0 200 200' role='img' xmlns='http://www.w3.org/2000/svg'><defs><clipPath id='{uid}'><path d='{outline}'/></clipPath></defs>",
             f"<path d='{outline}' fill='#fff'/>"]
    if shown:
        parts.append(f"<g clip-path='url(#{uid})'><rect class='liquid' x='{bx - 6}' y='{top:.1f}' width='{bw + 12}' height='{bh * shown + 8:.1f}' fill='{color}' fill-opacity='.85'/></g>")
    if category == "Coffee and caffeine" and shown:
        for k, x in enumerate((78, 98, 118)):
            parts.append(f"<path class='steam' d='M{x},58 q-7,-10 0,-20 q7,-10 0,-20' stroke='{color}' stroke-opacity='.45' stroke-width='3' fill='none' stroke-linecap='round' style='animation-delay:{k * .5}s'/>")
    if category == "Alcohol" and shown:
        parts.append(f"<g clip-path='url(#{uid})'><rect x='40' y='{top - 9:.1f}' width='120' height='12' rx='6' fill='#fff' fill-opacity='.9'/></g>")
    parts.append(f"<path d='{outline}' fill='none' stroke='{color}' stroke-width='5' stroke-linejoin='round'/>")
    if extra:
        parts.append(f"<path d='{extra}' fill='none' stroke='{color}' stroke-width='5' stroke-linecap='round'/>")
    parts.append("</svg>")
    return "".join(parts)


def verdict_card(category, label, verdict):
    color = VESSEL_COLOR[category]
    if verdict["text"] is None:
        body = ("<p class='verdict'>No single direction to report.</p><p class='small'>The studies for this group do not state whether "
                "each variant raises or lowers the trait, so the cards below are the better guide.</p>")
        level = 0
    else:
        body = (f"<p class='verdict'>{html.escape(verdict['text'])}</p>"
                f"<p class='small'>Based on {verdict['known']} variants whose studies state a direction: you carry {verdict['up']} copies pointing up "
                f"and {verdict['down']} pointing down.</p>")
        level = verdict["level"]
    chips = "".join(f"<span class='gchip{' on' if c else ''}'>{html.escape(g)} {'&uarr;' if sg > 0 else '&darr;'}{'&times;' + str(c) if c else ' &ndash;'}</span>"
                    for g, c, sg in verdict["chips"])
    uid = "v" + str(zlib.crc32(category.encode()))
    return (f"<div class='vcard'><div class='vessel'>{vessel(category, level, uid)}</div><h3>{html.escape(label)}</h3>{body}"
            f"<div class='gchips'>{chips}</div></div>")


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


ICONS = [(r"fish", "&#128031;"), (r"sweet|sugar", "&#127852;"), (r"juice", "&#129347;"), (r"bitter", "&#127866;"),
         (r"coffee", "&#9749;"), (r"tea", "&#127861;"), (r"alcohol", "&#127863;"), (r"taste", "&#128069;"),
         (r"diet|food", "&#127858;")]
MORE, LESS = "#257de0", "#f47230"


def short_name(trait):
    text = re.sub(r"\b(consumption|measurement)\b", "", trait, flags=re.I).strip()
    return (text or trait).capitalize()


def icon_for(trait):
    for pattern, glyph in ICONS:
        if re.search(pattern, trait, re.I):
            return glyph
    return "&#9679;"


LABELS = {"diet": "Overall eating pattern", "chronotype": "Chronotype (morning or evening person)"}


def chapter_label(trait):
    key = re.sub(r"\b(consumption|measurement)\b", "", trait, flags=re.I).strip().lower()
    return LABELS.get(key, short_name(trait))


def chapters(category, per_region):
    """One chapter per trait in the category, combining every variant studied for it."""
    groups = defaultdict(dict)
    for candidates, copies_of, letters_of in per_region:
        for t in candidates:
            if (t["category"] != category or EXCLUDED_TRAITS.search(t["trait"]) or EXCLUDED_TRAITS.search(t["reported_trait"])
                    or clean_trait(t["trait"]).lower() == "diet"):
                continue
            copies = copies_of(t)
            try:
                pval = float(t["p_value"])
            except ValueError:
                continue
            if copies is None:
                continue
            key = clean_trait(t["trait"])
            if t["rsid"] not in groups[key] or pval < groups[key][t["rsid"]]["pval"]:
                groups[key][t["rsid"]] = dict(pval=pval, t=t, copies=copies, letters=letters_of(t),
                                              direction=int(t["direction"]) if t.get("direction") in ("1", "-1") else 0)
    # Traits that share a word stem (sweet / sugar-sweetened, coffee / cups of coffee) are shown as one chapter.
    stop = {"consumption", "measurement", "beverage", "beverages", "drinks", "drink", "intake", "cups", "food", "foods", "per", "liking", "day"}
    parent = {t: t for t in groups}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    stems = defaultdict(list)
    for trait in groups:
        for word in re.findall(r"[a-z]+", trait.lower().replace("non-alcoholic", "nonalcoholic")):
            if len(word) >= 4 and word not in stop:
                stems[word[:5]].append(trait)
    for traits_with_stem in (stems.values() if category == "Taste and food liking" else []):
        for other in traits_with_stem[1:]:
            parent[find(other)] = find(traits_with_stem[0])
    # Traits that were measured as the very same thing in the studies are one topic.
    by_name = defaultdict(list)
    for trait, items in groups.items():
        for row in items.values():
            by_name[(row["t"]["reported_trait"].split("; ")[0] or "").lower()].append(trait)
    for name, members in by_name.items():
        if name:
            for other in members[1:]:
                parent[find(other)] = find(members[0])
    merged = defaultdict(lambda: dict(items={}, traits=[]))
    for trait, items in groups.items():
        entry = merged[find(trait)]
        entry["traits"].append(trait)
        for rsid, row in items.items():
            if rsid not in entry["items"] or row["pval"] < entry["items"][rsid]["pval"]:
                entry["items"][rsid] = row
    out = []
    for root, entry in merged.items():
        rows = sorted(entry["items"].values(), key=lambda r: r["pval"])[:6]
        directional = [r for r in rows if r["direction"]]
        n = len(directional)
        up = sum(r["copies"] for r in directional if r["direction"] > 0)
        down = sum(r["copies"] for r in directional if r["direction"] < 0)
        best = rows[0]["t"]
        label_trait = max(entry["traits"], key=lambda tr: len(groups[tr]))
        reported = list(dict.fromkeys((r["t"]["reported_trait"].split("; ")[0] or r["t"]["trait"]) for r in rows))[:3]
        out.append(dict(trait=label_trait, label=chapter_label(label_trait) if len(entry["traits"]) == 1 else min((short_name(tr) for tr in entry["traits"]), key=len),
                        n=n, carried=sum(1 for r in directional if r["copies"]), lean=(up - down) / (2 * n) if n else 0.0, rows=rows,
                        description=first_sentence(best.get("description", ""), 230), reported=", ".join(reported), pval=best_p(rows),
                        members=entry["traits"]))
    return sorted(out, key=lambda c: (-len(c["rows"]), c["label"]))


def best_p(rows):
    return min(r["pval"] for r in rows)


def dimensions(category, per_region):
    return [c for c in chapters(category, per_region) if c["n"]]


def fill_fraction(dim):
    if not dim["carried"]:
        return 0.0
    return max(0.35, min(1.0, abs(dim["lean"]) * 1.5 + 0.2))


def dim_color(dim):
    return MORE if dim["lean"] >= 0 else LESS


def dim_note(dim):
    if not dim["carried"]:
        return "none of your variants"
    return ("leans towards more" if dim["lean"] > 0.05 else "leans towards less" if dim["lean"] < -0.05 else "no clear lean")


TONGUE = "M150,22 C78,22 52,120 60,220 C68,305 104,346 150,346 C196,346 232,305 240,220 C248,120 222,22 150,22 Z"


def taste_figure(dims):
    """A tongue as background; one band per taste trait fills from the left. Sweet traits sit next to each other."""
    dims = sorted(dims, key=lambda d: (0 if re.search(r"sweet|sugar", d["trait"], re.I) else 1 if re.search(r"bitter", d["trait"], re.I) else 2, d["label"]))
    n = max(len(dims), 1)
    band = 308 / n
    parts = ["<svg viewBox='0 0 660 370' role='img' xmlns='http://www.w3.org/2000/svg'>",
             f"<defs><clipPath id='tongue'><path d='{TONGUE}'/></clipPath></defs>",
             f"<path d='{TONGUE}' fill='#fde7ef' stroke='#ee7fac' stroke-width='4'/>",
             "<path d='M150,40 V300' stroke='#ee7fac' stroke-opacity='.35' stroke-width='3' stroke-linecap='round' fill='none'/>",
             "<g clip-path='url(#tongue)'>"]
    for i, d in enumerate(dims):
        y = 22 + i * band
        frac = fill_fraction(d)
        parts.append(f"<rect class='fillx' x='40' y='{y + 2:.1f}' width='{220 * frac:.1f}' height='{band - 4:.1f}' fill='{dim_color(d)}' fill-opacity='.8' style='animation-delay:{i * .15:.2f}s'/>")
        if i:
            parts.append(f"<line x1='40' x2='260' y1='{y:.1f}' y2='{y:.1f}' stroke='#fff' stroke-width='3'/>")
    parts.append("</g>")
    for i, d in enumerate(dims):
        y = 22 + i * band + band / 2
        parts.append(f"<text x='282' y='{y + 5:.1f}' font-size='15' fill='{INK}'><tspan font-size='18'>{icon_for(d['trait'])}</tspan> "
                     f"<tspan font-weight='700'>{html.escape(d['label'])}</tspan> <tspan fill='{INK2}' font-size='13'>{html.escape(dim_note(d))}</tspan></text>")
    parts.append("</svg>")
    return "".join(parts)


def diet_figure(dims):
    """A ring split into one segment per habit; the segment fills in blue (more) or orange (less), faint when you carry nothing."""
    n = max(len(dims), 1)
    cx = cy = 190
    r0, r1 = 85, 135
    span = 360 / n
    parts = ["<svg viewBox='-70 0 520 380' role='img' xmlns='http://www.w3.org/2000/svg'>"]
    for i, d in enumerate(dims):
        a0 = -90 + i * span + 2.5
        a1 = -90 + (i + 1) * span - 2.5
        parts.append(f"<path d='{wedge(cx, cy, r0, r1, a0, a1)}' fill='#eef0f6'/>")
        frac = fill_fraction(d)
        if frac:
            parts.append(f"<path class='fillr' d='{wedge(cx, cy, r0, r0 + (r1 - r0) * frac, a0, a1)}' fill='{dim_color(d)}' fill-opacity='.85' "
                         f"style='animation-delay:{i * .15:.2f}s'/>")
        mx, my = polar(cx, cy, r1 + 28, (a0 + a1) / 2)
        parts.append(f"<text x='{mx:.0f}' y='{my + 8:.0f}' text-anchor='middle' font-size='26'>{icon_for(d['trait'])}</text>")
        lx, ly = polar(cx, cy, r1 + 52, (a0 + a1) / 2)
        parts.append(f"<text x='{lx:.0f}' y='{ly + 4:.0f}' text-anchor='middle' font-size='12' font-weight='600' fill='{INK}'>{html.escape(d['label'][:16])}</text>")
    parts.append(f"<text x='{cx}' y='{cy - 2}' text-anchor='middle' font-size='15' font-weight='700' fill='{INK}'>Eating</text>"
                 f"<text x='{cx}' y='{cy + 16}' text-anchor='middle' font-size='15' font-weight='700' fill='{INK}'>habits</text></svg>")
    return "".join(parts)


def legend_note():
    return (f"<p class='small'><i class='sw' style='background:{MORE}'></i> leans towards <b>more</b> &nbsp; "
            f"<i class='sw' style='background:{LESS}'></i> leans towards <b>less</b> &nbsp; <i class='sw' style='background:#eef0f6'></i> none of your variants. "
            "The fuller the shape, the more of your variants point the same way.</p>")


EAT = re.compile(r"fish|meat|vegetable|fruit|sugar|sweet|food|cereal|bread|salt|fat|porridge|chocolate", re.I)
DRINK = re.compile(r"coffee|tea|alcohol|juice|beverage|drink|milk|water|caffeine", re.I)
FILLER = re.compile(r"\b(intake|frequency|consumption|per|day|cups|of|weekly|daily|measurement|status|liking|total)\b", re.I)


def plain(ch):
    """Everyday wording for what the studies found: returns (subject, verb_more, verb_less) pieces built from the study's own name."""
    reported = re.sub(r"\(.*?\)", "", ch["reported"].split(", ")[0]).strip()
    thing = re.sub(r"\s+", " ", FILLER.sub(" ", reported)).strip(" ,.-").lower() or reported.lower()
    if re.search(r"person", reported, re.I):
        return dict(more=f"to be more of a {reported.lower()}", less=f"to be less of a {reported.lower()}", thing=reported.lower())
    if re.search(r"liking", reported, re.I):
        return dict(more=f"to like {thing} more", less=f"to like {thing} less", thing=f"{thing} liking")
    if EAT.search(reported) and not DRINK.search(reported):
        return dict(more=f"to eat more {thing}", less=f"to eat less {thing}", thing=thing)
    if DRINK.search(reported) or DRINK.search(ch["trait"]):
        return dict(more=f"to drink more {thing}", less=f"to drink less {thing}", thing=thing)
    return dict(more=f"to have more {reported.lower()}", less=f"to have less {reported.lower()}", thing=reported.lower())


def bead(letter, on, color):
    fill = color if on else "#fff"
    ink = "#fff" if on else INK
    return (f"<span class='lt' style='background:{fill};border-color:{color};color:{ink}'>{html.escape(letter[:3])}</span>")


def chapter_card(ch, color):
    words = plain(ch)
    studied_as = html.escape(ch["reported"].split(", ")[0])
    carried_total = sum(1 for r in ch["rows"] if r["copies"])
    headline = (f"Studies show that people with these variants tend <b>{html.escape(words['more'])}</b> "
                f"(or {html.escape(words['less'].replace('to ', '', 1))}, depending on the version).")
    if not ch["n"]:
        result, marker = "The studies do not say which way these variants push, so there is no lean to show.", None
    elif not ch["carried"]:
        result, marker = "You carry none of the versions linked to this, so it does not apply to you.", None
    else:
        mag = abs(ch["lean"])
        if mag < 0.15:
            result, marker = "Your result: no clear lean either way.", 0.5
        else:
            word = "slight" if mag < 0.4 else "moderate" if mag < 0.7 else "clear"
            result = f"Your result: a {word} lean <b>{html.escape(words['more'] if ch['lean'] > 0 else words['less'])}</b>."
            marker = (ch["lean"] + 1) / 2
    meter = ("" if marker is None else
             f"<div class='meter'><span>less</span><div class='track'><i class='mid'></i><b style='left:{marker * 100:.0f}%;background:{color}'></b></div><span>more</span></div>")
    sure = 3 if ch["pval"] < 1e-30 else 2 if ch["pval"] < 1e-15 else 1
    pips = "".join(f"<i class='pip{' on' if k < sure else ''}'></i>" for k in range(3))
    rows = []
    for r in ch["rows"]:
        t = r["t"]
        gene = (t["mapped_genes"].split(",")[0] if t["mapped_genes"] else "") or t["rsid"]
        effect = t["effect_allele"]
        mine = [x.strip() for x in r["letters"].split("/")]
        beads = "".join(bead(x, x == effect, color) for x in mine)
        linked = {1: f"more {words['thing']}", -1: f"less {words['thing']}"}.get(r["direction"], words["thing"])
        outcome = (f"<span class='yes' style='color:{color}'>you have {r['copies']} of 2</span>" if r["copies"] else "<span class='no'>you do not have it</span>")
        rows.append(f"<div class='vrow'><div class='g'><b>{html.escape(gene)}</b><small>{html.escape(t['rsid'])}</small></div>"
                    f"<div class='beads'>{beads}</div>"
                    f"<div class='txt'>Version <b>{html.escape(effect)}</b> goes with <b>{html.escape(linked)}</b>.<br>{outcome}</div></div>")
    title = re.sub(r"\s*\(.*?\)", "", ch["reported"].split(", ")[0]).strip()
    title = title[:1].upper() + title[1:]
    return (f"<div class='item'><h3>{html.escape(title)}</h3>"
            f"<p class='small'>{headline}</p><p class='result'>{result}</p>{meter}"
            f"<p class='small leg'>Your two letters at each spot are shown as circles: <b>filled</b> = the version linked to the trait, <b>empty</b> = the other version.</p>"
            f"<div class='vrows'>{''.join(rows)}</div>"
            f"<p class='small'>How sure are the researchers: {pips}</p></div>")


def card(row, color):
    copies = row["copies"]
    dots = "".join(f"<i class='bead{' on' if copies is not None and k < copies else ''}' style='--c:{color}'></i>" for k in range(2))
    if copies is None:
        badge, applies = "<span class='badge off'>Not determined</span>", "We could not read this spot for you."
    elif copies == 0:
        badge, applies = "<span class='badge off'>You do not have it</span>", "So it does not apply to you."
    else:
        badge = f"<span class='badge on' style='background:{color}'>You have it &middot; {copies} of 2</span>"
        applies = "So this tendency applies to you." if copies == 2 else "So this tendency applies to you, a bit less strongly."
    name = html.escape(short_name(row["trait"]).lower())
    up = row["direction"] == "1"
    if row["direction"] not in ("1", "-1"):
        finding = f"People with this version differ in {name}."
    elif re.search(r"consumption|cups|intake", row["trait"], re.I):
        finding = f"People with this version tend to consume <b>{'more' if up else 'less'}</b> {name}."
    else:
        finding = f"People with this version tend to score <b>{'higher' if up else 'lower'}</b> for {name}."
    sure = {"very solid": 3, "solid": 2, "reliable": 1}[row["strength"]]
    pips = "".join(f"<i class='pip{' on' if k < sure else ''}'></i>" for k in range(3))
    share = "" if row["share"] is None else (
        f"<p class='small'>{row['share']:.0%} of people with {row['ancestry']} ancestry have it.</p>")
    return (f"<div class='item'><div class='head'>{dots}<div><b>{html.escape(row['gene'] or row['rsid'])}</b> "
            f"<span class='muted'>{html.escape(row['rsid'])}</span></div></div>{badge}"
            f"<p class='trait'>{html.escape(short_name(row['trait']))}</p>"
            f"<p class='small'>{finding} {applies}</p>{share}"
            f"<p class='small'>How sure are the researchers: {pips}</p>"
            f"<p class='src'><a href='https://pubmed.ncbi.nlm.nih.gov/{row['pmid']}/' target='_blank' rel='noopener'>Source study</a></p></div>")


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
.vgrid{{display:grid;grid-template-columns:repeat(auto-fill,minmax(300px,1fr));gap:16px;margin-top:14px}}
.vcard{{background:#fff;border:1px solid #ececf0;border-radius:20px;padding:18px 20px}} .vcard h3{{margin:6px 0 4px;font-size:18px}} .vessel svg{{width:170px;height:170px;display:block;margin:0 auto}}
.verdict{{font-size:17px;font-weight:700;margin:4px 0}} .gchips{{display:flex;flex-wrap:wrap;gap:6px;margin-top:10px}} .gchip{{font-size:12px;padding:2px 9px;border-radius:99px;background:#eeeef2;color:var(--ink2)}} .gchip.on{{background:#0b0b0b;color:#fff}}
@keyframes steam{{0%{{opacity:0;transform:translateY(6px)}}50%{{opacity:1}}100%{{opacity:0;transform:translateY(-8px)}}}} .steam{{animation:steam 3s ease-in-out infinite}}
.meter{{display:flex;align-items:center;gap:8px;font-size:12px;color:var(--ink2);margin:8px 0}} .track{{position:relative;flex:1;height:8px;background:#eeeef2;border-radius:6px}} .track .mid{{position:absolute;left:50%;top:-3px;width:2px;height:14px;background:#c2c2c8}} .track b{{position:absolute;top:-4px;width:16px;height:16px;border-radius:50%;margin-left:-8px;border:3px solid #fff;box-shadow:0 0 0 1px #c2c2c8}}
.vrows{{margin:8px 0}} .vrow{{display:flex;gap:12px;align-items:center;padding:8px 0;border-top:1px solid #f0f0f3}} .vrow .g{{width:92px}} .vrow .g small{{display:block;color:var(--ink2);font-size:11px}} .beads{{display:flex;gap:4px}} .lt{{width:28px;height:28px;border-radius:50%;border:2.5px solid;display:inline-flex;align-items:center;justify-content:center;font-size:12px;font-weight:700}} .vrow .txt{{font-size:13px;color:var(--ink2);line-height:1.35}} .yes{{font-weight:700}} .no{{color:#8a8a94}} .leg{{font-size:12px}}
.vchips{{display:flex;flex-wrap:wrap;gap:6px;margin:8px 0}} .vchip{{font-size:12px;padding:3px 10px;border-radius:99px;border:1.5px solid #d4d4da;color:var(--ink2);background:#fff}} .vchip.on{{color:#fff}} .vchip small{{opacity:.8}}
.chap{{border:1px solid #ececf0;border-radius:16px;padding:16px 20px;margin:12px 0}} .chap h3{{margin:0 0 4px;font-size:18px}} .result{{font-size:16px;font-weight:700;margin:8px 0 4px}} .vars{{list-style:none;padding:0;margin:10px 0 0;display:grid;grid-template-columns:repeat(auto-fill,minmax(300px,1fr));gap:10px}} .vars li{{background:#fafaf8;border-radius:12px;padding:10px 12px}}
.explain{{background:#fff;border:1px solid #ececf0;border-left:4px solid #257de0;border-radius:12px;padding:14px 18px;margin:16px 0;color:var(--ink2);font-size:15px}}
.sw{{display:inline-block;width:12px;height:12px;border-radius:3px;vertical-align:-1px}} .pip{{display:inline-block;width:10px;height:10px;border-radius:50%;background:#e1e1e8;margin-right:4px}} .pip.on{{background:#0b0b0b}}
.fillx{{transform-box:fill-box;transform-origin:left;animation:fx 1.4s ease-out both}} @keyframes fx{{from{{transform:scaleX(0)}}}} .fillr{{animation:fr 1.4s ease-out both}} @keyframes fr{{from{{opacity:0}}}}
.panel{{background:#fff;border:1px solid #ececf0;border-radius:22px;padding:22px;margin:22px 0}} .panel h2{{margin-top:0}} .figure .vessel svg{{width:210px;height:210px}} .figure{{max-width:560px;margin:8px auto}} .figure svg{{width:100%;height:auto}}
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
<h2 class="first">Your results</h2>
<p class="lead">For each topic, the picture shows which way the variants you carry lean. Below it, one card per topic explains what the studies found and whether you carry the variants. These are tendencies seen in large groups of people, not predictions and not advice.</p>
<div class="explain"><b>New to this?</b> A <b>gene</b> is a stretch of DNA (for example FTO or CYP1A1). Inside genes there are single spots where people\'s DNA letters differ: some have an A, others a G. Such a spot is called a <b>variant</b>. Everyone has two copies of every spot, one from each parent. Studies compare many people to see whether having one letter instead of the other goes with a trait, and we show which letters you have.</div>
{sections}
<h2>How solid are the findings</h2>
<p class="lead">One spoke per variant. A longer spoke means the finding in the original study is statistically firmer (a smaller chance it is a fluke).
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
                    trait=clean_trait(t["trait"]), description=first_sentence(t.get("description", "")), reported=t["reported_trait"].split("; ")[0] or t["trait"],
                    direction=t.get("direction", ""), effect=t["effect_allele"], pmid=t["pubmed_id"], strength=strength(pval),
                    copies=effect_copies(sample["truth"][int(site["index"])], site, t["effect_allele"]),
                    share=share, ancestry=POP_NAME[population]))
    for category in rows_by_category:
        rows_by_category[category] = sorted(rows_by_category[category], key=lambda r: r["pval"])[:PER_CATEGORY]
    verdicts = []
    for category, label, color in CATEGORIES:
        pooled = []
        for region, sites in sites_by_region.items():
            by_pos = {int(x["pos"]): x for x in sites}
            sample = matrices_by_region[region][sample_row["sample"]]

            def copies_of(t, by_pos=by_pos, sample=sample):
                site = by_pos.get(int(t["pos"]))
                if not site or t["effect_allele"] not in (site["ref"], site["alt"]):
                    return None
                return effect_copies(sample["truth"][int(site["index"])], site, t["effect_allele"])
            verdicts.append((category, verdict_for(category, traits_by_region[region], copies_of)))
    merged = {}
    for category, v in verdicts:
        cur = merged.get(category)
        if cur is None or v["known"] > cur["known"]:
            merged[category] = v
    per_region = {}
    for region, sites in sites_by_region.items():
        by_pos = {int(x["pos"]): x for x in sites}
        sample = matrices_by_region[region][sample_row["sample"]]

        def copies_of(t, by_pos=by_pos, sample=sample):
            site = by_pos.get(int(t["pos"]))
            if not site or t["effect_allele"] not in (site["ref"], site["alt"]):
                return None
            return effect_copies(sample["truth"][int(site["index"])], site, t["effect_allele"])

        def letters_of(t, by_pos=by_pos, sample=sample):
            site = by_pos[int(t["pos"])]
            dosage = int(sample["truth"][int(site["index"])])
            return " / ".join([site["ref"]] * (2 - dosage) + [site["alt"]] * dosage)
        per_region[region] = (traits_by_region[region], copies_of, letters_of)
    sections = []
    for category, label, color in CATEGORIES:
        rows = rows_by_category[category]
        if not rows:
            continue
        if category == "Taste and food liking":
            chaps = chapters(category, list(per_region.values()))
            figure = taste_figure([c for c in chaps if c["n"]]) + legend_note()
            heading = "<p class='lead'>Taste is many things at once. Each band of the tongue is one thing studies looked at.</p>"
        elif category == "Diet and intake":
            chaps = chapters(category, list(per_region.values()))
            usable = [c for c in chaps if c["n"]]
            if len(usable) >= 3:
                figure = diet_figure(usable) + legend_note()
            else:
                top = max(usable, key=lambda c: len(c["rows"])) if usable else None
                mag = abs(top["lean"]) if top else 0
                level = (max(mag, 0.3) if mag >= 0.15 and top["carried"] else 0)
                words = plain(top) if top else None
                text = (f"A {'slight' if mag < 0.4 else 'moderate' if mag < 0.7 else 'clear'} lean {words['more'] if top['lean'] > 0 else words['less']}."
                        if level else "No clear lean either way." if top and top["carried"] else "You carry none of the linked versions." if top else "Not enough published findings in the regions analysed.")
                figure = (f"<div style='text-align:center'><div class='vessel'>{vessel(category, level, 'vdiet')}</div>"
                          f"<p class='verdict'>{html.escape(text)}</p></div>")
            heading = ""
        else:
            v = merged[category]
            uid = "v" + str(zlib.crc32(category.encode()))
            text = v["text"] or "No single direction to report."
            chaps = chapters(category, list(per_region.values()))
            figure = (f"<div style='text-align:center'><div class='vessel'>{vessel(category, v['level'] if v['text'] else 0, uid)}</div>"
                      f"<p class='verdict'>{html.escape(text)}</p></div>")
            heading = ""
        sections.append(f"<div class='panel'><h2><i style='background:{color}'></i>{html.escape(label)}</h2>{heading}"
                        f"<div class='figure'>{figure}</div><div class='grid'>" + "".join(chapter_card(c, color) for c in chaps) + "</div></div>")
    with open(out_path, "w") as out:
        out.write(PAGE.format(wheel=wheel(rows_by_category), sections="".join(sections),
                              sample=html.escape(sample_row["sample"]), ancestry_name=POP_NAME[population]))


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
