#!/usr/bin/env python3
"""Build the self-contained interactive HTML report of the impute workflow (plotly)."""

import argparse
import csv
import glob
import gzip
import html
import math
import os
from collections import defaultdict

import plotly.graph_objects as go
from plotly.offline import get_plotlyjs
from plotly.subplots import make_subplots

POPS = ["AFR", "AMR", "EAS", "EUR", "SAS"]
POP_COLOR = {"AFR": "#257de0", "AMR": "#f47230", "EAS": "#00b894", "EUR": "#f2a600", "SAS": "#ee7fac"}
CATEGORY_COLOR = {
    "Coffee and caffeine": "#257de0", "Alcohol": "#f47230", "Sleep and chronotype": "#00b894",
    "Taste and food liking": "#f2a600", "Diet and intake": "#ee7fac", "Vitamins": "#008a17",
    "Other": "#8a8a8a",
}
GENOTYPE_COLOR = ["#cce3fd", "#338ced", "#0e3d7e"]
GENOTYPE_LABEL = ["0/0", "0/1", "1/1"]
IMPUTED_OK, IMPUTED_BAD = "#0aac23", "#dc3c3d"
SHORT_LABEL = ["observed 0/0", "observed 0/1", "observed 1/1", "imputed, correct", "imputed, wrong"]
METHOD_COLOR = {"beagle": "#257de0", "naive": "#f47230"}
METHOD_LABEL = {"beagle": "Beagle 5.4", "naive": "Naive: fill with major allele"}
SCENARIO_LABEL = {"random": "Random 10% masked", "array": "Array-like (5% of sites kept)"}
MAF_BINS = ["0.00-0.02", "0.02-0.05", "0.05-0.10", "0.10-0.20", "0.20-0.50"]
INK, INK2, GRID = "#191919", "#666666", "#e7e7e7"
WINDOW_SITES = 120
BIN_BP = 5000
ROLLING_SITES = 61

# Quality gates behind the verdict banner.
MIN_FINAL_VARIANTS = 500
MIN_TARGET_PER_POP = 10
MASK_TOLERANCE = 0.01
MIN_CONCORDANCE = 0.95
MIN_DOSAGE_R2 = 0.80


def read_tsv(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def by_prefix(pattern):
    """Return {(region, scenario or None): path} for files named <region>[.<scenario>].<suffix>."""
    found = {}
    for path in sorted(glob.glob(pattern)):
        parts = os.path.basename(path).split(".")
        scenario = parts[1] if parts[1] in ("random", "array") else None
        found[(parts[0], scenario)] = path
    return found


def layout_defaults(fig, height, title=None):
    fig.update_layout(
        height=height, margin=dict(l=70, r=30, t=110, b=50), paper_bgcolor="white",
        plot_bgcolor="white", font=dict(family="Inter, system-ui, sans-serif", size=12, color=INK),
        legend=dict(orientation="h", yanchor="bottom", y=1.0, x=0, font=dict(color=INK2)),
        hoverlabel=dict(bgcolor="white", font_size=12), title=dict(text=title, x=0, font=dict(size=14)) if title else None)
    fig.update_xaxes(showgrid=False, linecolor="#c2c2c2", tickfont=dict(color=INK2), title_font=dict(color=INK2))
    fig.update_yaxes(gridcolor=GRID, zeroline=False, linecolor="#c2c2c2", tickfont=dict(color=INK2),
                     title_font=dict(color=INK2))


def stepped_scale(colors):
    n = len(colors)
    scale = []
    for i, color in enumerate(colors):
        scale += [[i / n, color], [(i + 1) / n, color]]
    return scale


def legend_swatches(fig, entries):
    for label, color in entries:
        fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=label, hoverinfo="skip",
                                 marker=dict(symbol="square", size=12, color=color)))


def rolling(values, weights, width):
    half = width // 2
    out = []
    for i in range(len(values)):
        lo, hi = max(0, i - half), min(len(values), i + half + 1)
        w = sum(weights[lo:hi])
        out.append(sum(v * x for v, x in zip(values[lo:hi], weights[lo:hi])) / w if w else None)
    return out


def load_matrix(path):
    rows = read_tsv(path)
    return {r["sample"]: r for r in rows}


def site_accuracy(matrix, n_sites):
    """Per-site concordance of each method over the masked cells."""
    correct = {"beagle": [0] * n_sites, "naive": [0] * n_sites}
    masked = [0] * n_sites
    for row in matrix.values():
        truth, observed = row["truth"], row["observed"]
        for method in correct:
            call = row[method]
            counts = correct[method]
            for j in range(n_sites):
                if observed[j] == ".":
                    counts[j] += call[j] == truth[j]
        for j in range(n_sites):
            masked[j] += observed[j] == "."
    return correct, masked


def binned_frequencies(sites, bin_bp=BIN_BP):
    start = int(sites[0]["pos"]) // bin_bp * bin_bp
    end = int(sites[-1]["pos"]) // bin_bp * bin_bp + bin_bp
    edges = list(range(start, end + 1, bin_bp))
    sums = {p: [0.0] * (len(edges) - 1) for p in POPS}
    counts = [0] * (len(edges) - 1)
    for site in sites:
        i = (int(site["pos"]) - start) // bin_bp
        counts[i] += 1
        for p in POPS:
            sums[p][i] += float(site[f"af_{p}"])
    return edges, {p: [v / c if c else 0.0 for v, c in zip(sums[p], counts)] for p in POPS}


def locus_map(region, locus, sites, traits, matrix_array):
    pos = [int(s["pos"]) for s in sites]
    n = len(pos)
    fig = make_subplots(rows=4, cols=1, shared_xaxes=True, vertical_spacing=0.035,
                        row_heights=[0.30, 0.22, 0.14, 0.34],
                        subplot_titles=("Reported GWAS associations (-log10 p)", "Alternate allele frequency by super-population (mean per 5 kb)",
                                        "Largest frequency difference between populations",
                                        "Imputation accuracy along the locus (array-like scenario)"))
    # Track 1: reported associations as lollipops.
    by_category = defaultdict(list)
    for t in traits:
        try:
            p = float(t["p_value"])
        except ValueError:
            continue
        by_category[t["category"]].append((int(t["pos"]), min(-math.log10(max(p, 1e-300)), 60), t))
    for category, items in by_category.items():
        stems_x, stems_y = [], []
        for x, y, _ in items:
            stems_x += [x, x, None]
            stems_y += [0, y, None]
        color = CATEGORY_COLOR.get(category, CATEGORY_COLOR["Other"])
        fig.add_trace(go.Scatter(x=stems_x, y=stems_y, mode="lines", line=dict(color=color, width=1),
                                 hoverinfo="skip", showlegend=False, legendgroup=category), row=1, col=1)
        fig.add_trace(go.Scatter(
            x=[i[0] for i in items], y=[i[1] for i in items], mode="markers", name=category, legendgroup=category,
            marker=dict(color=color, size=9, line=dict(color="white", width=1.5)),
            text=[f"<b>{html.escape(i[2]['rsid'] or 'variant')}</b> ({html.escape(i[2]['mapped_genes'])})<br>"
                  f"{html.escape(i[2]['trait'])}<br>p = {float(i[2]['p_value']):.1e} - PMID {i[2]['pubmed_id']}"
                  for i in items],
            hovertemplate="%{text}<br>position %{x:,}<extra></extra>"), row=1, col=1)
    # Track 2 and 3: mean alternate allele frequency in fixed-size bins, and the largest difference between populations.
    bin_edges, bin_af = binned_frequencies(sites)
    centres = [(a + b) / 2 for a, b in zip(bin_edges, bin_edges[1:])]
    fig.add_trace(go.Heatmap(
        x=centres, y=POPS, z=[bin_af[p] for p in POPS],
        colorscale=[[0, "#f4f9ff"], [1, "#0e3d7e"]], zmin=0, zmax=1, showscale=True,
        colorbar=dict(len=0.2, y=0.67, thickness=10, title=dict(text="AF", side="top")),
        hovertemplate="%{y}<br>position %{x:,.0f}<br>mean alt allele frequency %{z:.3f}<extra></extra>"), row=2, col=1)
    spread = [max(bin_af[p][i] for p in POPS) - min(bin_af[p][i] for p in POPS) for i in range(len(centres))]
    fig.add_trace(go.Scatter(x=centres, y=spread, mode="lines", line=dict(color="#1b64be", width=1.5), fill="tozeroy",
                             fillcolor="rgba(37,125,224,0.15)", showlegend=False,
                             hovertemplate="position %{x:,.0f}<br>max difference %{y:.2f}<extra></extra>"), row=3, col=1)
    # Track 4: rolling concordance.
    correct, masked = site_accuracy(matrix_array, n)
    for method in ("beagle", "naive"):
        values = [c / m if m else None for c, m in zip(correct[method], masked)]
        smooth = rolling([v or 0 for v in values], masked, ROLLING_SITES)
        fig.add_trace(go.Scatter(x=pos, y=smooth, mode="lines", name=METHOD_LABEL[method],
                                 line=dict(color=METHOD_COLOR[method], width=2),
                                 hovertemplate=f"{METHOD_LABEL[method]}<br>position %{{x:,}}<br>concordance %{{y:.3f}}<extra></extra>"),
                      row=4, col=1)
    typed_pos = [p for p, s in zip(pos, sites) if s["typed"] == "1"]
    fig.add_trace(go.Scatter(x=typed_pos, y=[0.0] * len(typed_pos), mode="markers", name="Array sites (typed)",
                             marker=dict(symbol="line-ns", size=9, color=INK2, line=dict(width=1, color=INK2)),
                             hovertemplate="typed site at %{x:,}<extra></extra>"), row=4, col=1)
    layout_defaults(fig, 860)
    fig.update_yaxes(title_text="-log10 p", row=1, col=1)
    fig.update_yaxes(title_text="difference", range=[0, 1], row=3, col=1)
    fig.update_yaxes(title_text="concordance", range=[0, 1.02], row=4, col=1)
    fig.update_xaxes(title_text=f"Position on chromosome {sites[0]['chrom'] if sites else ''} (GRCh38)", tickformat=",d", row=4, col=1)
    fig.update_layout(legend=dict(orientation="h", yanchor="bottom", y=1.04, x=0))
    for ann in fig.layout.annotations:
        ann.update(x=0, xanchor="left", font=dict(size=12, color=INK2))
    return fig


def window_indices(sites, traits):
    n = len(sites)
    centre = n // 2
    best = None
    for t in traits:
        try:
            p = float(t["p_value"])
        except ValueError:
            continue
        if best is None or p < best[0]:
            best = (p, int(t["pos"]))
    if best:
        centre = min(range(n), key=lambda i: abs(int(sites[i]["pos"]) - best[1]))
    lo = max(0, min(centre - WINDOW_SITES // 2, n - WINDOW_SITES))
    return lo, min(n, lo + WINDOW_SITES)


def ordered_samples(matrix):
    return sorted(matrix.values(), key=lambda r: (POPS.index(r["superpopulation"]), r["sample"]))


def genotype_figure(sites, matrix, lo, hi):
    rows = ordered_samples(matrix)
    pos = [int(s["pos"]) for s in sites[lo:hi]]
    z = [[int(c) for c in r["truth"][lo:hi]] for r in rows]
    names = [r["sample"] for r in rows]
    fig = make_subplots(rows=1, cols=2, column_widths=[0.02, 0.98], shared_yaxes=True, horizontal_spacing=0.004)
    fig.add_trace(go.Heatmap(x=[0], y=names, z=[[POPS.index(r["superpopulation"])] for r in rows],
                             colorscale=stepped_scale([POP_COLOR[p] for p in POPS]), zmin=-0.5, zmax=len(POPS) - 0.5,
                             showscale=False, text=[[r["superpopulation"]] for r in rows],
                             hovertemplate="%{y}<br>%{text}<extra></extra>"), row=1, col=1)
    fig.add_trace(go.Heatmap(x=pos, y=names, z=z, colorscale=stepped_scale(GENOTYPE_COLOR), zmin=-0.5,
                             zmax=2.5, showscale=False, xgap=0, ygap=0,
                             hovertemplate="%{y}<br>position %{x:,}<br>alternate alleles: %{z}<extra></extra>"), row=1, col=2)
    legend_swatches(fig, [(g, c) for g, c in zip(GENOTYPE_LABEL, GENOTYPE_COLOR)] +
                    [(p, POP_COLOR[p]) for p in POPS])
    layout_defaults(fig, 640)
    fig.update_yaxes(autorange="reversed", showticklabels=False, showgrid=False)
    fig.update_xaxes(showticklabels=False, row=1, col=1)
    fig.update_xaxes(title_text="Position (GRCh38); one column per variant", tickformat=",d", row=1, col=2)
    fig.update_yaxes(title_text="Samples, grouped by super-population", row=1, col=1)
    return fig


def imputation_figure(sites, matrices, lo, hi):
    names_rows = ordered_samples(next(iter(matrices.values())))
    names = [r["sample"] for r in names_rows]
    pos = [int(s["pos"]) for s in sites[lo:hi]]
    labels = ["observed 0/0", "observed 0/1", "observed 1/1", "imputed: correct", "imputed: wrong"]
    colors = GENOTYPE_COLOR + [IMPUTED_OK, IMPUTED_BAD]
    fig = make_subplots(rows=1, cols=2, column_widths=[0.02, 0.98], shared_yaxes=True, horizontal_spacing=0.004)
    fig.add_trace(go.Heatmap(x=[0], y=names, z=[[POPS.index(r["superpopulation"])] for r in names_rows],
                             colorscale=stepped_scale([POP_COLOR[p] for p in POPS]), zmin=-0.5, zmax=len(POPS) - 0.5,
                             showscale=False, text=[[r["superpopulation"]] for r in names_rows],
                             hovertemplate="%{y}<br>%{text}<extra></extra>"), row=1, col=1)
    scenarios = [s for s in ("random", "array") if s in matrices]
    for k, scenario in enumerate(scenarios):
        z, text = [], []
        for r in names_rows:
            row = matrices[scenario][r["sample"]]
            codes = []
            for j in range(lo, hi):
                if row["observed"][j] != ".":
                    codes.append(int(row["observed"][j]))
                else:
                    codes.append(3 if row["beagle"][j] == row["truth"][j] else 4)
            z.append(codes)
            text.append([SHORT_LABEL[c] for c in codes])
        fig.add_trace(go.Heatmap(x=pos, y=names, z=z, text=text, colorscale=stepped_scale(colors), zmin=-0.5, zmax=4.5,
                                 showscale=False, visible=(k == 0),
                                 hovertemplate="%{y}<br>position %{x:,}<br>%{text}<extra></extra>"), row=1, col=2)
    legend_swatches(fig, list(zip(labels, colors)) + [(p, POP_COLOR[p]) for p in POPS])
    buttons = []
    for k, scenario in enumerate(scenarios):
        visible = [True] + [i == k for i in range(len(scenarios))] + [True] * (len(labels) + len(POPS))
        buttons.append(dict(label=SCENARIO_LABEL[scenario], method="update", args=[{"visible": visible}]))
    layout_defaults(fig, 640)
    fig.update_layout(updatemenus=[dict(type="buttons", direction="right", x=0, xanchor="left", y=1.19, yanchor="bottom", buttons=buttons)])
    fig.update_yaxes(autorange="reversed", showticklabels=False, showgrid=False)
    fig.update_xaxes(showticklabels=False, row=1, col=1)
    fig.update_xaxes(title_text="Position (GRCh38); one column per variant", tickformat=",d", row=1, col=2)
    fig.update_yaxes(title_text="Samples, grouped by super-population", row=1, col=1)
    return fig


def accuracy_figures(region, tables):
    maf_fig = make_subplots(rows=2, cols=2, shared_xaxes=True, vertical_spacing=0.12,
                            subplot_titles=[SCENARIO_LABEL[s] for s in ("random", "array")] + ["", ""])
    pop_fig = make_subplots(rows=2, cols=2, shared_xaxes=True, vertical_spacing=0.12,
                            subplot_titles=[SCENARIO_LABEL[s] for s in ("random", "array")] + ["", ""])
    for col, scenario in enumerate(("random", "array"), start=1):
        for fig, key, order, field in ((maf_fig, "maf", MAF_BINS, "maf_bin"), (pop_fig, "pop", POPS, "superpopulation")):
            rows = tables.get((region, scenario, key), [])
            for method in ("beagle", "naive"):
                for row_i, metric in enumerate(("concordance", "dosage_r2"), start=1):
                    values = {r[field]: r[metric] for r in rows if r["method"] == method}
                    y = [None if values.get(o, "NA") == "NA" else float(values[o]) for o in order]
                    fig.add_trace(go.Bar(
                        x=order, y=y, name=METHOD_LABEL[method], legendgroup=method,
                        showlegend=(col == 1 and row_i == 1), marker=dict(color=METHOD_COLOR[method]),
                        text=[None if v is None else f"{v:.2f}" for v in y] if (method == "naive" and metric == "dosage_r2") else None,
                        textposition="outside", textfont=dict(color=INK2, size=11),
                        hovertemplate=f"{METHOD_LABEL[method]}<br>%{{x}}<br>{metric.replace('_', ' ')} %{{y:.3f}}<extra></extra>"),
                        row=row_i, col=col)
    for fig, xtitle in ((maf_fig, "Minor allele frequency bin (reference panel)"), (pop_fig, "Super-population")):
        layout_defaults(fig, 560)
        fig.update_layout(barmode="group", bargap=0.35, bargroupgap=0.08,
                          legend=dict(orientation="h", yanchor="bottom", y=1.14, x=0, font=dict(color=INK2)))
        fig.update_yaxes(range=[0, 1.02], row=1, title_text="Genotype concordance")
        fig.update_yaxes(range=[0, 1.02], row=2, title_text="Dosage r²")
        fig.update_xaxes(title_text=xtitle, row=2)
        for ann in fig.layout.annotations:
            ann.update(x=ann.x, font=dict(size=12, color=INK2))
    return maf_fig, pop_fig


def verdict(checks):
    ok = all(c[1] for c in checks)
    rows = "".join(
        f"<tr><td class='icon {'ok' if passed else 'bad'}'>{'&#10003;' if passed else '&#10007;'}</td>"
        f"<td>{html.escape(text)}</td><td class='muted'>{html.escape(detail)}</td></tr>" for text, passed, detail in checks)
    return ok, rows


def build(args):
    regions = {r["id"]: r for r in read_tsv_csv(args.regions)}
    traits_all = read_tsv(args.traits) if args.traits and os.path.exists(args.traits) else []
    qc = by_prefix(f"{args.indir}/*.qc_summary.tsv")
    split = by_prefix(f"{args.indir}/*.split_summary.tsv")
    mask = by_prefix(f"{args.indir}/*.mask_summary.tsv")
    sites_f = by_prefix(f"{args.indir}/*.sites.tsv")
    matrix_f = by_prefix(f"{args.indir}/*.matrix.tsv.gz")
    tables = {}
    for key, pattern in (("maf", "accuracy_by_maf"), ("pop", "accuracy_by_population"), ("overall", "accuracy_overall")):
        for (region, scenario), path in by_prefix(f"{args.indir}/*.{pattern}.tsv").items():
            tables[(region, scenario, key)] = read_tsv(path)

    checks, summary_rows, sections, nav = [], [], [], []
    for region in regions:
        locus = regions[region].get("locus") or region
        final_variants = int(read_tsv(qc[(region, None)])[-1]["variants"])
        checks.append((f"{locus}: QC leaves enough variants", final_variants >= MIN_FINAL_VARIANTS,
                       f"{final_variants:,} variants after QC (minimum {MIN_FINAL_VARIANTS})"))
        split_rows = read_tsv(split[(region, None)])
        smallest = min(int(r["target"]) for r in split_rows)
        checks.append((f"{locus}: every super-population is in the target set", smallest >= MIN_TARGET_PER_POP,
                       f"smallest target group {smallest} samples (minimum {MIN_TARGET_PER_POP})"))
        for scenario in ("random", "array"):
            overall = {r["method"]: r for r in tables[(region, scenario, "overall")]}
            mrow = read_tsv(mask[(region, scenario)])[0]
            if scenario == "random":
                realised = float(mrow["masked_fraction"])
                checks.append((f"{locus}: masking matches the requested rate", abs(realised - args.mask_fraction) <= MASK_TOLERANCE,
                               f"{realised:.1%} masked (requested {args.mask_fraction:.0%})"))
            conc, r2 = float(overall["beagle"]["concordance"]), float(overall["beagle"]["dosage_r2"])
            checks.append((f"{locus}, {SCENARIO_LABEL[scenario]}: Beagle concordance", conc >= MIN_CONCORDANCE,
                           f"{conc:.1%} (minimum {MIN_CONCORDANCE:.0%})"))
            checks.append((f"{locus}, {SCENARIO_LABEL[scenario]}: Beagle dosage r²", r2 >= MIN_DOSAGE_R2,
                           f"{r2:.3f} (minimum {MIN_DOSAGE_R2})"))
            bins = {(r["method"], r["maf_bin"]): float(r["concordance"]) for r in tables[(region, scenario, "maf")]}
            worse = [b for b in MAF_BINS if bins[("beagle", b)] < bins[("naive", b)]]
            checks.append((f"{locus}, {SCENARIO_LABEL[scenario]}: Beagle beats the naive baseline in every MAF bin",
                           not worse, "yes" if not worse else "not in: " + ", ".join(worse)))
            for method in ("beagle", "naive"):
                summary_rows.append((locus, SCENARIO_LABEL[scenario], METHOD_LABEL[method], overall[method]["masked_cells"],
                                     overall[method]["concordance"], overall[method]["dosage_r2"]))

        sites = read_tsv(sites_f[(region, "random")])
        typed = {s["pos"]: s["typed"] for s in read_tsv(sites_f[(region, "array")])}
        for s in sites:
            s["typed"] = typed[s["pos"]]
        matrices = {sc: load_matrix(matrix_f[(region, sc)]) for sc in ("random", "array")}
        traits = [t for t in traits_all if t["region"] == region]
        lo, hi = window_indices(sites, traits)
        maf_fig, pop_fig = accuracy_figures(region, tables)
        figures = [
            ("map", locus_map(region, locus, sites, traits, matrices["array"])),
            ("genotypes", genotype_figure(sites, matrices["random"], lo, hi)),
            ("imputation", imputation_figure(sites, matrices, lo, hi)),
            ("accuracy_maf", maf_fig), ("accuracy_pop", pop_fig)]
        atlas_fig, atlas_n, atlas_unplaced = trait_atlas(sites, traits)
        if atlas_fig is not None:
            figures.append(("atlas", atlas_fig))
        divs = {name: fig.to_html(full_html=False, include_plotlyjs=False, div_id=f"{region}-{name}",
                                  config={"displaylogo": False, "responsive": True}) for name, fig in figures}
        nav.append((region, locus))
        sections.append(section_html(region, locus, regions[region], sites, traits, divs, lo, hi, len(matrices['random']),
                                     (atlas_n, atlas_unplaced)))

    ok, check_rows = verdict(checks)
    summary_html = "".join(
        f"<tr><td>{html.escape(a)}</td><td>{html.escape(b)}</td><td>{html.escape(c)}</td><td class='num'>{int(d):,}</td>"
        f"<td class='num'>{float(e):.2%}</td><td class='num'>{float(f):.3f}</td></tr>" for a, b, c, d, e, f in summary_rows)
    with open(args.summary_out, "w") as out:
        out.write("locus\tscenario\tmethod\tmasked_cells\tconcordance\tdosage_r2\n")
        for row in summary_rows:
            out.write("\t".join(row) + "\n")
    page = PAGE.format(
        plotly_js=get_plotlyjs(), verdict_class="pass" if ok else "fail", verdict_class_icon="&#10003;" if ok else "&#10007;",
        verdict_text="Pipeline run passed all quality checks" if ok else "Some quality checks failed",
        check_rows=check_rows, summary_rows=summary_html,
        tabs="".join(f"<button class='tab{' active' if i == 0 else ''}' data-target='{r}'>{html.escape(l)}</button>"
                     for i, (r, l) in enumerate(nav)),
        versions="".join(f"<tr><td>{html.escape(t)}</td><td>{html.escape(v)}</td><td class='muted'>{html.escape(p)}</td></tr>"
                         for t, v, p in (read_versions(args.versions_dir) if args.versions_dir else [])),
        sections="".join(sections), pop_legend="".join(
            f"<span class='chip'><i style='background:{POP_COLOR[p]}'></i>{p}</span>" for p in POPS))
    with open(args.out, "w") as out:
        out.write(page)


def read_versions(directory):
    rows = set()
    for path in sorted(glob.glob(f"{directory}/*")):
        process = None
        with open(path) as handle:
            for line in handle:
                header = line.strip().startswith('"') and line.rstrip().endswith('":')
                if header:
                    process = line.strip().strip(":").strip('"').split(":")[-1]
                elif process and ":" in line and line.startswith(" "):
                    tool, _, version = line.strip().partition(":")
                    rows.add((tool, version.strip(), process))
    return sorted(rows)


def read_tsv_csv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


MAX_ATLAS_PER_CATEGORY = 5


def effect_allele_frequencies(site, effect):
    """Per-population frequency of the effect allele, or None when it is neither REF nor ALT."""
    if effect == site["alt"]:
        return {p: float(site[f"af_{p}"]) for p in POPS}
    if effect == site["ref"]:
        return {p: 1.0 - float(site[f"af_{p}"]) for p in POPS}
    return None


def trait_atlas(sites, traits):
    """Lead variants per trait category: effect-allele frequency in each super-population next to the evidence.

    Returns (figure, n_listed, n_unplaced) where unplaced counts distinct variants that could not be shown
    (absent from the QC-filtered panel or effect allele not matching REF/ALT).
    """
    by_pos = {int(s["pos"]): s for s in sites}
    best = {}
    unplaced = set()
    for t in traits:
        try:
            pval = float(t["p_value"])
        except ValueError:
            continue
        site = by_pos.get(int(t["pos"]))
        freqs = effect_allele_frequencies(site, t["effect_allele"]) if site else None
        if freqs is None:
            unplaced.add(t["rsid"] or t["pos"])
            continue
        key = (t["category"], t["rsid"])
        if key not in best or pval < best[key][0]:
            best[key] = (pval, t, freqs)
    rows = []
    for category in CATEGORY_COLOR:
        picked = sorted((v for k, v in best.items() if k[0] == category), key=lambda v: v[0])[:MAX_ATLAS_PER_CATEGORY]
        rows += [(category, *v) for v in picked]
    if not rows:
        return None, 0, len(unplaced)
    labels = []
    for category, pval, t, _ in rows:
        gene = t["mapped_genes"].split(",")[0] if t["mapped_genes"] else ""
        trait = t["trait"] if len(t["trait"]) <= 34 else t["trait"][:33] + "…"
        labels.append(f"{t['rsid']} · {gene} · {trait}" if gene else f"{t['rsid']} · {trait}")
    ypos = list(range(len(rows) - 1, -1, -1))
    fig = make_subplots(rows=1, cols=2, shared_yaxes=True, column_widths=[0.68, 0.32], horizontal_spacing=0.02)
    for population in POPS:
        fig.add_trace(go.Scatter(
            x=[r[3][population] for r in rows], y=ypos, mode="markers", name=population, legendgroup=population,
            marker=dict(size=13, color=POP_COLOR[population], line=dict(color="white", width=2)),
            customdata=[[r[2]["trait"], r[2]["reported_trait"], r[2]["effect_allele"], r[2]["pubmed_id"]] for r in rows],
            hovertemplate=(f"<b>{population}</b>: effect allele frequency %{{x:.2f}}<br>%{{customdata[0]}}"
                           "<br>reported as: %{customdata[1]}<br>effect allele %{customdata[2]} · PMID %{customdata[3]}<extra></extra>")),
            row=1, col=1)
    # Range per variant: a thin line from the lowest to the highest population frequency.
    for y, r in zip(ypos, rows):
        values = list(r[3].values())
        fig.add_trace(go.Scatter(x=[min(values), max(values)], y=[y, y], mode="lines", hoverinfo="skip", showlegend=False,
                                 line=dict(color="#c2c2c2", width=3)), row=1, col=1)
    fig.add_trace(go.Bar(
        x=[min(-math.log10(max(r[1], 1e-300)), 60) for r in rows], y=ypos, orientation="h", showlegend=False,
        marker=dict(color="#6b6b6b"), width=0.55,
        customdata=[[r[0], r[2]["trait"], r[1]] for r in rows],
        hovertemplate="%{customdata[0]}<br>%{customdata[1]}<br>p = %{customdata[2]:.1e}<extra></extra>"), row=1, col=2)
    layout_defaults(fig, max(320, 34 * len(rows) + 150))
    # Category names to the right of each block of rows; dots keep the population colours, bars stay neutral.
    for category in dict.fromkeys(r[0] for r in rows):
        ys = [y for y, r in zip(ypos, rows) if r[0] == category]
        fig.add_annotation(xref="paper", x=1.0, xanchor="left", yref="y", y=sum(ys) / len(ys), showarrow=False,
                           text=f"<b>{html.escape(category)}</b>", font=dict(size=12, color=INK), align="left")
        if min(ys) > 0:
            fig.add_hline(y=min(ys) - 0.5, line=dict(color="#c2c2c2", width=1, dash="dot"), row=1, col="all")
    fig.update_layout(margin=dict(l=330, r=170, t=70, b=50), bargap=0.3,
                      legend=dict(orientation="h", yanchor="bottom", y=1.04, x=0, font=dict(color=INK2)))
    fig.update_yaxes(tickmode="array", tickvals=ypos, ticktext=labels, row=1, col=1, showgrid=True, gridcolor=GRID)
    fig.update_yaxes(showticklabels=False, row=1, col=2)
    fig.update_xaxes(range=[-0.02, 1.02], title_text="Effect-allele frequency in the reference panel", row=1, col=1)
    fig.update_xaxes(title_text="-log10 p (reported)", row=1, col=2)
    return fig, len(rows), len(unplaced)


def trait_table(traits):
    if not traits:
        return "<p class='muted'>No reported associations in this window.</p>"
    grouped = defaultdict(list)
    for t in traits:
        grouped[t["category"]].append(t)
    out = []
    for category, items in sorted(grouped.items(), key=lambda kv: -len(kv[1])):
        best = {}
        for t in items:
            key = (t["rsid"], t["trait"])
            if key not in best or float(t["p_value"] or 1) < float(best[key]["p_value"] or 1):
                best[key] = t
        top = sorted(best.values(), key=lambda t: float(t["p_value"] or 1))[:6]
        color = CATEGORY_COLOR.get(category, CATEGORY_COLOR["Other"])
        rows = "".join(
            f"<tr><td>{html.escape(t['rsid'] or '-')}</td><td class='num'>{int(t['pos']):,}</td><td>{html.escape(t['mapped_genes'])}</td>"
            f"<td>{html.escape(t['trait'])}</td><td class='num'>{float(t['p_value']):.1e}</td>"
            f"<td><a href='https://pubmed.ncbi.nlm.nih.gov/{t['pubmed_id']}/' target='_blank' rel='noopener'>{t['pubmed_id']}</a></td></tr>"
            for t in top)
        out.append(f"<h4><i class='dot' style='background:{color}'></i>{html.escape(category)} "
                   f"<span class='muted'>{len(best)} reported associations, strongest {len(top)} shown</span></h4>"
                   f"<table><thead><tr><th>Variant</th><th>Position</th><th>Gene</th><th>Trait</th><th>p-value</th><th>PMID</th></tr></thead>"
                   f"<tbody>{rows}</tbody></table>")
    return "".join(out)


def section_html(region, locus, region_row, sites, traits, divs, lo, hi, n_samples, atlas_counts):
    start, end = int(region_row["start"]), int(region_row["end"])
    window = f"{int(sites[lo]['pos']):,} - {int(sites[hi - 1]['pos']):,}"
    return f"""
<section class="locus" id="{region}" data-region="{region}">
  <h2>{html.escape(locus)} <span class="muted">{html.escape(region_row['chr'])}:{start:,}-{end:,} &middot; {len(sites):,} variants after QC</span></h2>
  <h3>Locus map</h3>
  <p class="lead">Three views of the same {(end - start) / 1e6:.0f} Mb window on one position axis: where published studies report associations
  with diet, coffee, alcohol, sleep or taste traits; how the alternate allele frequency differs between super-populations;
  and where along the locus Beagle recovers the hidden genotypes well or badly.</p>
  {divs['map']}
  <h3>Genotype matrix</h3>
  <p class="lead">{WINDOW_SITES} consecutive variants ({window}) centred on the strongest reported association, for the {n_samples} target samples.
  Rows are samples grouped by super-population; the coloured bar on the left marks the group.</p>
  {divs['genotypes']}
  <h3>Imputation view</h3>
  <p class="lead">The same matrix after hiding genotypes. Green cells were hidden and recovered correctly by Beagle, red cells were hidden and wrong;
  blue cells were observed. Switch scenario with the buttons.</p>
  {divs['imputation']}
  <h3>Accuracy</h3>
  <p class="lead">Computed only on the hidden cells, against the true genotypes. Concordance is the fraction of identical genotype calls; dosage r&sup2;
  is the squared correlation between imputed and true allele dosage. The naive baseline fills each hidden call with the major-allele homozygote
  (PLINK <code>--fill-missing-a2</code>); it is not imputation and shows what is gained by using a reference panel.</p>
  {divs['accuracy_maf']}
  {divs['accuracy_pop']}
  <h3>Who carries the trait-associated allele?</h3>
  <p class="lead">Each row is a variant with a published association, grouped by trait category (bar colour on the right) and ordered by evidence.
  Dots show how common the reported effect allele is in each super-population; a long grey span means the allele is common in some
  ancestries and rare in others, which is why association results do not transfer evenly between populations.
  {atlas_counts[0]} variants shown{f"; {atlas_counts[1]} more could not be placed (filtered out by QC or allele mismatch)" if atlas_counts[1] else ""}.
  Frequencies describe populations, not individuals, and the associations are tendencies, not diagnoses.</p>
  {divs.get('atlas', '')}
  <h3>Reported associations in this window</h3>
  <p class="lead">From the GWAS Catalog. Associations describe statistical tendencies in populations, such as how much coffee people report drinking,
  not what an individual can or cannot do.</p>
  {trait_table(traits)}
</section>"""


PAGE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>allelo genotype report</title>
<style>
:root{{--ink:#191919;--ink2:#666;--grid:#e7e7e7;--plane:#f9f9f9;--blue:#257de0;--ok:#006c10;--bad:#b42323}}
*{{box-sizing:border-box}} body{{margin:0;background:var(--plane);color:var(--ink);font:15px/1.5 Inter,system-ui,-apple-system,Segoe UI,sans-serif}}
header,main{{max-width:1180px;margin:0 auto;padding:0 24px}} header{{padding-top:32px}}
h1{{font-size:28px;margin:0 0 4px;letter-spacing:-.01em}} h2{{font-size:22px;margin:36px 0 4px}} h3{{font-size:16px;margin:30px 0 4px}} h4{{font-size:14px;margin:18px 0 6px}}
.sub{{color:var(--ink2);margin:0 0 20px}} .muted{{color:var(--ink2);font-weight:400;font-size:.85em}}
.card{{background:#fff;border:1px solid rgba(11,11,11,.1);border-radius:10px;padding:18px 20px;margin:14px 0}}
.verdict{{display:flex;align-items:center;gap:12px;font-size:18px;font-weight:600}}
.verdict .badge{{width:30px;height:30px;border-radius:50%;color:#fff;display:flex;align-items:center;justify-content:center;font-size:18px}}
.pass .badge{{background:#0aac23}} .fail .badge{{background:#dc3c3d}}
table{{border-collapse:collapse;width:100%;font-size:13px}} th{{text-align:left;color:var(--ink2);font-weight:600;border-bottom:1px solid var(--grid);padding:6px 8px}}
td{{padding:6px 8px;border-bottom:1px solid var(--grid);vertical-align:top}} td.num,th.num{{text-align:right;font-variant-numeric:tabular-nums}}
td.icon{{width:28px;font-weight:700}} td.ok{{color:var(--ok)}} td.bad{{color:var(--bad)}}
details summary{{cursor:pointer;color:var(--ink2);margin-top:8px}}
.tabs{{display:flex;gap:6px;margin:22px 0 0;border-bottom:1px solid var(--grid)}}
.tab{{border:0;background:none;padding:10px 16px;font:inherit;font-weight:600;color:var(--ink2);cursor:pointer;border-bottom:3px solid transparent}}
.tab.active{{color:var(--ink);border-bottom-color:var(--blue)}} .tab:focus-visible{{outline:2px solid var(--blue)}}
.locus{{display:none;background:#fff;border:1px solid rgba(11,11,11,.1);border-radius:10px;padding:8px 22px 24px;margin:0 0 40px}} .locus.active{{display:block}}
.lead{{color:var(--ink2);max-width:880px;margin:0 0 8px}} .chip{{display:inline-flex;align-items:center;gap:5px;margin-right:12px;font-size:13px;color:var(--ink2)}}
.chip i,.dot{{display:inline-block;width:11px;height:11px;border-radius:3px}} .dot{{margin-right:7px}}
a{{color:#1b64be}} code{{background:#f1f1f1;padding:1px 5px;border-radius:4px}}
footer{{max-width:1180px;margin:0 auto;padding:0 24px 48px;color:var(--ink2);font-size:13px}}
</style><script>{plotly_js}</script></head><body>
<header>
  <h1>allelo genotype report</h1>
  <p class="sub">Imputation validation on three trait-associated loci of the 1000 Genomes high-coverage panel (GRCh38).</p>
  <div class="card"><div class="verdict {verdict_class}"><span class="badge">{verdict_class_icon}</span>{verdict_text}</div>
  <details><summary>Show the individual checks</summary><table><tbody>{check_rows}</tbody></table></details></div>
  <div class="card"><table><thead><tr><th>Locus</th><th>Scenario</th><th>Method</th><th class="num">Hidden calls</th><th class="num">Concordance</th><th class="num">Dosage r&sup2;</th></tr></thead>
  <tbody>{summary_rows}</tbody></table></div>
  <div class="tabs" role="tablist">{tabs}</div>
</header>
<main>{sections}</main>
<footer><details><summary>Software versions</summary><table><thead><tr><th>Tool</th><th>Version</th><th>Run by</th></tr></thead><tbody>{versions}</tbody></table></details><br>
Super-populations: {pop_legend}<br>
Educational use only; associations are population-level tendencies, not medical or dietary advice.
Data: 1000 Genomes Project (high-coverage phased panel), GWAS Catalog (EMBL-EBI), Beagle genetic maps. Tools: Beagle 5.4, PLINK 2, PLINK 1.9, bcftools.</footer>
<script>
const tabs=document.querySelectorAll('.tab'), loci=document.querySelectorAll('.locus');
function show(id){{tabs.forEach(t=>t.classList.toggle('active',t.dataset.target===id));
 loci.forEach(l=>l.classList.toggle('active',l.dataset.region===id));
 document.querySelectorAll('#'+id+' .plotly-graph-div').forEach(g=>Plotly.Plots.resize(g));}}
tabs.forEach(t=>t.addEventListener('click',()=>show(t.dataset.target)));
if(tabs.length) show(tabs[0].dataset.target);
</script></body></html>"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--indir", default=".")
    parser.add_argument("--regions", required=True)
    parser.add_argument("--traits")
    parser.add_argument("--versions-dir")
    parser.add_argument("--mask-fraction", type=float, default=0.10)
    parser.add_argument("--out", default="allelo_report.html")
    parser.add_argument("--summary-out", default="accuracy_summary.tsv")
    args = parser.parse_args()
    build(args)


if __name__ == "__main__":
    main()
