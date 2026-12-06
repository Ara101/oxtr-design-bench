"""Build a "ranked 14 ways" figure from a combos.json.

    python -m oxtr_design_bench.triage.combos --out out/combos
    python tools/make_combos_figure.py out/combos/combos.json docs/figures/ranking-combos.svg

    python -m oxtr_design_bench.triage.combos --pool generated --out out/combos_generated
    python tools/make_combos_figure.py out/combos_generated/combos.json \
        docs/figures/ranking-combos-generated.svg

Every number and every word that names the set of 50 is read from combos.json, so
the title always says which population the 50 came from. One row per ranking; each
row is the same 50 molecules ordered by that ranking. Molecules a ranking cannot
tell apart share one wide bar. Grey outlined cells abstained. A row whose procedure
cannot be run on this population (the legacy composite, where none was ever
computed) says so in words instead of showing bars.
"""
import json
import sys
from xml.sax.saxutils import escape

src, out = sys.argv[1:3]
doc = json.load(open(src))
combos = doc["combos"]
n = doc["n_candidates"]
is_released = doc.get("pool", "released50") == "released50"
noun = "candidates" if is_released else "molecules"
title = f'{doc.get("title", f"Same {n} candidates")}, ranked {len(combos)} ways'
population = doc.get("population", "")
legacy_source = doc.get("legacy_source", "reconstructed legacy composite")

LEFT, STEP, W = 318.0, 8.3, 7.1
ROW0, ROWH, CELLH = 118.0, 33.0, 17.0
width = 900
height = int(ROW0 + ROWH * len(combos) + 74)
right1 = LEFT + n * STEP + 62          # "tied at rank 1" column
right2 = right1 + 62                   # "rho vs legacy" column


def klass(c):
    if c["key"] == "C01":
        return "legacy"
    if c["key"] == "C02":
        return "main"
    return "new"


rows = []
for k, c in enumerate(combos):
    y = ROW0 + k * ROWH
    ranks = c["rank"]
    ranked = sorted((i for i in ranks if ranks[i] is not None),
                    key=lambda i: (ranks[i], i))
    groups, cur = [], []
    for i in ranked:
        if cur and ranks[i] != ranks[cur[-1]]:
            groups.append(cur)
            cur = []
        cur.append(i)
    if cur:
        groups.append(cur)
    x = LEFT
    parts = []
    unavailable = c.get("extra", {}).get("unavailable")
    if unavailable:
        parts.append(f'<text class="t2" x="{LEFT:.1f}" y="{y + 13:.1f}" '
                     f'font-size="12" font-style="italic">not available: no legacy '
                     f'composite was ever run on this population</text>')
    for g in groups:
        w = len(g) * STEP - (STEP - W)
        parts.append(f'<rect class="{klass(c)}" x="{x:.1f}" y="{y:.1f}" '
                     f'width="{w:.1f}" height="{CELLH}" rx="3"/>')
        x += len(g) * STEP
    for _ in c["abstained"]:
        parts.append(f'<rect class="abst" x="{x:.1f}" y="{y:.1f}" width="{W}" '
                     f'height="{CELLH}" rx="3"/>')
        x += STEP
    rho = c["spearman_vs_legacy"]
    rho_t = "n/a" if rho is None else f"{rho:+.2f}".replace("-", "−")
    if c["key"] == "C01":
        rho_t = "n/a" if unavailable else "ref."
    tied = "n/a" if unavailable else c["n_tied_top"]
    label = f'{c["key"]}  {c["label"]}'
    weight = "650" if c["baseline"] else "500"
    rows.append(
        f'<text class="t1" x="36" y="{y + 13:.1f}" font-size="12.5" '
        f'font-weight="{weight}">{label}</text>\n' + "\n".join(parts) +
        f'\n<text class="t1" x="{right1:.1f}" y="{y + 13:.1f}" font-size="12.5" '
        f'text-anchor="end">{tied}</text>'
        f'\n<text class="t1" x="{right2:.1f}" y="{y + 13:.1f}" font-size="12.5" '
        f'text-anchor="end">{rho_t}</text>')

n_abst = len(doc["drugbank_domain_abstentions"])
leg = combos[0]
no_legacy = bool(leg.get("extra", {}).get("unavailable"))
main_row = combos[1]
if no_legacy:
    leg_desc = ("No legacy composite exists for this population, so no row can be "
                "compared with it. ")
elif leg["n_distinct"] == n:
    leg_desc = f"The legacy composite separates all {n}. "
else:
    leg_desc = ""
if is_released:
    pop_line = f"Selected as {population}."
else:
    pop_line = (f"Drawn uniformly at random (seed 20261205) from {population}, "
                f"after the released 50 were removed.")
if no_legacy:
    rho_line = ("No legacy composite exists for this population, so the correlation "
                "with it is not shown.")
else:
    leg_name = ("reconstructed legacy composite"
                if legacy_source.startswith("reconstructed") else legacy_source)
    rho_line = f"\u03c1 is the tie-aware Spearman correlation with C01, the {leg_name}."
undefined = [] if no_legacy else [
    c["key"] for c in combos[1:]
    if c["spearman_vs_legacy"] is None and c["n_ranked"] > 0]
foot = [f"No measured OXTR activity exists for these {noun}, so no row is shown to be "
        f"better. {n_abst} {'sits' if n_abst == 1 else 'sit'} outside the DrugBank "
        f"domain.",
        rho_line]
if undefined:
    foot.append(f"n/a: {', '.join(undefined)} ties every molecule, so \u03c1 is "
                f"undefined.")
foot.append(pop_line)
height += 16 * (len(foot) - 2)
foot_svg = "\n".join(
    f'<text class="t2" x="36" y="{height - 10 - 16 * (len(foot) - 1 - k)}" '
    f'font-size="11.5">{escape(line)}</text>' for k, line in enumerate(foot))
hair_y = height - 10 - 16 * (len(foot) - 1) - 20
svg = f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" role="img" aria-labelledby="ttl desc">
<title id="ttl">{escape(title)}</title>
<desc id="desc">{len(combos)} ranking procedures applied to the same {n} {noun}, which are {escape(population)}. Each row orders them by one procedure; {noun} a procedure cannot tell apart share one wide bar. {escape(leg_desc)}The main-branch evidence-tiered ranking leaves {main_row["n_tied_top"]} tied at rank 1. No measured OXTR activity exists for these {noun}, so no row is shown to be better.</desc>
<style>
  .surface {{ fill: #ffffff; }}
  .ring    {{ fill: none; stroke: rgba(11,11,11,0.10); }}
  .t1      {{ fill: #191919; }}
  .t2      {{ fill: #666666; }}
  .legacy  {{ fill: #257de0; }}
  .main    {{ fill: #00b894; }}
  .new     {{ fill: #b86e00; }}
  .abst    {{ fill: none; stroke: #8a8a8a; stroke-width: 1.2; stroke-dasharray: 2 2; }}
  .hair    {{ stroke: #e7e7e7; }}
  @media (prefers-color-scheme: dark) {{
    .surface {{ fill: #161616; }}
    .ring    {{ stroke: rgba(255,255,255,0.12); }}
    .t1      {{ fill: #ececec; }}
    .t2      {{ fill: #a0a0a0; }}
    .legacy  {{ fill: #338ced; }}
    .main    {{ fill: #1fcfa8; }}
    .new     {{ fill: #e0a040; }}
    .abst    {{ stroke: #888888; }}
    .hair    {{ stroke: #303030; }}
  }}
</style>
<rect class="surface" x="0" y="0" width="{width}" height="{height}" rx="10"/>
<rect class="ring" x="0.5" y="0.5" width="{width - 1}" height="{height - 1}" rx="10"/>
<text class="t1" x="36" y="44" font-size="18.5" font-weight="650">{escape(title)}</text>
<text class="t2" x="36" y="66" font-size="13">Each row orders the same {n} {noun} by one procedure. A wide bar is a group it cannot tell apart.</text>
<rect class="legacy" x="36" y="80" width="11" height="11" rx="2.5"/>
<text class="t2" x="53" y="90" font-size="12">Legacy composite</text>
<rect class="main" x="170" y="80" width="11" height="11" rx="2.5"/>
<text class="t2" x="187" y="90" font-size="12">Evidence-tiered (main)</text>
<rect class="new" x="340" y="80" width="11" height="11" rx="2.5"/>
<text class="t2" x="357" y="90" font-size="12">New combinations</text>
<rect class="abst" x="490" y="80" width="11" height="11" rx="2.5"/>
<text class="t2" x="507" y="90" font-size="12">Abstained (outside DrugBank domain)</text>
<text class="t2" x="{right1:.1f}" y="{ROW0 - 21:.1f}" font-size="11" text-anchor="end">tied at</text>
<text class="t2" x="{right1:.1f}" y="{ROW0 - 8:.1f}" font-size="11" text-anchor="end">rank 1</text>
<text class="t2" x="{right2:.1f}" y="{ROW0 - 21:.1f}" font-size="11" text-anchor="end">&#x3C1; vs</text>
<text class="t2" x="{right2:.1f}" y="{ROW0 - 8:.1f}" font-size="11" text-anchor="end">legacy</text>
<text class="t2" x="{LEFT:.1f}" y="{ROW0 - 8:.1f}" font-size="11">rank 1</text>
<text class="t2" x="{LEFT + n * STEP:.1f}" y="{ROW0 - 8:.1f}" font-size="11" text-anchor="end">rank {n}</text>
{chr(10).join(rows)}
<line class="hair" x1="36" y1="{hair_y}" x2="{width - 36}" y2="{hair_y}" stroke-width="1"/>
{foot_svg}
</svg>
'''
open(out, "w", encoding="utf-8").write(svg)
print("wrote", out, len(svg))
