# ALTERNATIVE IMPLEMENTATION -- NOT USED BY THIS REPO'S PIPELINE.
# Builds the two-run three-way figure: main's evidence-tiered run against a run of the
# category-rules alternative. Normally invoked by run_alt.py (`run_alt.py figure`).
# Read alternatives/category_rules/README.md first.
"""Build the alternative's three-way figure from two `compare` runs.

Every number in the figure is read from the runs' comparison.json, not typed in.

  python3 alternatives/category_rules/run_alt.py figure
  # which runs `compare` on this repo (main's ranking) and on the scratch copy with the
  # overlay (the alternative), then calls this script as:
  python3 alternatives/category_rules/make_three_way_figure.py <main comparison.json> \
      <alternative comparison.json> alternatives/category_rules/figures/ranking-comparison-three-way-pipeline.svg

Row 1 (legacy) is always 50 distinct ranks, as on main. Rows 2 and 3 draw one merged
bar for the molecules tied at the top score and one cell per molecule below it.
"""
import collections
import json
import sys

main_json, branch_json, out = sys.argv[1:4]


def load(path):
    d = json.load(open(path))
    ranked = [m["desirability"] for m in d["redesigned"]["molecules"]
              if m["status"] == "ranked"]
    top = max(collections.Counter(ranked).values())
    return {"tied": top, "below": len(ranked) - top,
            "rho": d["comparison"]["spearman_rho"],
            "in_domain": d["applicability"]["joint_in_domain"],
            "n": d["applicability"]["n_queries"]}


A, B = load(main_json), load(branch_json)
assert A["n"] == B["n"] == 50, "figure geometry assumes 50 candidates"
fmt = lambda r: f"{r:+.3f}".replace("-", "\u2212")

STEP = 16.2
W = 14.2
X0 = 36.0
H = 26


def cells(cls, y, n=50, dashed=False):
    rows = []
    for i in range(n):
        x = X0 + i * STEP
        if dashed:
            rows.append(
                f'  <rect class="{cls}" x="{x:.2f}" y="{y}" width="{W}" height="{H}" rx="4"/>'
            )
        else:
            rows.append(
                f'  <rect class="{cls}" x="{x:.2f}" y="{y}" width="{W}" height="{H}" rx="4"/>'
            )
    return "\n".join(rows)


def tiered_cells(cls, y, tied):
    """One merged bar for the tied molecules, then one cell per molecule below."""
    out = [f'  <rect class="{cls}" x="36.0" y="{y}" width="{tied * STEP - 2.0:.2f}" height="26" rx="4"/>']
    for i in range(tied, 50):
        out.append(f'  <rect class="{cls}" x="{X0 + i * STEP:.2f}" y="{y}" width="{W}" height="26" rx="4"/>')
    return "\n".join(out)


svg = f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 570" width="880" height="570" role="img" aria-labelledby="ttl desc">
<title id="ttl">Legacy fixed-weight composite, evidence-tiered ranking and the category-rules alternative, on the same 50 candidates</title>
<desc id="desc">The legacy fixed-weight composite assigns 50 distinct ranks. The evidence-tiered ranking on main leaves {A['tied']} candidates tied at rank 1 because none of the 50 is inside any scoring model's applicability domain; rank agreement with the legacy order is Spearman rho = {A['rho']:.3f}. The third procedure, the category-rules ALTERNATIVE (not this repo's pipeline), ranks on synthetic accessibility alone because the three oral-derived terms are reported and not ranked: {B['tied']} of 50 tie at rank 1 and {B['below']} are ranked below; rank agreement with the legacy order is Spearman rho = {B['rho']:.3f}.</desc>
<style>
  .surface {{ fill: #ffffff; }}
  .ring    {{ fill: none; stroke: rgba(11,11,11,0.10); }}
  .t1      {{ fill: #191919; }}
  .t2      {{ fill: #666666; }}
  .legacy  {{ fill: #257de0; }}
  .newrank {{ fill: #00b894; }}
  .prop    {{ fill: #b86e00; }}
  .propkey {{ fill: #b86e00; }}
  .hair    {{ stroke: #e7e7e7; }}
  text {{ font-family: ui-sans-serif, -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; }}
  @media (prefers-color-scheme: dark) {{
    .surface {{ fill: #191919; }}
    .ring    {{ stroke: rgba(255,255,255,0.10); }}
    .t1      {{ fill: #efefef; }}
    .t2      {{ fill: #9c9c9c; }}
    .legacy  {{ fill: #338ced; }}
    .newrank {{ fill: #00a888; }}
    .prop    {{ fill: #e0a040; }}
    .propkey {{ fill: #e0a040; }}
    .hair    {{ stroke: #303030; }}
  }}
</style>
<rect class="surface" x="0" y="0" width="880" height="570" rx="10"/>
<rect class="ring" x="0.5" y="0.5" width="879" height="569" rx="10"/>

<text class="t1" x="36" y="44" font-size="19" font-weight="650">Same 50 candidates, three ranking procedures</text>
<text class="t2" x="36" y="66" font-size="13.5">Each cell is one candidate, ordered left to right by its rank. All three rows are measured on these candidates.</text>

<rect class="legacy"  x="36"  y="80" width="11" height="11" rx="2.5"/>
<text class="t2" x="53"  y="90" font-size="12.5">Legacy fixed-weight composite</text>
<rect class="newrank" x="250" y="80" width="11" height="11" rx="2.5"/>
<text class="t2" x="267" y="90" font-size="12.5">Evidence-tiered ranking (on main)</text>
<rect class="propkey" x="498" y="80" width="11" height="11" rx="2.5"/>
<text class="t2" x="515" y="90" font-size="12.5">Category-rules ALTERNATIVE (not the pipeline)</text>

<text class="t1" x="36" y="130" font-size="14" font-weight="600">Legacy fixed-weight composite</text>
<text class="t2" x="36" y="149" font-size="12.5">50 distinct ranks. Six predicted properties, weighted and summed.</text>
<g>
{cells("legacy", 160)}
</g>
<text class="t2" x="36" y="205" font-size="11.5">rank 1</text>
<text class="t2" x="844" y="205" font-size="11.5" text-anchor="end">rank 50</text>

<text class="t1" x="36" y="242" font-size="14" font-weight="600">Evidence-tiered ranking</text>
<text class="t2" x="36" y="261" font-size="12.5">Only evidence that holds up may rank. Every affinity prediction was demoted for want of domain support.</text>
<g>
{tiered_cells('newrank', 274.0, A['tied'])}
  <text class="t1" x="36.0" y="319" font-size="12.5" font-weight="650">{A['tied']} tied at rank 1 &#x2014; no ranked objective separates them</text>
  <text class="t2" x="844" y="319" font-size="11.5" text-anchor="end">{A['below']} ranked</text>
</g>

<text class="t1" x="36" y="356" font-size="14" font-weight="600">Category-rules ALTERNATIVE (not the pipeline)</text>
<text class="t2" x="36" y="375" font-size="12.5">Only synthetic accessibility ranks. The three oral-derived terms are reported, not ranked.</text>
<g>
{tiered_cells('prop', 386.0, B['tied'])}
  <text class="t1" x="36.0" y="431" font-size="12.5" font-weight="650">{B['tied']} tied at rank 1; synthetic accessibility is the only ranking term</text>
  <text class="t2" x="844" y="431" font-size="11.5" text-anchor="end">{B['below']} ranked below</text>
</g>

<line class="hair" x1="36" y1="456" x2="844" y2="456" stroke-width="1"/>
<text class="t1" x="36"  y="494" font-size="25" font-weight="680">{A['in_domain']} of 50</text>
<text class="t2" x="36"  y="514" font-size="12">inside any scoring model's</text>
<text class="t2" x="36"  y="530" font-size="12">applicability domain (measured)</text>
<text class="t1" x="330" y="494" font-size="25" font-weight="680">&#x3C1; = {fmt(A['rho'])}</text>
<text class="t2" x="330" y="514" font-size="12">evidence-tiered vs legacy</text>
<text class="t2" x="330" y="530" font-size="12">rank agreement (measured)</text>
<text class="t1" x="640" y="494" font-size="25" font-weight="680">&#x3C1; = {fmt(B['rho'])}</text>
<text class="t2" x="640" y="514" font-size="12">alternative vs legacy</text>
<text class="t2" x="640" y="530" font-size="12">rank agreement (measured)</text>
</svg>
'''
open(out, "w", encoding="utf-8").write(svg)
print("wrote", out, len(svg))
