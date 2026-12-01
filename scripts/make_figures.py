"""README figures, rebuilt from the data embedded in results/rolling_viz.html.

Usage: python3 scripts/make_figures.py      (needs matplotlib)
Outputs: docs/figures/{headline,day_profile,zones_map}.png
"""
import json
import re
import statistics as st
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

html = (ROOT / "results" / "rolling_viz.html").read_text(encoding="utf-8")
start = html.index("const D = ") + len("const D = ")
end = html.index("\nconst M = D.meta")
D = json.loads(html[start:end].strip().rstrip(";"))

# Colors (validated categorical pair, same as the replay page)
RULE, ROLL, BOUND = "#eb6834", "#2a78d6", "#9a9890"
SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e6e5e0"

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "font.family": "DejaVu Sans", "font.size": 11, "text.color": INK,
    "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8,
})

seeds = D["seeds"]
rule_p = [s["rule"]["profit"] for s in seeds]
roll_p = [s["roll"]["profit"] for s in seeds]
rule_sh = st.mean(s["rule"]["served"] / s["rule"]["demand"] for s in seeds)
roll_sh = st.mean(s["roll"]["served"] / s["roll"]["demand"] for s in seeds)
lp = D["lp"]
N = int(D["meta"]["N"])

# ---------------------------------------------------------------- 1. headline
fig, ax = plt.subplots(figsize=(9, 3.4))
rows = [
    ("Today's rule\n(simulated)", st.mean(rule_p), RULE, rule_p, f"{100 * rule_sh:.1f}% of riders served"),
    ("Rolling-horizon LP\n(simulated)", st.mean(roll_p), ROLL, roll_p, f"{100 * roll_sh:.1f}% of riders served"),
    ("Full-day LP\n(upper bound)", lp["profit"], BOUND, None, f"{100 * lp['served'] / lp['demand']:.1f}% served, fractional cars, perfect demand"),
]
y = list(range(len(rows)))[::-1]
for yi, (name, val, col, pts, note) in zip(y, rows):
    ax.barh(yi, val / 1000, color=col, height=0.56, hatch="//" if pts is None else None,
            edgecolor=SURFACE if pts is not None else "#ffffff", linewidth=0)
    if pts is not None:
        ax.scatter([p / 1000 for p in pts], [yi] * len(pts), s=16, color=SURFACE, edgecolor=INK, linewidth=0.8, zorder=3)
    ax.text(val / 1000 + 4, yi + 0.08, f"${val:,.0f}/day", va="center", fontsize=11, fontweight="bold", color=INK)
    ax.text(val / 1000 + 4, yi - 0.2, note, va="center", fontsize=9, color=INK2)
ax.set_yticks(y, [r[0] for r in rows])
ax.set_xlim(0, 260)
ax.set_xlabel("Daily operating margin (thousand $)")
ax.grid(axis="y", visible=False)
gain = st.mean(roll_p) / st.mean(rule_p) - 1
ax.set_title(f"{N} robotaxis in Manhattan: +{100 * gain:.1f}% margin over today's rule\n"
             f"(mean of {len(seeds)} simulated weekdays, dots = individual days)", loc="left", fontsize=12, color=INK)
fig.tight_layout()
fig.savefig(OUT / "headline.png", dpi=180)
plt.close(fig)

# ---------------------------------------------------------------- 2. one day, hour by hour
T, sm = D["meta"]["T"], D["meta"]["slot_min"]
per_h = 60 // sm
hours = list(range(24))


def hourly(a, agg=sum):
    return [agg(a[h * per_h:(h + 1) * per_h]) for h in hours]


fig, axes = plt.subplots(3, 1, figsize=(9, 7.2), sharex=True, gridspec_kw={"height_ratios": [1.2, 1.2, 0.7]})
ax = axes[0]
lost_rule = [d - s for d, s in zip(hourly(D["rule"]["s"]["demand"]), hourly(D["rule"]["s"]["served"]))]
lost_roll = [d - s for d, s in zip(hourly(D["roll"]["s"]["demand"]), hourly(D["roll"]["s"]["served"]))]
ax.plot(hours, lost_rule, color=RULE, lw=2, marker="o", ms=4, label="Today's rule")
ax.plot(hours, lost_roll, color=ROLL, lw=2, marker="o", ms=4, label="Rolling-horizon LP")
ax.set_ylabel("Riders lost\nper hour")
ax.legend(frameon=False, loc="upper left")
ax.set_title("One simulated weekday: fewer riders lost, charging moved to the night",
             loc="left", fontsize=12, color=INK)

ax = axes[1]
ax.plot(hours, hourly(D["rule"]["s"]["energy"]), color=RULE, lw=2, marker="o", ms=4, label="Today's rule")
ax.plot(hours, hourly(D["roll"]["s"]["energy"]), color=ROLL, lw=2, marker="o", ms=4, label="Rolling-horizon LP")
for a, b in ((7, 10), (16, 21)):
    for axx in axes:
        axx.axvspan(a - 0.5, b - 0.5, color="#f1efe8", zorder=0, lw=0)
top = max(hourly(D["roll"]["s"]["energy"]))
axes[1].text(8, top * 0.97, "morning peak", ha="center", va="top", fontsize=9, color=INK2)
axes[1].text(18, top * 0.97, "evening peak", ha="center", va="top", fontsize=9, color=INK2)
ax.set_ylabel("Energy charged\n(kWh per hour)")

ax = axes[2]
ax.step(hours, [100 * p for p in hourly(D["price"], agg=lambda x: sum(x) / len(x))], where="mid", color=INK2, lw=2)
ax.set_ylabel("Electricity\n(¢/kWh)")
ax.set_xlabel("Hour of day")
ax.set_xticks(range(0, 24, 3), [f"{h:02d}:00" for h in range(0, 24, 3)])
ax.set_xlim(-0.5, 23.5)
fig.tight_layout()
fig.savefig(OUT / "day_profile.png", dpi=180)
plt.close(fig)

# ---------------------------------------------------------------- 3. zones map
zones = D["zones"]
zidx = {z["id"]: i for i, z in enumerate(zones)}
riders = [0] * len(zones)
for row in D["rule"]["z"]["dem"]:
    for i, v in enumerate(row):
        riders[i] += v
cmap = LinearSegmentedColormap.from_list("seq", ["#e3edf9", "#8db8ea", "#2a78d6", "#14406f"])
vmax = max(riders)


def polys(d):
    out = []
    for part in d.split("M")[1:]:
        pts = [tuple(map(float, p.split(","))) for p in part.rstrip("Z").split("L") if p]
        out.append([(x, -y) for x, y in pts])
    return out


fig, ax = plt.subplots(figsize=(5.2, 9))
verts, cols = [], []
for p in D["paths"]:
    for poly in polys(p["d"]):
        verts.append(poly)
        cols.append(cmap(riders[zidx[p["g"]]] / vmax))
ax.add_collection(PolyCollection(verts, facecolors=cols, edgecolors=cols, linewidths=0.5))
depot_zones = {d["zone"] for d in D["meta"]["depots"]}
for z in zones:
    x, y = z["x"], -z["y"]
    if z["id"] in depot_zones:
        ax.scatter([x], [y], marker="s", s=90, color=INK, edgecolor=SURFACE, linewidth=1.5, zorder=4)
ax.scatter([], [], marker="s", s=60, color=INK, label="Charging depot (13 × 108 kW)")
ax.autoscale_view()
ax.set_aspect("equal")
ax.axis("off")
sm_ = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, vmax))
cb = fig.colorbar(sm_, ax=ax, fraction=0.035, pad=0.02)
cb.set_label("Ride requests per weekday (5% market share)", color=INK2)
cb.outline.set_visible(False)
ax.legend(frameon=False, loc="upper left", fontsize=9)
ax.set_title(f"{len(zones)} demand-sized zones\n(TLC zones merged, size chosen by cross-validation)",
             loc="left", fontsize=12, color=INK)
fig.tight_layout()
fig.savefig(OUT / "zones_map.png", dpi=180)
plt.close(fig)

print("Written:", ", ".join(p.name for p in sorted(OUT.glob("*.png"))))
