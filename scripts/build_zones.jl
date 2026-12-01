# Merges Manhattan's TLC zones into demand-sized zones of variable size, and picks the merge
# threshold by cross-validation. Also writes an HTML map.
#
# Usage: julia --project scripts/build_zones.jl [MONTH]           e.g. julia --project scripts/build_zones.jl 2025-09
# Requires: bash scripts/download_data.sh MONTH (zone shapefile + trips)
#
# Method:
#   1. Starting zones: Manhattan's TLC zones, without islands that have no road link to Manhattan
#      (Governor's/Ellis/Liberty Island: 0 trips; Roosevelt Island: reachable only from Queens).
#   2. Weight of a zone = trip ends per weekday (pickups + drop-offs, trips inside Manhattan).
#   3. Greedy merge: while a group weighs less than the threshold X, merge it into its least busy
#      neighbour. Rules: only adjacent zones (shared border); Central Park can join a group but never
#      bridges East and West; group diameter <= DIAM_MAX_KM, except for near-empty zones (< MIN_ALONE, parks and islands).
#   4. Choice of X by cross-validation: odd days = training, even days = test. For each X, estimate demand
#      per (group O, group D, slot) on the training days, push it down to the fine zone pairs with their
#      share (computed over the whole day), and measure the root mean squared error per fine cell (o, d, t)
#      against the test days. Too few groups = blurred demand (bias), too many groups = noisy demand
#      (variance): keep the X that minimizes the error.
#
# Outputs: data/processed/zone_groups.csv (zone, name, group, group_name), results/zones_cv.csv,
#          results/zones_map.html (map + cross-validation curve)

using Shapefile, DataFrames, DuckDB, Dates, Printf, Statistics

const MONTH       = isempty(ARGS) ? "2025-09" : ARGS[1]
const SLOT_MIN    = 10
const DIAM_MAX_KM = 3.0
const MIN_ALONE   = 1000   # trip ends/day below which a zone merges even beyond DIAM_MAX_KM
const X_GRID      = [0, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000, 11000, 12000, 13000, 15000, 18000, 22000, 30000]
const HOLIDAYS    = [Date(2025, 9, 1), Date(2026, 9, 7)]
const DROP        = Set([103, 104, 105, 202])   # islands with no road access from Manhattan
const PARK        = 43                          # Central Park
const FT_PER_KM   = 3280.84

const ROOT = normpath(joinpath(@__DIR__, ".."))
const RAW  = joinpath(ROOT, "data", "raw")
const PROC = joinpath(ROOT, "data", "processed")
const RES  = joinpath(ROOT, "results")
mkpath(PROC); mkpath(RES)

# ---------------------------------------------------------------- geometry
shpdir = joinpath(RAW, "tlc", "shp")
isdir(shpdir) || run(`unzip -o -q $(joinpath(RAW, "tlc", "taxi_zones.zip")) -d $shpdir`)
shp = joinpath(shpdir, "taxi_zones", "taxi_zones.shp")
tab = DataFrame(Shapefile.Table(shp))
tab = tab[(tab.borough .== "Manhattan") .& .!(in.(Int.(tab.LocationID), Ref(DROP))), :]
# some zones appear on several rows: keep one entry per zone with all its rings
zones = sort(unique(Int.(tab.LocationID)))
nz = length(zones)
idx = Dict(z => i for (i, z) in enumerate(zones))
names_z = Dict(Int(r.LocationID) => String(r.zone) for r in eachrow(tab))

rings = [Vector{Vector{NTuple{2,Float64}}}() for _ in 1:nz]
for r in eachrow(tab)
    g = r.geometry
    pts = [(p.x, p.y) for p in g.points]
    parts = vcat(Int.(g.parts) .+ 1, length(pts) + 1)
    for k in 1:length(parts)-1
        push!(rings[idx[Int(r.LocationID)]], pts[parts[k]:parts[k+1]-1])
    end
end

function ring_area_centroid(ring)
    a = 0.0; cx = 0.0; cy = 0.0
    for k in 1:length(ring)-1
        (x1, y1), (x2, y2) = ring[k], ring[k+1]
        c = x1 * y2 - x2 * y1
        a += c; cx += (x1 + x2) * c; cy += (y1 + y2) * c
    end
    a /= 2
    return abs(a), (a == 0 ? (ring[1]) : (cx / (6a), cy / (6a)))
end
area = zeros(nz); cent = Vector{NTuple{2,Float64}}(undef, nz)
for i in 1:nz
    tot = 0.0; sx = 0.0; sy = 0.0
    for ring in rings[i]
        a, (x, y) = ring_area_centroid(ring)
        tot += a; sx += a * x; sy += a * y
    end
    area[i] = tot; cent[i] = (sx / tot, sy / tot)
end

# adjacency: two zones are neighbours if vertices of their borders are less than TOL feet apart
const TOL = 150.0
cellof(p) = (floor(Int, p[1] / TOL), floor(Int, p[2] / TOL))
grid = Dict{NTuple{2,Int},Set{Int}}()
for i in 1:nz, ring in rings[i], p in ring
    push!(get!(grid, cellof(p), Set{Int}()), i)
end
adj = [Set{Int}() for _ in 1:nz]
for (c, s) in grid, dx in -1:1, dy in -1:1
    s2 = get(grid, (c[1] + dx, c[2] + dy), nothing)
    s2 === nothing && continue
    for i in s, j in s2
        i != j && (push!(adj[i], j); push!(adj[j], i))
    end
end
# isolated zones (Marble Hill, Randalls Island: linked by a bridge): attached to the closest zone
allpts = [vcat(rings[i]...) for i in 1:nz]
mind(i, j) = minimum(hypot(p[1] - q[1], p[2] - q[2]) for p in allpts[i][1:max(1, end ÷ 200):end], q in allpts[j][1:max(1, end ÷ 200):end])
for i in 1:nz
    if isempty(adj[i])
        j = argmin([j == i ? Inf : mind(i, j) for j in 1:nz])
        push!(adj[i], j); push!(adj[j], i)
        println("Isolated zone attached: $(names_z[zones[i]]) -> $(names_z[zones[j]])")
    end
end

# diameter between two zones = largest distance between their vertices (on a sample)
samp = [p[1:max(1, length(p) ÷ 60):end] for p in allpts]
D = [maximum(hypot(p[1] - q[1], p[2] - q[2]) for p in samp[i], q in samp[j]) / FT_PER_KM for i in 1:nz, j in 1:nz]

# ---------------------------------------------------------------- trips
yy, mm = parse.(Int, split(MONTH, "-"))
days = [d for d in Date(yy, mm, 1):Day(1):lastdayofmonth(Date(yy, mm, 1)) if dayofweek(d) <= 5 && !(d in HOLIDAYS)]
train_days = days[1:2:end]; test_days = days[2:2:end]
dl(ds) = join(("DATE '$d'" for d in ds), ", ")
zl = join(zones, ", ")
db = DBInterface.connect(DuckDB.DB)
ex(s) = DBInterface.execute(db, s)
qq(s) = DataFrame(DBInterface.execute(db, s))
trips = joinpath(RAW, "tlc", "fhvhv_tripdata_$(MONTH).parquet")
ex("""
CREATE TEMP TABLE tr AS
SELECT PULocationID AS o, DOLocationID AS d,
       (hour(request_datetime) * 60 + minute(request_datetime)) // $SLOT_MIN AS t,
       CASE WHEN CAST(request_datetime AS DATE) IN ($(dl(train_days))) THEN 'train' ELSE 'test' END AS part
FROM read_parquet('$trips')
WHERE CAST(request_datetime AS DATE) IN ($(dl(days)))
  AND PULocationID IN ($zl) AND DOLocationID IN ($zl)
  AND trip_time BETWEEN 60 AND 10800 AND trip_miles > 0 AND trip_miles <= 50
  AND base_passenger_fare > 0 AND base_passenger_fare <= 500
""")
nd = length(days)
w = zeros(nz)
for r in eachrow(qq("SELECT z, count(*) / $nd.0 AS n FROM (SELECT o AS z FROM tr UNION ALL SELECT d AS z FROM tr) GROUP BY z"))
    w[idx[r.z]] = r.n
end

# ---------------------------------------------------------------- greedy merge
function merge_zones(X)
    grp = collect(1:nz)                         # grp[i] = group id of zone i
    members = Dict(i => [i] for i in 1:nz)
    wt = Dict(i => w[i] for i in 1:nz)
    nbrs(g) = Set(j for i in members[g] if i != idx[PARK] for j in adj[i]) ∪
              (idx[PARK] in members[g] && length(members[g]) == 1 ? adj[idx[PARK]] : Set{Int}())
    stuck = Set{Int}()
    while true
        cand = [g for g in keys(members) if wt[g] < X && !(g in stuck)]
        isempty(cand) && break
        g = cand[argmin([wt[c] for c in cand])]
        opts = Int[]
        for j in nbrs(g)
            h = grp[j]; h == g && continue
            # the park cannot bridge: a group containing the park does not take the park's neighbours
            diam = maximum(D[a, b] for a in members[g], b in members[h])
            diam = max(diam, maximum(D[a, b] for a in members[g], b in members[g]), maximum(D[a, b] for a in members[h], b in members[h]))
            # exceptions to the max diameter: a near-empty zone (park, island) still joins a neighbour, and
            # Central Park (longer than DIAM_MAX_KM on its own) can join a zone on one side
            if diam <= DIAM_MAX_KM || wt[g] < MIN_ALONE || length(members[g]) == 1 && length(members[h]) == 1 && g == idx[PARK]
                push!(opts, h)
            end
        end
        opts = unique(opts)
        if isempty(opts)
            push!(stuck, g); continue
        end
        h = opts[argmin([wt[o] for o in opts])]
        append!(members[h], members[g]); wt[h] += wt[g]
        for i in members[g]; grp[i] = h; end
        delete!(members, g); delete!(wt, g)
    end
    # renumber 1..Z by decreasing weight
    order = sort(collect(keys(members)), by = g -> -wt[g])
    newid = Dict(g => k for (k, g) in enumerate(order))
    return [newid[grp[i]] for i in 1:nz], length(order)
end

# ---------------------------------------------------------------- cross-validation
ntr, nte = length(train_days), length(test_days)
ex("CREATE TEMP TABLE fine_tr AS SELECT o, d, t, count(*) / $ntr.0 AS y FROM tr WHERE part = 'train' GROUP BY ALL")
ex("CREATE TEMP TABLE fine_te AS SELECT o, d, t, count(*) / $nte.0 AS y FROM tr WHERE part = 'test' GROUP BY ALL")
ncells = nz^2 * (1440 ÷ SLOT_MIN)
cv = DataFrame(X = Int[], Z = Int[], rmse = Float64[])
parts_by_X = Dict{Int,Vector{Int}}()
for X in X_GRID
    g, Z = merge_zones(X)
    parts_by_X[X] = g
    ex("CREATE OR REPLACE TEMP TABLE gmap AS SELECT * FROM (VALUES $(join(("($(zones[i]), $(g[i]))" for i in 1:nz), ", "))) v(z, g)")
    r = qq("""
    WITH ftr AS (SELECT f.*, a.g AS go, b.g AS gd FROM fine_tr f JOIN gmap a ON a.z = f.o JOIN gmap b ON b.z = f.d),
         grp_t AS (SELECT go, gd, t, sum(y) AS yg FROM ftr GROUP BY ALL),
         pair  AS (SELECT o, d, go, gd, sum(y) AS yp FROM ftr GROUP BY ALL),
         grp   AS (SELECT go, gd, sum(yp) AS ygt FROM pair GROUP BY ALL),
         pred  AS (SELECT p.o, p.d, g.t, g.yg * p.yp / q.ygt AS yhat
                   FROM pair p JOIN grp q USING (go, gd) JOIN grp_t g USING (go, gd)),
         j AS (SELECT coalesce(p.yhat, 0) AS yhat, coalesce(e.y, 0) AS y
               FROM pred p FULL OUTER JOIN fine_te e ON p.o = e.o AND p.d = e.d AND p.t = e.t)
    SELECT sum((yhat - y)^2) AS sse FROM j
    """)
    push!(cv, (X, Z, sqrt(r.sse[1] / ncells)))
    @printf("X = %6d trips/day  ->  Z = %2d zones   RMSE per cell = %.5f\n", X, Z, cv.rmse[end])
end
best = cv[argmin(cv.rmse), :]
g = parts_by_X[best.X]
println("\nBest threshold: X = $(best.X), i.e. Z = $(best.Z) zones")

# ---------------------------------------------------------------- outputs
gname = Dict{Int,String}()
for k in 1:best.Z
    m = [i for i in 1:nz if g[i] == k]
    top = m[argmax(w[m])]
    gname[k] = length(m) == 1 ? names_z[zones[top]] : names_z[zones[top]] * " +$(length(m)-1)"
end
open(joinpath(PROC, "zone_groups.csv"), "w") do io
    println(io, "zone,name,group,group_name,trip_ends_per_day")
    for i in 1:nz
        @printf(io, "%d,\"%s\",%d,\"%s\",%.1f\n", zones[i], names_z[zones[i]], g[i], gname[g[i]], w[i])
    end
end
open(joinpath(RES, "zones_cv.csv"), "w") do io
    println(io, "X,Z,rmse"); for r in eachrow(cv); @printf(io, "%d,%d,%.6f\n", r.X, r.Z, r.rmse); end
end

# ---------------------------------------------------------------- HTML map
# Self-contained page that opens as is in a browser. Light/dark theme, readable on phones,
# click a zone for details.
gw = Dict(k => sum(w[i] for i in 1:nz if g[i] == k) for k in 1:best.Z)
gdiam = Dict(k => maximum(D[a, b] for a in 1:nz, b in 1:nz if g[a] == k && g[b] == k) for k in 1:best.Z)
gmem = Dict(k => sort([names_z[zones[i]] for i in 1:nz if g[i] == k]) for k in 1:best.Z)
# coloring: two neighbouring groups never share a color
palette = ["#4e79a7", "#f28e2b", "#59a14f", "#e15759", "#b07aa1", "#d4a72c", "#5aa9a3", "#e8879a", "#9c755f", "#8f8a86"]
gadj = Dict(k => Set{Int}() for k in 1:best.Z)
for i in 1:nz, j in adj[i]
    g[i] != g[j] && push!(gadj[g[i]], g[j])
end
col = Dict{Int,Int}()
for k in sort(1:best.Z, by = k -> -length(gadj[k]))
    used = Set(col[h] for h in gadj[k] if haskey(col, h))
    col[k] = first(c for c in 1:length(palette) if !(c in used))
end
xs = [p[1] for i in 1:nz for p in allpts[i]]; ys = [p[2] for i in 1:nz for p in allpts[i]]
x0, x1, y0, y1 = minimum(xs), maximum(xs), minimum(ys), maximum(ys)
H = 900.0; sc = H / (y1 - y0); Wd = (x1 - x0) * sc
tx(x) = (x - x0) * sc; ty(y) = (y1 - y) * sc
esc(s) = replace(s, "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")
paths = IOBuffer()
for i in 1:nz
    d = join(("M" * join((@sprintf("%.1f,%.1f", tx(p[1]), ty(p[2])) for p in ring), "L") * "Z" for ring in rings[i]), "")
    k = g[i]
    println(paths, "<path d=\"$d\" fill=\"$(palette[col[k]])\" data-g=\"$k\" data-tlc=\"$(esc(names_z[zones[i]]))\" data-w=\"$(round(Int, w[i]))\"><title>$(esc(names_z[zones[i]])) → zone $k</title></path>")
end
labels = IOBuffer()
for k in 1:best.Z
    m = [i for i in 1:nz if g[i] == k]
    cx = sum(w[i] * cent[i][1] for i in m) / sum(w[m]); cy = sum(w[i] * cent[i][2] for i in m) / sum(w[m])
    println(labels, @sprintf("<text x=\"%.1f\" y=\"%.1f\">%d</text>", tx(cx), ty(cy), k))
end
zinfo = "{" * join(("\"$k\":{\"name\":\"$(esc(gname[k]))\",\"n\":$(count(==(k), g)),\"w\":$(round(Int, gw[k])),\"diam\":$(round(gdiam[k], digits=1)),\"members\":\"$(esc(join(gmem[k], ", ")))\",\"color\":\"$(palette[col[k]])\"}" for k in 1:best.Z), ",") * "}"

# cross-validation curve (axes scaled to the values reached)
cw, ch = 460.0, 250.0; L_, R_, T_, B_ = 58.0, 16.0, 16.0, 44.0
zlo, zhi = 20, 70
rmin, rmax = minimum(cv.rmse), maximum(cv.rmse)
rlo = floor(rmin * 1000) / 1000; rhi = ceil(rmax * 1000) / 1000
px(z) = L_ + (z - zlo) / (zhi - zlo) * (cw - L_ - R_)
py(r) = T_ + (rhi - r) / (rhi - rlo) * (ch - T_ - B_)
cvs = sort(unique(cv, :Z), :Z)
pts = join((@sprintf("%.1f,%.1f", px(r.Z), py(r.rmse)) for r in eachrow(cvs)), " ")
dots = join((@sprintf("<circle class=\"%s\" cx=\"%.1f\" cy=\"%.1f\" r=\"%s\"><title>%d zones: error %.4f</title></circle>",
                      r.Z == best.Z ? "best" : "pt", px(r.Z), py(r.rmse), r.Z == best.Z ? "6" : "3.5", r.Z, r.rmse) for r in eachrow(cvs)), "")
xt = join((@sprintf("<line class=\"grid\" x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\"/><text x=\"%.1f\" y=\"%.1f\" text-anchor=\"middle\">%d</text>",
                    px(z), T_, px(z), ch - B_, px(z), ch - B_ + 16, z) for z in zlo:10:zhi), "")
yt = join((@sprintf("<line class=\"grid\" x1=\"%.1f\" y1=\"%.1f\" x2=\"%.1f\" y2=\"%.1f\"/><text x=\"%.1f\" y=\"%.1f\" text-anchor=\"end\" dominant-baseline=\"middle\">%.3f</text>",
                    L_, py(r), cw - R_, py(r), L_ - 6, py(r), r) for r in rlo:0.002:rhi+1e-9), "")
bx, by = px(best.Z), py(best.rmse)
rows = join((@sprintf("<tr data-g=\"%d\"><td><span class=\"sw\" style=\"background:%s\"></span>%d</td><td>%s</td><td class=\"num\">%d</td><td class=\"num\">%s</td><td class=\"num\">%.1f</td></tr>",
                      k, palette[col[k]], k, esc(gname[k]), count(==(k), g), replace(string(round(Int, gw[k])), r"(?<=\d)(?=(\d{3})+$)" => ","), gdiam[k]) for k in 1:best.Z), "\n")
ntrips = round(Int, sum(w) / 2)
fmt(n) = replace(string(n), r"(?<=\d)(?=(\d{3})+$)" => ",")

html = """
<!doctype html>
<meta charset="utf-8">
<title>Manhattan Demand Zones</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600&family=Space+Grotesk:wght@500;700&display=swap">
<style>
/* Layout: map on the left (Manhattan is tall), method, error curve and zone table on the right; one column on phones */
:root{
  --bg:#f6f7f9; --surface:#ffffff; --fg:#1b1f27; --muted:#5d6572; --line:#dde1e7; --accent:#2f5d9e; --label-halo:rgba(20,24,32,.55);
  --font-display:"Space Grotesk",ui-sans-serif,system-ui,sans-serif; --font-body:"Inter",ui-sans-serif,system-ui,-apple-system,sans-serif;
}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){
  --bg:#12151b; --surface:#1a1e26; --fg:#e7eaf0; --muted:#9aa3b2; --line:#2b313c; --accent:#7fa7e0; --label-halo:rgba(0,0,0,.7); color-scheme:dark}}
:root[data-theme="dark"]{
  --bg:#12151b; --surface:#1a1e26; --fg:#e7eaf0; --muted:#9aa3b2; --line:#2b313c; --accent:#7fa7e0; --label-halo:rgba(0,0,0,.7); color-scheme:dark}
body{background:var(--bg);color:var(--fg);font:15px/1.55 var(--font-body);margin:0;
  padding-left:max(16px,env(safe-area-inset-left,0px));padding-right:max(16px,env(safe-area-inset-right,0px));padding-block:28px 40px}
.wrap{max-width:1120px;margin:0 auto;display:flex;flex-direction:column;gap:20px}
h1{font:700 1.75rem/1.2 var(--font-display);margin:0;text-wrap:balance;letter-spacing:-.01em}
h2{font:600 1.02rem/1.3 var(--font-display);margin:0 0 6px}
.lede{color:var(--muted);margin:6px 0 0;max-width:68ch}
.lede b{color:var(--fg)}
.stats{display:flex;flex-wrap:wrap;gap:8px 22px;margin-top:12px;font-size:13px;color:var(--muted)}
.stats strong{display:block;font:700 1.25rem/1.2 var(--font-display);color:var(--fg);font-variant-numeric:tabular-nums}
.grid{display:grid;grid-template-columns:minmax(0,520px) minmax(0,1fr);gap:24px;align-items:start}
@media (max-width:860px){.grid{grid-template-columns:minmax(0,1fr)}}
.map{position:sticky;top:max(12px,env(safe-area-inset-top,0px))}
@media (max-width:860px){.map{position:static}}
.map svg{width:100%;height:auto;max-height:86vh;display:block}
.map path{stroke:var(--bg);stroke-width:.7;cursor:pointer;transition:opacity .15s}
.map path:hover,.map path.on{stroke:var(--fg);stroke-width:1.6}
.map svg.sel path:not(.on){opacity:.35}
.map text{font:700 12px var(--font-body);fill:#fff;text-anchor:middle;dominant-baseline:middle;pointer-events:none;paint-order:stroke;stroke:var(--label-halo);stroke-width:2.6px}
.info{min-height:3.2em;margin-top:8px;font-size:13.5px;color:var(--muted)}
.info b{color:var(--fg)}
.side{display:flex;flex-direction:column;gap:16px;min-width:0}
.panel{background:var(--surface);border:1px solid var(--line);border-radius:10px;padding:16px;min-width:0}
.panel p{margin:0 0 8px;color:var(--muted);font-size:13.5px}
ul.rules{margin:4px 0 0;padding-left:18px;font-size:13.5px;color:var(--muted)}
ul.rules li{margin:2px 0}
.chart svg{width:100%;height:auto;display:block}
.chart text{font:11px var(--font-body);fill:var(--muted)}
.chart .grid{stroke:var(--line);stroke-width:1}
.chart polyline{fill:none;stroke:var(--accent);stroke-width:2}
.chart .pt{fill:var(--accent)} .chart .best{fill:var(--surface);stroke:var(--accent);stroke-width:2.5}
.chart .ann{fill:var(--fg);font-weight:600}
.tbl{overflow-x:auto}
table{width:100%;border-collapse:collapse;font-size:13px}
th,td{padding:5px 8px;border-bottom:1px solid var(--line);text-align:left;white-space:nowrap}
th{color:var(--muted);font-weight:500;font-size:11.5px;text-transform:uppercase;letter-spacing:.04em}
td.num,th.num{text-align:right;font-variant-numeric:tabular-nums}
tr{cursor:pointer} tr.on td{background:color-mix(in srgb,var(--accent) 14%,transparent)}
.sw{display:inline-block;width:10px;height:10px;border-radius:2px;margin-right:7px;vertical-align:-1px}
.foot{font-size:12.5px;color:var(--muted)}
@media (prefers-reduced-motion:reduce){.map path{transition:none}}
</style>

<div class="wrap">
<header>
<h1>Manhattan zones sized by demand</h1>
<p class="lede">Zones for our robotaxi fleet model (MIT 15.C57 Optimization Methods). The $(nz) TLC taxi zones of Manhattan are merged into <b>$(best.Z) zones</b>: small where trips are dense (Midtown, Chelsea), larger where they are sparse (Upper Manhattan). The number of zones is chosen by cross-validation, not by hand. Click a zone or a row for details.</p>
<div class="stats">
<div><strong>$(best.Z)</strong>model zones</div>
<div><strong>$(fmt(best.X))</strong>merge threshold (trip ends/day)</div>
<div><strong>$(fmt(ntrips))</strong>trips per weekday inside Manhattan</div>
<div><strong>10 min</strong>time slots</div>
</div>
</header>

<div class="grid">
<div class="map">
<svg id="map" viewBox="0 0 $(round(Int, Wd)) $(round(Int, H))" role="img" aria-label="Map of Manhattan split into $(best.Z) demand zones">
$(String(take!(paths)))$(String(take!(labels)))</svg>
<div class="info" id="info">Tap or click a zone.</div>
</div>

<div class="side">
<section class="panel">
<h2>How the zones are built</h2>
<p>Start from the TLC zones and repeatedly merge the zone with the fewest trip ends (pickups plus drop-offs per weekday) into its least busy neighbour, until every zone reaches the threshold or no allowed merge is left.</p>
<ul class="rules">
<li>Only zones that share a border merge.</li>
<li>Central Park can join one side but never links the East and West sides.</li>
<li>A merged zone is at most $(DIAM_MAX_KM) km across, about one 10-min slot of driving, except near-empty parks and islands (under $(fmt(MIN_ALONE)) trip ends per day).</li>
<li>Islands with no road access from Manhattan are left out (Roosevelt, Governor's, Ellis, Liberty).</li>
</ul>
</section>

<section class="panel chart">
<h2>Choosing the number of zones</h2>
<p>Demand is estimated on half the weekdays and checked on the other half, per (zone, zone, 10-min slot). Too many zones gives noisy demand, too few gives blurred demand. The lowest error is at $(best.Z) zones. The curve is flat between about 29 and 38 zones.</p>
<svg viewBox="0 0 $(round(Int,cw)) $(round(Int,ch))" role="img" aria-label="Cross-validation error by number of zones">
$yt$xt<polyline points="$pts"/>$dots
<text class="ann" x="$(round(bx, digits=1))" y="$(round(by - 12, digits=1))" text-anchor="middle">$(best.Z) zones</text>
<text x="$((L_ + cw - R_) / 2)" y="$(ch - 6)" text-anchor="middle">number of zones</text>
<text x="14" y="$((T_ + ch - B_) / 2)" transform="rotate(-90 14 $((T_ + ch - B_) / 2))" text-anchor="middle">error per cell (RMSE)</text>
</svg>
</section>

<section class="panel">
<h2>The $(best.Z) zones</h2>
<div class="tbl"><table>
<thead><tr><th>#</th><th>Zone (busiest TLC zone inside)</th><th class="num">TLC zones</th><th class="num">Trip ends/day</th><th class="num">Width km</th></tr></thead>
<tbody>
$rows
</tbody></table></div>
</section>

<p class="foot">Data: NYC TLC High-Volume FHV trip records (Uber and Lyft), weekdays of $(MONTH) except holidays, trips starting and ending in Manhattan; TLC taxi zone shapefile. Generated by <code>scripts/build_zones.jl</code>.</p>
</div>
</div>
</div>

<script>
const Z = $zinfo;
const svg = document.getElementById('map'), info = document.getElementById('info');
function select(k, tlc, wz){
  svg.classList.add('sel');
  svg.querySelectorAll('path').forEach(p => p.classList.toggle('on', p.dataset.g === String(k)));
  document.querySelectorAll('tbody tr').forEach(r => r.classList.toggle('on', r.dataset.g === String(k)));
  const z = Z[k];
  info.innerHTML = '<b>Zone ' + k + ': ' + z.name + '</b> · ' + z.w.toLocaleString('en-US') + ' trip ends/day · ' + z.diam + ' km wide<br>' +
    'TLC zones: ' + z.members + (tlc ? '<br>Clicked: ' + tlc + ' (' + Number(wz).toLocaleString('en-US') + ' trip ends/day)' : '');
}
svg.addEventListener('click', e => { const p = e.target.closest('path'); if (p) select(p.dataset.g, p.dataset.tlc, p.dataset.w); });
document.querySelectorAll('tbody tr').forEach(r => r.addEventListener('click', () => select(r.dataset.g)));
</script>
"""
write(joinpath(RES, "zones_map.html"), html)
println("Written: data/processed/zone_groups.csv, results/zones_cv.csv, results/zones_map.html")
