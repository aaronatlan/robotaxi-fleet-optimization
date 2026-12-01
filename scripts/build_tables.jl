# Builds the model's input tables from the raw data (data/raw -> data/processed).
#
# Usage: julia --project scripts/build_tables.jl [MONTH]        e.g. julia --project scripts/build_tables.jl 2025-09
# Requires: bash scripts/download_data.sh MONTH, julia --project -e 'using Pkg; Pkg.instantiate()' (once),
#           then julia --project scripts/build_zones.jl MONTH (demand-sized zones -> data/processed/zone_groups.csv)
#
# Choices made here (editable at the top of the file):
#   - zones: the groups in data/processed/zone_groups.csv (Manhattan TLC zones merged by demand,
#     see scripts/build_zones.jl). TLC zones missing from that file (islands with no road access) are dropped
#   - trips kept: pickup AND drop-off in these zones, weekdays of the month except holidays
#   - slots of SLOT_MIN = 10 min (t = 1..144, t = 1 for 00:00-00:10), based on request time (request_datetime)
#   - cleaning: 1 min <= duration <= 3 h, 0 < distance <= 50 miles, 0 < fare <= 500 $
#
# Outputs (data/processed/, not versioned); o, d = zone (group) number 1..Z:
#   zones.csv   zone, name, tlc_zones, pickups_per_day       model zones, the TLC zones they contain, pickups/day
#   demand.csv  o, d, t, d_trips, f                          d_{o,d,t}: trips per weekday (before market share α)
#                                                            f_{o,d,t}: average base_passenger_fare ($)
#   od.csv      o, d, n, tau_min, tau, tau_s, dist, imputed  all pairs o, d (including o = d: trips within a zone)
#                                                            τ_{o,d}: median duration (min) and in slots, rounded up (≥ 1),
#                                                            for an empty trip (repositioning)
#                                                            τ^s_{o,d} = ⌈(duration + PICKUP_MIN) / Δt⌉: for a served trip,
#                                                            including the time to reach the rider (otherwise the LP assumes zero)
#                                                            ℓ_{o,d}: median distance (km); imputed = 1 if the pair has no
#                                                            trip (values of the reverse pair d → o, or of the nearest pair)
#   prices.csv  t, hour, p                                   p_t: NYISO day-ahead price, zone N.Y.C. ($/kWh), averaged
#                                                            over the weekdays kept, without delivery charges

using DuckDB, DataFrames, Dates

const MONTH    = isempty(ARGS) ? "2025-09" : ARGS[1]
const SLOT_MIN = 10
const PICKUP_MIN = 3.0   # pickup time added to trips (same assumption as the simulated rule, src/benchmarks.jl)
const HOLIDAYS = [Date(2025, 9, 1), Date(2026, 9, 7)]   # Labor Day; add holidays of other months if needed

const ROOT = normpath(joinpath(@__DIR__, ".."))
const RAW  = joinpath(ROOT, "data", "raw")
const OUT  = joinpath(ROOT, "data", "processed")
mkpath(OUT)

trips = joinpath(RAW, "tlc", "fhvhv_tripdata_$(MONTH).parquet")
yyyymm = replace(MONTH, "-" => "")
nyzip = joinpath(RAW, "nyiso", "$(yyyymm)_damlbmp_zone.zip")
groups = joinpath(OUT, "zone_groups.csv")
for f in (trips, nyzip)
    isfile(f) || error("Missing file: $f. Run first: bash scripts/download_data.sh $MONTH")
end
isfile(groups) || error("Missing file: $groups. Run first: julia --project scripts/build_zones.jl $MONTH")

y, m = parse.(Int, split(MONTH, "-"))
first_day = Date(y, m, 1)
last_day  = lastdayofmonth(first_day)
days = [d for d in first_day:Day(1):last_day if dayofweek(d) <= 5 && !(d in HOLIDAYS)]
ndays = length(days)
daylist = join(("DATE '$d'" for d in days), ", ")

db = DBInterface.connect(DuckDB.DB)
run!(s) = DBInterface.execute(db, s)
query(s) = DataFrame(DBInterface.execute(db, s))

run!("CREATE TEMP TABLE gmap AS SELECT zone AS tlc, name AS tlc_name, \"group\" AS g, group_name FROM read_csv_auto('$groups')")

run!("""
CREATE TEMP TABLE trips AS
SELECT a.g AS o, b.g AS d,
       1 + (hour(request_datetime) * 60 + minute(request_datetime)) // $SLOT_MIN AS t,
       base_passenger_fare AS fare, trip_time / 60.0 AS minutes, trip_miles * 1.609344 AS km
FROM read_parquet('$trips') r
JOIN gmap a ON a.tlc = r.PULocationID
JOIN gmap b ON b.tlc = r.DOLocationID
WHERE CAST(request_datetime AS DATE) IN ($daylist)
  AND trip_time BETWEEN 60 AND 10800
  AND trip_miles > 0 AND trip_miles <= 50
  AND base_passenger_fare > 0 AND base_passenger_fare <= 500
""")

run!("""
COPY (WITH z AS (SELECT g, any_value(group_name) AS name, string_agg(tlc_name, ' | ' ORDER BY tlc_name) AS tlc_zones
                 FROM gmap GROUP BY g)
      SELECT z.g AS zone, z.name, z.tlc_zones, coalesce(p.n, 0) / $ndays.0 AS pickups_per_day
      FROM z LEFT JOIN (SELECT o, count(*) AS n FROM trips GROUP BY o) p ON p.o = z.g
      ORDER BY z.g)
TO '$(joinpath(OUT, "zones.csv"))' (HEADER)
""")

run!("""
COPY (SELECT o, d, t, count(*) / $ndays.0 AS d_trips, avg(fare) AS f
      FROM trips GROUP BY o, d, t ORDER BY o, d, t)
TO '$(joinpath(OUT, "demand.csv"))' (HEADER)
""")

# durations and distances for ALL pairs (empty repositioning can go anywhere);
# a pair without trips takes the values of the reverse pair, otherwise of the closest observed pair by number
run!("""
CREATE TEMP TABLE obs AS
SELECT o, d, count(*) AS n, median(minutes) AS tau_min, median(km) AS dist FROM trips GROUP BY o, d
""")
run!("""
COPY (WITH allp AS (SELECT a.g AS o, b.g AS d FROM (SELECT DISTINCT g FROM gmap) a, (SELECT DISTINCT g FROM gmap) b),
           j AS (SELECT p.o, p.d, x.n, x.tau_min, x.dist, r.tau_min AS rev_min, r.dist AS rev_dist
                 FROM allp p LEFT JOIN obs x ON x.o = p.o AND x.d = p.d LEFT JOIN obs r ON r.o = p.d AND r.d = p.o)
      SELECT o, d, coalesce(n, 0) AS n,
             coalesce(tau_min, rev_min) AS tau_min,
             greatest(1, ceil(coalesce(tau_min, rev_min) / $SLOT_MIN))::INTEGER AS tau,
             greatest(1, ceil((coalesce(tau_min, rev_min) + $PICKUP_MIN) / $SLOT_MIN))::INTEGER AS tau_s,
             coalesce(dist, rev_dist) AS dist,
             (tau_min IS NULL)::INTEGER AS imputed
      FROM j ORDER BY o, d)
TO '$(joinpath(OUT, "od.csv"))' (HEADER)
""")
miss = query("SELECT count(*) AS k FROM read_csv_auto('$(joinpath(OUT, "od.csv"))') WHERE tau_min IS NULL").k[1]
miss > 0 && @warn "$miss pairs o, d with no trip in either direction: tau and dist empty, to be imputed"

# NYISO: archive of daily CSVs -> mean hourly price for zone N.Y.C., then one price per slot
nydir = joinpath(RAW, "nyiso", yyyymm)
mkpath(nydir)
run(`unzip -o -q $nyzip -d $nydir`)
run!("""
COPY (WITH h AS (
        SELECT hour(strptime("Time Stamp", '%m/%d/%Y %H:%M')) AS hour,
               avg("LBMP (\$/MWHr)") / 1000 AS p
        FROM read_csv_auto('$(joinpath(nydir, "*.csv"))')
        WHERE Name = 'N.Y.C.'
          AND CAST(strptime("Time Stamp", '%m/%d/%Y %H:%M') AS DATE) IN ($daylist)
        GROUP BY 1)
      SELECT s.t, (s.t - 1) * $SLOT_MIN // 60 AS hour, h.p
      FROM range(1, 24 * 60 // $SLOT_MIN + 1) s(t) JOIN h ON h.hour = (s.t - 1) * $SLOT_MIN // 60
      ORDER BY s.t)
TO '$(joinpath(OUT, "prices.csv"))' (HEADER)
""")

# Summary for a quick sanity check
s = query("SELECT count(*) / $ndays.0 AS per_day, avg(fare) AS fare, median(minutes) AS minutes, median(km) AS km FROM trips")
Z = query("SELECT count(DISTINCT g) AS z FROM gmap").z[1]
println("Month $MONTH: $ndays weekdays kept (holidays excluded), $Z zones, $SLOT_MIN-min slots")
println("Trips kept: ", round(Int, s.per_day[1]), " per day, mean fare ",
        round(s.fare[1], digits=2), " \$, median duration ", round(s.minutes[1], digits=1),
        " min, median distance ", round(s.km[1], digits=2), " km")
println("Tables written to $OUT: zones.csv, demand.csv, od.csv, prices.csv")
