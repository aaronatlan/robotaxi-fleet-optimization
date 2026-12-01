# Data

`raw/` and `processed/` are not versioned. Rebuild them with the scripts:

```bash
bash scripts/download_data.sh                 # 2025-09 by default, ~500 MB
julia --project scripts/build_zones.jl        # -> processed/zone_groups.csv, results/zones_map.html
julia --project scripts/build_tables.jl       # -> processed/{zones,demand,od,prices}.csv
```

Reading the Parquet files goes through DuckDB, so nothing has to fit in memory.

## Sources

| Source | Content | Used for |
|--------|---------|----------|
| [NYC TLC HVFHV trip records](https://www.nyc.gov/site/tlc/about/tlc-trip-record-data.page) | Uber/Lyft trips at zone level (~20 M rows per month, no vehicle id) | demand, fares, durations, distances |
| NYC TLC taxi zones | lookup table + shapefile of the 263 zones | Manhattan zones, map |
| [NYISO](https://www.nyiso.com/energy-market-operational-data) | day-ahead LBMP, zone N.Y.C., hourly | electricity price $p_t$ |
| EPA (fueleconomy.gov), ev-database.org | Jaguar I-Pace consumption and battery | $e$, battery size, charging power |

## TLC columns → model parameters

| Column | Parameter |
|--------|-----------|
| `request_datetime` | slot $t$ (request time, closer to true demand than pickup time) |
| `PULocationID`, `DOLocationID` | origin $o$, destination $d$ (Manhattan only, mapped to the 29 model zones) |
| `base_passenger_fare` | fare $f_{odt}$ (mean per $o, d, t$), before tolls, tips, taxes and fees |
| `trip_time` (seconds) | duration $\tau_{od}$ (median per pair, rounded up to slots) |
| `trip_miles` | distance $\ell_{od}$ (median per pair), hence energy $e\,\ell_{od}$ |

Cleaning: weekdays of the month except holidays, $1\text{ min} \le$ duration $\le 3\text{ h}$, $0 <$ distance $\le 50$ miles, $0 <$ fare $\le \$500$. $D_{odt}$ = mean trips per weekday $\times$ market share $\alpha$.

NYISO: one row per hour and zone. Keep `Name = N.Y.C.`, average by hour over the same weekdays, divide by 1000 for \$/kWh, then add a constant delivery charge (\$0.10/kWh, assumption).

## Assumptions (no dataset)

| Parameter | Value | Basis |
|-----------|-------|-------|
| Market share $\alpha$ | 0.05 | chosen so the fleet is tight at the evening peak |
| Fleet $N$ | 150 (base case), swept 100 to 300 | same |
| Battery, consumption | 90 kWh, 0.25 kWh/km | Jaguar I-Pace (Waymo's current vehicle) |
| Charger power | 108 kW (5 levels of 18 kWh per 10-min slot) | I-Pace DC peak ~104 kW |
| Depots | 4 sites × 1,500 kW (13 usable plugs each) | provisional sites on the edge of Manhattan |
| Wear, efficiency | \$0.10/km, $\eta = 0.9$ | literature values |

## Limits

- TLC only records served trips, so $D$ is a lower bound on true demand.
- Fares include surge as billed. We take them as given (no pricing decision).
- Since January 5, 2025, trips into lower Manhattan pay the congestion fee. The 2025-09 data is fully in that regime.
