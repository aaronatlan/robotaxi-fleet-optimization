# Notation

One notation for the code and the write-up. Full formulation: [`model.html`](model.html).

## Sets and parameters

| Symbol | Meaning | Julia name |
|--------|---------|------------|
| $Z$ | zones, index $o, d$ | `zones` |
| $T$ | time slots, index $t$ | `T` |
| $L$ | highest battery level; level 1 = reserve | `L` |
| $K$ | depots, index $k$; depot $k$ is in zone $z_k$ | `zk[k]` |
| $\Delta t$ | slot length (10 min) | `dt` |
| $\Delta E$ | energy of one battery level (capacity / $L$) | `dE` |
| $D_{odt}$ | trip demand from $o$ to $d$ in slot $t$ (already $\times\,\alpha$) | `D[(o,d,t)]` |
| $f_{odt}$ | average fare of a trip $o \to d$ in slot $t$ | `f[(o,d,t)]` |
| $\tau_{od}$ | travel time $o \to d$, in slots ($\ge 1$) | `tau[(o,d)]` |
| $\tau^s_{od}$ | duration of a served trip, pickup included | `tau_s` in `od.csv` |
| $\ell_{od}$ | distance $o \to d$ (km) | `dist[(o,d)]` |
| $e$ | consumption (kWh/km) | `e` |
| $\pi_{odb}$ | share of cars that drop one level: $e\,\ell_{od}/\Delta E$ if $b \ge 2$, $0$ if $b = 1$ | `crossing(inst, o, d, b)` |
| $q$ | charger power, with $q\,\Delta t = \Delta E$ (kW) | `q` |
| $\eta$ | charging efficiency (~0.9) | `eta` |
| $p_t$ | electricity price in slot $t$ (\$/kWh) | `p[t]` |
| $c_{\text{km}}$ | wear cost per km (\$/km) | `ckm` |
| $N$ | fleet size | `N` |
| $M_k$ | number of chargers at depot $k$ | `M[k]` |
| $P_k$ | grid connection of depot $k$ (kW) | `P[k]` |
| $\alpha$ | operator's market share | `alpha` |

## Decision variables (car flows, continuous $\ge 0$)

| Symbol | Meaning | Julia name |
|--------|---------|------------|
| $s_{odtb}$ | cars at level $b$ serving a trip $o \to d$ in slot $t$ | `s[(o,d,t,b)]` |
| $r_{odtb}$ | cars repositioning empty $o \to d$ | `r[(o,d,t,b)]` |
| $c_{ktb}$ | cars charging at depot $k$ (one slot = one level) | `c[(k,t,b)]` |
| $w_{otb}$ | cars waiting in zone $o$ | `w[(o,t,b)]` |
| $E_t$ | energy drawn from the grid: $(q\,\Delta t/\eta) \sum_{k,b} c_{ktb}$ | |

## Rolling horizon

| Symbol | Meaning | Julia name |
|--------|---------|------------|
| $H$ | horizon length in slots (18 = 3 h) | `RollParams().H` |
| $V_{otb}$ | value of a car ending the horizon at $(o, t, b)$: dual of the flow constraint in the full-day LP | `V[(o,t,b)]` |
