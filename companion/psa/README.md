# companion/psa: the book's simulator of a PSA cycle

One bed (Ch 16) and a two-bed Skarstrom cycle with equalisation, purge, product tank and, through the
pressures, VPSA (Ch 17, 18). Feed: dry air, N2, O2 and Ar. Adsorbent: LiLSX with the constants of Ch 9.
Only numpy and scipy. It is a teaching model: see "Limits" before a number is used for a design.

| File | Content |
|---|---|
| `parameters.py` | `Sorbent`, `Bed`, `Cycle`: every input, SI units |
| `physics.py` | isotherm, LDF rate, dispersion, Ergun, valve |
| `column.py` | `Column.step`: one time step of one bed or two joined beds |
| `breakthrough.py` | one bed fed at constant flow |
| `cycle.py` | `Plant` (valves, tank, clock), `simulate`, `simulate_fine`, `Result` |
| `shared_runs.py` | keeps finished results of `simulate` in the temporary folder, so that chapters share them (`PSA_NO_STORE=1` switches it off) |
| `make_start.py` | writes `start.npz`, the stored steady state (about ten minutes, rarely needed) |
| `base_case.py`, `tables.py`, `validate_sun.py` | write `expected/*.txt` |
| `test_psa.py`, `test_shared_runs.py` | the simulator (17 tests, about half a minute); the store (8 tests) |

## Use

```python
from psa import Bed, Cycle, Sorbent, breakthrough, simulate, simulate_fine

r = simulate(Cycle(purity=0.93))            # finds the product flow for 93 %
print(r.recovery, r.bed_size, r.energy, r.steady)

r = simulate(Cycle(product_flow=1.8))       # product flow given: purity is the answer
r = simulate_fine(Cycle(purity=0.93, t_ad=45.0))          # 20, then 40 cells
r = simulate(Cycle(purity=0.93, bed=Bed(wall_h=10.0), sorbent=Sorbent(d_p=1e-3)))

b = breakthrough(flow=15.0, P=6e5, t_end=200.0, cells=60, save=(60.0, 120.0))
b.t, b.y_out, b.T_out, b.profiles           # curves at the outlet, profiles inside
```

The programs of a chapter add `companion/` to `sys.path`, as in `tables.py`; under pytest `conftest.py` does it.
Flows are per m2 of the cross section of ONE bed. For a bed of area A multiply by A; purity, recovery, bed size
factor and specific energy do not depend on A while the wall is adiabatic. `Result.trace` holds time, the two bed
pressures, the tank pressure and the O2 fraction at the product end of bed A over one cycle; `Result.profiles`
holds z, y, q, T, P at the end of each step (`"adsorb A"`, `"adsorb B"`: B is then the bed being purged).
Always look at `r.steady`, `r.stored` and `r.T_drift`.

## Equations

Per volume of bed, i = N2, O2, Ar; u is the superficial velocity, eps_t = eps_b + (1 - eps_b) eps_p counts the gas
between and inside the pellets, rho_b = (1 - eps_b) rho_p.

1. Moles: `eps_t dc_i/dt + rho_b dq_i/dt = -d(u c_i)/dz + d/dz( eps_b D_ax c dy_i/dz )`
2. Uptake (LDF): `dq_i/dt = k_i (q_i* - q_i)`
3. Equilibrium: `q_i* = qmax b_i p_i / (1 + sum b_j p_j)`, `b_i = b0_i exp(Q_i / R T)`. Argon has the constants of O2.
4. Rate: `1/k_i = K_i ( r^2 / (15 eps_p D_p) + r / (3 k_f) )`, `K_i = rho_p q_i*/c_i` at the local state,
   `D_p = D_m D_K / (D_m + D_K) / tau`, `k_f d_p / D_m = 2 + 1.1 Sc^(1/3) Re^0.6`
5. Dispersion: `D_ax = g D_m + v d_p / (Pe (1 + g D_m/(v d_p)))`, `g = 0.45 + 0.55 eps_b`, `v = u/eps_b`
6. Energy, one temperature for gas and zeolite:
   `d/dt[ eps_t sum c_i (h_i - R T) + rho_b (c_s (T-T0) + sum q_i (h_i - Q_i)) ]`
   `= -d(u sum c_i h_i)/dz + d/dz(lambda dT/dz) + (4 h_w/D)(T_w - T)`, `h_i = cp_i (T - T0)`,
   `lambda = lambda_0 + u c cp d_p / 2`. With h_w = 0 the bed is adiabatic.
7. Pressure drop (Ergun): `-dP/dz = 150 mu (1-eps_b)^2 u/(eps_b^3 d_p^2) + 1.75 rho (1-eps_b) u|u|/(eps_b^3 d_p)`
8. Gas: `P = R T sum c_i`
9. Valve of size C, mol/(s Pa) per m2 of bed: `n = C P_1` if `P_2/P_1 <= 0.5`, otherwise
   `n = C P_1 sqrt(1 - ((P_2/P_1 - 0.5)/0.5)^2)`; linear in the last 0.1 % so that the flow goes smoothly to zero
10. Tank: ideal gas, well mixed, at the feed temperature; a constant flow leaves it
11. Energy use: `W = N n R T (g/(g-1)) (r^((g-1)/(N g)) - 1) / eta` for the feed and, below ambient, for the waste

Results: recovery = O2 in product / O2 in feed; productivity = mol O2/(kg s) with the zeolite of both beds; bed size
factor = kg of zeolite of both beds per Nm3/h of product; all from one closed cycle.

## Numerics, in the order of `Column.step`

- Finite volumes; what leaves a cell enters the next, so moles and energy are kept to rounding error.
- Faces carry the upwind mole fraction plus half a limited slope (superbee); `limited=False` gives plain upwind.
- **The pressure is implicit.** Put Ergun or a valve as `J = g (P_left - P_right)` with g from the last step. The moles
  in a cell after the step are linear in the flows, so `P = R T sum c_i` is a tridiagonal system for the new
  pressures. Without this the step would have to be about a microsecond.
- **The uptake is implicit in its own cell.** With `q* = a c` (a from the last step) and `f = 1 - exp(-k dt)`,
  `q_new = q + f (a c_new - q)`, and c_new follows by hand from the moles in the cell; it cannot become negative.
- The step is chosen so that at most half of the gas of a cell leaves it (and at most 0.1 s).
- Two beds are one row of cells, joined at their product ends by a valve face. The second half of a cycle is the
  first with the beds exchanged, so the program runs half cycles and reads the row backwards between them.
- **Reaching the steady cycle.** Gas and loading settle in some ten cycles. The temperature profile needs several
  hundred (in a real plant: many hours), because the heat leaves only with the slow net flow. So every run starts from
  the stored steady state of the base case (`start.npz`), and after every ten half cycles the slow drift of T is
  extended by `leap` = 400/cells half cycles in one go. `cold=True` starts from a bed at one temperature;
  `leap=0` computes every half cycle.
- With `purity` set, a controller changes the product flow after each half cycle until the purity is met.

Checked against a separate solver of the same equations (method of lines, implicit, step chosen by its error) at 40
cells and a product flow of 2.119: 92.7 % O2 and 61.0 % recovery there, 93.0 and 61.2 here. Most of the difference is
the time step: a step five times shorter gives 92.8 and 61.1 here.

Two grids: fast = 20 cells per bed, fine = 40. `expected/grid.txt` has the error of both. Trends from the fast grid
are safe, its recovery is too low by the amount given there.

## Parameters and sources

Values are in `data/constants.yml` (names `lilsx_*`, `psa_*`, `heat_capacity_*`), each with its tag.

| Parameter | Value | Source |
|---|---|---|
| qmax, b0, Q; c_s; rho_p; eps_p; eps_b; tau | 2.29 mol/kg ...; 1172 J/(kg K); 1035 kg/m3; 0.33; 0.39; 3 | Sun et al. 2023, Tables 1, 2, 4 |
| forms of 4 and 5 | | Sun et al. 2023, Table 1 |
| Pe | 2 | Zhang et al. 2024, Eq. 2, at high velocity |
| argon as oxygen | | Zhang et al. 2024, section 2.2, make the same choice |
| d_p, pore radius | 1.6 mm, 0.15 um | assumed |
| D_m, mu, cp of N2 and O2 | | assumed (recalled values) |
| `lambda_0` | 0.3 W/(m K) | assumed; the paper gives it for the solid |
| bed 1.2 m, step times, valve sizes, tank, compressor efficiency 0.65 | | assumed, chosen for teaching |

## Run time

One time step costs about 1 ms, so half a cycle of the base case takes about 0.6 s on 20 cells and about twice that on
40 (measured on a busy PC). Hence, for one run that looks for the flow at 93 %:

| Mode | Half cycles | Time | Error of the recovery |
|---|---|---|---|
| `simulate(cy, tol=1e-3)`: quick, for parameter studies | 50 to 60 | about 1 min | at most 0.4 points more than the next line (three cases tried) |
| `simulate(cy)`: fast grid, tighter end | 100 to 240 | 2 to 4 min, more on a full machine | grid: -3.0 % of the value (59.4 instead of 61.2 points) |
| `simulate_fine(cy)` | the same + up to 80 | 4 to 6 min | grid: -0.2 % |
| `cells=10` or `15` | | shorter | -17 % and -6 %: only to try a program |

The base case itself starts at its steady state and needs about 20 s. Run several cases side by side with
`ProcessPoolExecutor`, as `tables.py` does. That program is slower than a minute because it asks for the tight end
(about four minutes for a table, half an hour for all); `base_case.py` needs two to three minutes, `validate_sun.py` some ten.
A cycle far from the base case (no equalisation, VPSA) needs the most half cycles; look at `r.steady`.

## The store of finished runs

`shared_runs.py` makes its key from the four program files as they were imported, `start.npz`, the constants read at import and
the arguments. A run is neither read nor stored when a part of the simulator was replaced, an array was changed in place, or a
program file changed on disk after the import. `PSA_NO_STORE=1` calculates everything anew.

## Validation (`expected/validate_sun.txt`)

Sun et al. 2023 measured a small four-bed rapid PSA (40 g of 0.45 mm LiLSX per bed, 6 s cycle, 248/102 kPa). The
isotherm, geometry, steps and flows are theirs. The purge is not in the paper; it is set so that the highest pressure
is the measured one. No constant is fitted to a purity.

| Feed 16, product 1.2 L/min | Purity % | Recovery % | Pressure after equalising |
|---|---|---|---|
| experiment | 92.6 | 31.4 | 169 kPa |
| model of the paper (its case 3) | 93.2 | 32.4 | |
| this simulator | 95.3 | 34.1 | 161 kPa |

Over the seven product flows of their Fig. 2(b) the simulator gives 0.1 to 3.9 points too much purity, 2.8 on average;
it follows the fall of the purity with the product flow, but starts to fall too late. The bed temperature swings
between 294 and 308 K (paper: 290 to 308 K, simulated). The simulator is thus optimistic, as an ideal bed must be.

Every run goes on until the cycle is steady: `settle` in `validate_sun.py` tests the gas stored in a cycle, the purity, the
temperatures and the highest pressure, and `validate_sun.txt` prints the result of the test for each run. 120 to 180 half
cycles are needed, 610 without heat to the wall, although the temperature profile is moved ahead after every 20 (without
that, 280 to 310 half cycles and the same purity within 0.01 point). An older version stopped after 90 half cycles, when the
gas in the beds still changed by 0.5 % of the feed; its purities for that figure were 0.05 to 0.4 points higher (mean difference 2.9, largest 4.0).

The paper feeds air at 310 K (its Table 2), here it enters at 298 K; with 310 K the purity changes by less than
0.05 point (feed 16, product 1.2 L/min). Its own model has no argon (79 % N2, 21 % O2), so its purity is not limited to 95.7 %.

What stays open: the purge flow, the valves and the tank of the experiment; the condition of its L/min (we take 25 C,
1 atm); the unit in their correlation Pe = 3.35 r_p (we read r_p in mm, 0.75; more mixing lowers the purity); the
step times in the paper add up to 5.5 s while it states about 6 s (we use 2 s of purge instead of 1.5 s). The
recoveries in their Fig. 2(b) do not fit a constant feed of 16 L/min, so for the figure the feed is the one that their
own purity and recovery imply; recovery is therefore not an independent test there. This is one small apparatus: the
simulator has NOT been validated for a hospital-size bed, for 1.6 mm pellets, or for heat over many hours.

## Reading the tables

- Altitude: the compressor is taken to hold the stated pressure everywhere. The bed then even gains, because it is
  emptied to a lower pressure; the price is the energy and the larger volume of thin air that the compressor must take in.
- Feed temperature: a warm feed helps in this model because the lower part of an adiabatic bed runs up to 10 K colder
  than the feed. Dry air and the one-site isotherm are assumed; water in warm air, which hurts a real plant, is not in it.
- Leaks: a closed waste valve that passes 1 % of its open flow costs 2 points of recovery at the same purity.
- Lines with * were still moving slowly (temperature) after 240 half cycles: read them as approximate.
- `variants`: the VPSA line has its own valve sizes and pellets like the base case; its velocity of about 1 m/s upwards
  would lift the pellets at these pressures, so that bed must be wider or shorter in a real design.
- Cycle time: a short cycle needs less zeolite and more air. Below about 20 s of adsorption the pressures no longer
  reach their ends through these valves.

## Limits

- Dry feed. No water, CO2 or guard layer: real beds lose capacity to them. New zeolite, no ageing.
- One-site Langmuir for LiLSX and Ar = O2: selectivity at low pressure is underestimated (Ch 9, last lessons).
- No dead volume in heads and pipes, no maldistribution, no channelling along the wall, ideal valves that open at once.
- The feed receiver has a constant pressure; the vacuum pump a constant suction pressure. With VPSA all waste is
  counted at the suction pressure, so the energy of the pump is on the high side.
- `energy` holds only the compressor and vacuum pump with an assumed efficiency; no dryer, no cooling, no controls.
- Results are therefore the upper side of what a plant does. A design needs a margin and a test.
