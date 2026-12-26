# Numbers of the running project

Written by `companion/design/publish.py`; do not edit here.
Read a value by its key with `bookdata.read` (chapter "design").
The plant is a textbook example: nothing here is approved or ready for
patients. `assumed` = chosen for teaching. Nm3: dry, 0 C, 101.325 kPa.
Pressures of the process are absolute.

## `demand.py`

| Key | Value | Unit | Formula or meaning | Tag | Chapter |
|---|---|---|---|---|---|
| `demand_base_average` | 19.06 | Nm3/h | ordinary day of the first year: mean flow over 24 hours, product gas | computed | 20 |
| `demand_base_busiest_hour` | 23.12 | Nm3/h | ordinary day of the first year: mean flow of the busiest hour, product gas | computed | 20 |
| `demand_base_peak` | 26.18 | Nm3/h | ordinary day of the first year: busiest hour plus 1.645 s of patient number, product gas | computed | 20 |
| `demand_base_short_peak` | 37.36 | Nm3/h | ordinary day of the first year: peak plus the 15-minute event, product gas | computed | 20 |
| `demand_winter_average` | 20.49 | Nm3/h | winter day of the first year: mean flow over 24 hours, product gas | computed | 20 |
| `demand_winter_busiest_hour` | 24.64 | Nm3/h | winter day of the first year: mean flow of the busiest hour, product gas | computed | 20 |
| `demand_winter_peak` | 27.81 | Nm3/h | winter day of the first year: busiest hour plus 1.645 s of patient number, product gas | computed | 20 |
| `demand_winter_short_peak` | 38.99 | Nm3/h | winter day of the first year: peak plus the 15-minute event, product gas | computed | 20 |
| `demand_design_average` | 24.98 | Nm3/h | winter day after 10 years of growth: mean flow over 24 hours, product gas | computed | 20 |
| `demand_design_busiest_hour` | 30.03 | Nm3/h | winter day after 10 years of growth: mean flow of the busiest hour, product gas | computed | 20 |
| `demand_design_peak` | 33.54 | Nm3/h | winter day after 10 years of growth: busiest hour plus 1.645 s of patient number, product gas | computed | 20 |
| `demand_design_short_peak` | 44.72 | Nm3/h | winter day after 10 years of growth: peak plus the 15-minute event, product gas | computed | 20 |
| `demand_emergency_average` | 58.45 | Nm3/h | outbreak in winter after 10 years: 40 extra patients, no planned operations; mean flow | computed | 20 |
| `demand_design_day_volume` | 599.6 | Nm3/d | winter day after 10 years of growth: volume of one day | computed | 20 |
| `demand_design_profile` | 24 values | Nm3/h | winter day after 10 years of growth: mean flow of hours 0 to 23 | computed | 20 |
| `demand_event_volume` | 2.795 | Nm3 | extra gas of the short event | computed | 20 |
| `demand_beds` | 200 | - | beds | assumed | 20 |
| `demand_occupancy` | 0.85 | - | occupied part of the beds | assumed | 20 |
| `demand_leak` | 0.05 | - | part of the supply lost as leaks | assumed | 20 |
| `demand_growth_rate` | 0.02 | 1/year | growth of demand | assumed | 20 |
| `demand_event_duration` | 15 | min | duration of the short event | assumed | 20 |
| `demand_outbreak_duration` | 14 | d | duration of the emergency | assumed | 20 |
| `demand_outbreak_patients` | 40 | - | extra patients in the emergency | assumed | 20 |
| `demand_horizon` | 10 | year | planning horizon: the least life asked of a plant | document | 20 |

## `outdoor.py`

| Key | Value | Unit | Formula or meaning | Tag | Chapter |
|---|---|---|---|---|---|
| `site_herat_pressure_standard` | 90.093 | kPa | Herat: standard-atmosphere pressure at the height of the city (elevation constant) | computed | 21 |
| `site_herat_pressure_measured` | 90.4383 | kPa | Herat: mean of the 12 monthly station pressures | computed | 21 |
| `site_herat_temperature_mean` | 16.2083 | C | Herat: mean of the 12 monthly mean temperatures | computed | 21 |
| `site_herat_temperature_hot` | 42 | C | Herat: hot design temperature: halfway between the mean daily maximum of the hottest month and the record, rounded up; the rule is assumed | computed | 21 |
| `site_herat_temperature_cold` | -15 | C | Herat: cold design temperature: halfway between the mean daily minimum of the coldest month and the record, rounded down; the rule is assumed | computed | 21 |
| `site_herat_temperature_record_max` | 46 | C | Herat: highest temperature on record at the station up to 1983 | data | 21 |
| `site_herat_temperature_record_min` | -26.7 | C | Herat: lowest temperature on record at the station up to 1983 | data | 21 |
| `site_herat_water_pressure_hot` | 1.28 | kPa | Herat: highest monthly mean water vapour pressure, used on the hot day | data | 21 |
| `site_herat_humidity_hot` | 0.1561 | - | Herat: relative humidity of the hot design day (fraction) | computed | 21 |
| `site_herat_dew_point_hot` | 10.6457 | C | Herat: dew point of the outdoor air on the hot design day | computed | 21 |
| `site_herat_temperature_wet` | 21.2 | C | Herat: wet case: mean daily minimum of the month with most water vapour, taken as saturated (assumed) | data | 21 |
| `site_herat_water_pressure_wet` | 2.5126 | kPa | Herat: water vapour pressure of the wet case | computed | 21 |
| `site_herat_free_air_hot` | 1.3163 | m3/Nm3 | Herat: outdoor air volume that holds one Nm3 of dry air on the hot design day | computed | 21 |
| `site_kabul_pressure_standard` | 81.5903 | kPa | Kabul: standard-atmosphere pressure at the height of the city (elevation constant) | computed | 21 |
| `site_kabul_pressure_measured` | 82.0042 | kPa | Kabul: mean of the 12 monthly station pressures | computed | 21 |
| `site_kabul_temperature_mean` | 12.05 | C | Kabul: mean of the 12 monthly mean temperatures | computed | 21 |
| `site_kabul_temperature_hot` | 35 | C | Kabul: hot design temperature: halfway between the mean daily maximum of the hottest month and the record, rounded up; the rule is assumed | computed | 21 |
| `site_kabul_temperature_cold` | -17 | C | Kabul: cold design temperature: halfway between the mean daily minimum of the coldest month and the record, rounded down; the rule is assumed | computed | 21 |
| `site_kabul_temperature_record_max` | 37.7 | C | Kabul: highest temperature on record at the station up to 1983 | data | 21 |
| `site_kabul_temperature_record_min` | -25.5 | C | Kabul: lowest temperature on record at the station up to 1983 | data | 21 |
| `site_kabul_water_pressure_hot` | 1.08 | kPa | Kabul: highest monthly mean water vapour pressure, used on the hot day | data | 21 |
| `site_kabul_humidity_hot` | 0.1923 | - | Kabul: relative humidity of the hot design day (fraction) | computed | 21 |
| `site_kabul_dew_point_hot` | 8.1185 | C | Kabul: dew point of the outdoor air on the hot design day | computed | 21 |
| `site_kabul_temperature_wet` | 15.3 | C | Kabul: wet case: mean daily minimum of the month with most water vapour, taken as saturated (assumed) | data | 21 |
| `site_kabul_water_pressure_wet` | 1.7351 | kPa | Kabul: water vapour pressure of the wet case | computed | 21 |
| `site_kabul_free_air_hot` | 1.4198 | m3/Nm3 | Kabul: outdoor air volume that holds one Nm3 of dry air on the hot design day | computed | 21 |

## `rules.py`

| Key | Value | Unit | Formula or meaning | Tag | Chapter |
|---|---|---|---|---|---|
| `rule_product_purity_min` | 0.9 | - | lowest oxygen fraction of oxygen 93; WHO asks for 93 +/- 3 % and an alarm below 90 % | document | 21 |
| `rule_product_purity_nominal` | 0.93 | - | nominal oxygen fraction, dry | document | 21 |
| `rule_product_purity_max` | 0.96 | - | highest oxygen fraction of oxygen 93 | document | 21 |
| `rule_product_purity_alarm_uk` | 0.94 | - | United Kingdom only: the plant is isolated below 94 %, stricter than WHO | document | 21 |
| `rule_product_analyser_error` | 0.01 | - | accuracy asked of the oxygen monitor, +/- | document | 21 |
| `rule_product_dew_point` | -46 | C | product drier than this, at atmospheric pressure (67 ppm water by volume) | document | 21 |
| `rule_product_dew_point_measured` | -79 | C | dew point measured in the product of a pilot plant fed with air of +3 C pressure dew point | document | 21 |
| `rule_delivery_pressure_min` | 300 | kPa | lowest outlet pressure, gauge (gauge is our reading: the text does not say); alarm below it | document | 21 |
| `rule_delivery_pressure_max` | 600 | kPa | highest outlet pressure, gauge (our reading) | document | 21 |
| `rule_delivery_pipeline_nominal` | 400 | kPa | nominal pressure of the oxygen pipeline, gauge | document | 21 |
| `rule_delivery_pipeline_loss` | 0.05 | - | largest pressure loss from the plant to the outlet, as a part of the nominal pressure | document | 21 |
| `rule_delivery_ward_test_flow` | 40 | L/min | test flow of one ordinary oxygen outlet | document | 21 |
| `rule_feed_air_compressor_pressure_min` | 750 | kPa | least pressure of the feed-air compressor, gauge (our reading) | document | 21 |
| `rule_feed_air_dryer_alarm` | 3 | C | alarm when the pressure dew point of the dryer is above this | document | 21 |
| `rule_feed_air_generator_inlet_dew_point` | 3 | C | pressure dew point of the feed that a maker asks for (ISO 8573-1 class 1.4.1) | document | 21 |
| `rule_feed_air_air_factor` | 11 | - | Nm3 of feed air per Nm3 of product at 93 %, models PO 220 N to PO 2000 N; 10.9 to 15.3 for the smaller models | document | 21 |
| `rule_feed_air_air_factor_second` | 11 | - | the same at 93 % and 7 bar, model IM-GO 120 (11.5 Nm3/h) | document | 21 |
| `rule_site_limits_temperature_min` | 10 | C | lowest outdoor temperature at which WHO asks for full output (minimum range) | document | 21 |
| `rule_site_limits_temperature_max` | 40 | C | highest outdoor temperature at which WHO asks for full output (minimum range) | document | 21 |
| `rule_site_limits_elevation_who` | 1000 | m | highest site of the minimum range of WHO | document | 21 |
| `rule_site_limits_elevation_path` | 2000 | m | elevation that the PATH brief asks a plant to reach at least | document | 21 |
| `rule_energy_specific_typical` | 1.2 | kWh/Nm3 | conventional PSA plant, product at 65 psig (4.5 bar gauge); 'notable variation' | document | 21 |
| `rule_energy_specific_vsa` | 0.39 | kWh/Nm3 | VSA, product at only 2.7 psig, before any booster; per Nm3 of 'total flow' | document | 21 |
| `rule_energy_small_unit_low` | 1450 | kWh/t | measured, small generator with zeolite 5A, 95 %, 5.5 bar gauge: low end | document | 21 |
| `rule_energy_small_unit_high` | 1530 | kWh/t | the same: high end | document | 21 |
| `rule_energy_compression_only` | 0.621 | kWh/Nm3 | CALCULATED compression work of a pilot plant per Nm3 of O2 at 93.3 %, efficiency 0.76; no dryer, no losses, so a lower bound | document | 21 |
| `rule_compressor_overall_efficiency` | 0.76 | - | overall efficiency (against isentropic) taken from a maker's data sheet of small screw compressors | document | 21 |
| `rule_adsorbent_column_mass` | 8.69 | kg | zeolite in ONE of the two columns of the pilot plant | document | 21 |
| `rule_adsorbent_product_flow` | 1.7 | kg/h | product of the pilot plant at 93.3 % | document | 21 |
| `rule_adsorbent_recovery` | 0.39 | - | recovery of oxygen of the pilot plant at 93.3 %; 0.32 at 94.7 % and 0.44 at 89.4 % | document | 21 |
| `rule_adsorbent_rapid_low` | 41 | kg/(t/d) | bed size factor of a laboratory rapid cycle of 3 to 9 s; not a hospital plant | document | 21 |
| `rule_valves_service_soft` | 1500000 | cycles | first check of a VSA butterfly valve; bearings and seals of its actuator are replaced | document | 21 |
| `rule_valves_service_seat` | 3000000 | cycles | replacement of bearings, seals and seat of the same valve | document | 21 |
| `rule_valves_cycle_time` | 120 | s | example of a full cycle of a two-bed plant, to count strokes | assumed | 21 |
| `rule_valves_hours_per_year` | 8760 | h | a plant that runs all year | assumed | 21 |
| `rule_life_plant` | 10 | year | least life asked of the plant | document | 21 |
| `rule_feed_air_recovery` | 0.4036 | - | recovery that an air factor of 11 means at 93 % | computed | 21 |
| `rule_adsorbent_per_flow` | 14.7 | kg/(Nm3/h) | zeolite of both columns per Nm3/h of product, pilot plant at 93.3 %; the published bed size factor counts one column only | computed | 21 |
| `rule_energy_small_unit_low_per_nm3` | 2.07 | kWh/Nm3 | low end of the small generator, per Nm3 of oxygen | computed | 21 |
| `rule_energy_small_unit_high_per_nm3` | 2.184 | kWh/Nm3 | high end of the small generator, per Nm3 of oxygen | computed | 21 |
| `rule_compressor_minimum_efficiency_300cfm` | 0.6923 | - | least package isentropic efficiency allowed in the USA, air-cooled, fixed speed, 300 cfm (510 m3/h) | computed | 21 |
| `rule_valves_strokes_per_year` | 262800 | 1/year | openings of one valve in a year at the example cycle | computed | 21 |

## `process.py`

| Key | Value | Unit | Formula or meaning | Tag | Chapter |
|---|---|---|---|---|---|
| `train_count` | 2 | - | equal trains: one on duty + one reserve | assumed | 23 |
| `train_beds` | 2 | - | beds of one train | assumed | 23 |
| `train_capacity` | 35 | Nm3/h | product of ONE train, 93 % O2 | assumed | 23 |
| `product_purity` | 0.93 | - | mole fraction of O2, dry | assumed | 22 |
| `recovery_design` | 0.45 | - | psi, rounded from recovery_estimate | assumed | 22 |
| `recovery_factor_ageing` | 0.91 | - | f_age: water, ageing, flow | assumed | 22 |
| `vessel_inner_diameter` | 0.6 | m | D, the same for every bed | assumed | 22 |
| `bed_height` | 1.2 | m | L of the zeolite | assumed | 22 |
| `bed_guard_height` | 0.15 | m | activated alumina at the feed end | assumed | 22 |
| `bed_balls_height` | 0.15 | m | inert balls above the zeolite | assumed | 22 |
| `bed_pellet_diameter` | 0.0016 | m | d_p of the zeolite | assumed | 22 |
| `cycle_pressurise_time` | 7 | s | t_pr | assumed | 22 |
| `cycle_adsorb_time` | 32 | s | t_ad | assumed | 22 |
| `cycle_equalise_time` | 4 | s | t_eq | assumed | 22 |
| `feed_pressure` | 6 | bar | receiver, absolute | assumed | 22 |
| `feed_valve_full_at` | 4 | bar | bed pressure (absolute) at which the feed valve opens fully | assumed | 22 |
| `feed_temperature` | 25 | C | air to the beds | assumed | 22 |
| `feed_pressure_dew_point` | 3 | C | air after the dryer | assumed | 22 |
| `train_mtbf` | 2000 | h | mean time between failures of one train | assumed | 23 |
| `train_mttr` | 48 | h | mean time to repair of one train | assumed | 23 |
| `train_common_cause` | 0.1 | - | beta: failures that stop both | assumed | 23 |
| `train_planned_hours` | 100 | h/year | t_p, planned work | assumed | 23 |
| `grid_outage_fraction` | 0.05 | - | u_grid, time without grid | assumed | 23 |
| `generator_failure` | 0.02 | - | u_gen, chance it fails | assumed | 23 |
| `backup_time_decide` | 2 | h | to notice and to order | assumed | 23 |
| `backup_time_deliver` | 10 | h | normal delivery of cylinders | assumed | 23 |
| `backup_time_delay` | 12 | h | closed road or closed supplier | assumed | 23 |
| `backup_duration_required` | 24 | h | decide + deliver + delay | assumed | 23 |
| `backup_volume` | 720 | Nm3 | max(24 h x design mean, 12 h x outbreak mean), rounded up | assumed | 23 |
| `plant_capacity` | 70 | Nm3/h | trains x capacity of one train; both running | computed | 23 |
| `plant_trains_needed` | 1 | - | N = ceil(peak / train capacity); the plant has N + 1 | computed | 23 |
| `plant_load_average` | 0.714 | - | design-day mean / capacity of the duty train | computed | 23 |
| `plant_load_peak` | 0.958 | - | design peak / capacity of the duty train | computed | 23 |
| `plant_load_emergency` | 0.835 | - | outbreak mean / capacity of both trains; no reserve left | computed | 23 |
| `plant_event_tank_gas` | 2.43 | Nm3 | (short peak - train capacity) x event time; from the tank | computed | 23 |
| `plant_beds` | 4 | - | trains x beds per train | computed | 23 |
| `recovery_factor_model` | 0.921 | - | measured / simulated recovery, Sun et al. 2023: 31.4 / 34.1 | computed | 22 |
| `recovery_factor_dead_gas` | 0.879 | - | (1 - x_top)/(1 + x_low), gas in heads and guard layer | computed | 22 |
| `recovery_factor_dead_gas_bed` | 0.894 | - | the same with the flows of the 0.60 m bed itself; sensitivity only, the design keeps recovery_factor_dead_gas | computed | 22 |
| `recovery_factor_dead_gas_filled` | 0.878 | - | flows of the bed, and no balls above the end of the strainer of N2: the vessel as it can be filled | computed | 22 |
| `recovery_estimate` | 0.45 | - | psi_sim f_model f_dead f_age; the design value is rounded | computed | 22 |
| `feed_flow` | 345.2 | Nm3/h | F = y_P P / (y_F psi), dry air to one train at full load | computed | 22 |
| `feed_flow_molar` | 4.278 | mol/s | the same flow in moles | computed | 22 |
| `feed_flow_simulated` | 343.5 | Nm3/h | g_F A f: air that the simulator lets into the 0.60 m bed in the project cycle, f = 0.979 of the base cycle; feed_flow is what the balance asks for | computed | 22 |
| `feed_product_simulated` | 34.8 | Nm3/h | F_sim y_F psi/y_P: product with that air and recovery 0.45, sea level | computed | 22 |
| `feed_air_factor` | 9.86 | - | F / P, Nm3 of dry air per Nm3 of product | computed | 22 |
| `feed_free_air_herat_hot` | 454 | m3/h | F x outdoor m3 per Nm3; one train, hot day in Herat | computed | 22 |
| `bed_diameter_needed` | 0.595 | m | D = sqrt(4 n_F / (pi g_F)), g_F from the simulator | computed | 22 |
| `bed_diameter_needed_site` | 0.599 | m | D x sqrt(g_F,base / g_F), small feed valve, Herat pressure | computed | 22 |
| `bed_area` | 0.2827 | m2 | A = pi D^2 / 4 | computed | 22 |
| `bed_zeolite_volume` | 0.3393 | m3 | V = A L | computed | 22 |
| `bed_bulk_density` | 631.4 | kg/m3 | rho_b = (1 - eps_b) rho_p | computed | 22 |
| `bed_zeolite_mass` | 214.2 | kg | m = rho_b A L, one bed | computed | 22 |
| `plant_zeolite_mass` | 857 | kg | m x beds of the plant | computed | 22 |
| `bed_size_factor` | 12.24 | kg h/Nm3 | zeolite of one train / its capacity | computed | 22 |
| `bed_guard_mass` | 36.9 | kg | alumina of one bed, bulk density x A x height | computed | 22 |
| `vessel_shell_length` | 1.5 | m | cylindrical part: guard layer + zeolite + inert balls | computed | 22 |
| `vessel_volume` | 0.4807 | m3 | A x shell length + 2 heads of pi D^3 / 24 (2:1 elliptical) | computed | 22 |
| `bed_velocity_up_max` | 0.258 | m/s | u = C P_F R T / P when the feed valve opens, superficial; P of the sea-level base case | computed | 22 |
| `bed_lift_velocity` | 0.376 | m/s | Ergun gradient = weight of the bed, same pressure | computed | 22 |
| `bed_lift_ratio` | 0.686 | - | u / u_mf at opening; allowed up to fluidization_margin | computed | 22 |
| `bed_lift_ratio_full` | 0.654 | - | the same when the second stage opens the valve fully | computed | 22 |
| `bed_lift_ratio_one_stage` | 1.009 | - | the same if the valve opened fully at once: NOT allowed | computed | 22 |
| `bed_lift_ratio_equalise` | 0.615 | - | largest u / u_mf while equalising, from the simulator | computed | 22 |
| `recovery_simulated_project` | 0.605 | - | simulator with the project cycle, fast grid; base case 0.594 | computed | 22 |
| `bed_velocity_down_max` | 0.633 | m/s | u = C_eq P_H R T / P_L, start of equalisation, downwards | computed | 22 |
| `feed_valve_start_flow` | 5.77 | mol/s | C P_F A, choked, first stage, one bed | computed | 22 |
| `feed_valve_full_flow` | 8.48 | mol/s | C P_F A, choked, fully open, one bed | computed | 22 |
| `bed_pressure_drop` | 0.0102 | bar | Ergun x L, adsorption at full load | computed | 22 |
| `bed_pressure_drop_max` | 0.0414 | bar | Ergun x L, choked feed valve; upper bound | computed | 22 |
| `bed_nitrogen_needed` | 0.668 | mol/kg | (n_N,F - n_N,P) t_half / m | computed | 22 |
| `bed_nitrogen_swing` | 0.923 | mol/kg | equilibrium swing + void gas, isothermal | computed | 22 |
| `bed_nitrogen_used` | 0.724 | - | needed / swing | computed | 22 |
| `cycle_time` | 86 | s | 2 (t_pr + t_ad + t_eq) | computed | 22 |
| `cycle_half_time` | 43 | s | t_pr + t_ad + t_eq | computed | 22 |
| `cycles_per_year` | 366698 | 1/year | 8760 x 3600 / t_cycle, a train that never stops | computed | 22 |
| `cycles_in_life` | 3666977 | - | cycles per year x 10 years, never stopped: upper bound | computed | 22 |
| `cycle_pressure_low` | 1.045 | bar | lowest mean bed pressure, absolute, simulated at sea level | computed | 22 |
| `cycle_pressure_high` | 5.931 | bar | highest mean bed pressure, absolute, simulated | computed | 22 |
| `product_pressure_min` | 5.46 | bar | lowest tank pressure, absolute, sea level, large feed valve | computed | 22 |
| `product_pressure_min_herat` | 4.82 | bar | the same in Herat with the small feed valve only: lower bound | computed | 22 |
| `equalise_valve_flow` | 7.63 | mol/s | C P A, choked, first moment, upper bound | computed | 22 |
| `balance_feed_n2` | 269.63 | Nm3/h | y_i,air F, one train | computed | 22 |
| `balance_feed_o2` | 72.33 | Nm3/h | y_i,air F, one train | computed | 22 |
| `balance_feed_ar` | 3.23 | Nm3/h | y_i,air F, one train | computed | 22 |
| `balance_product_n2` | 1 | Nm3/h | y_i,P P, one train | computed | 22 |
| `balance_product_o2` | 32.55 | Nm3/h | y_i,P P, one train | computed | 22 |
| `balance_product_ar` | 1.45 | Nm3/h | y_i,P P, one train | computed | 22 |
| `balance_waste_n2` | 268.63 | Nm3/h | feed - product, one train | computed | 22 |
| `balance_waste_o2` | 39.78 | Nm3/h | feed - product, one train | computed | 22 |
| `balance_waste_ar` | 1.77 | Nm3/h | feed - product, one train | computed | 22 |
| `balance_waste_flow` | 310.2 | Nm3/h | F - P, dry, one train | computed | 22 |
| `balance_waste_o2_fraction` | 0.1283 | - | O2 in the waste / dry waste | computed | 22 |
| `water_intake_hot` | 4 | kg/h | F p_w/(P - p_w) M_w, one train, hot day in Herat | computed | 22 |
| `water_intake_wet` | 7.96 | kg/h | the same in the wet case of Herat | computed | 22 |
| `water_to_beds` | 0.324 | kg/h | F p_s/(P - p_s) M_w at the dryer dew point, 6.5 bar | computed | 22 |
| `water_condensate_hot` | 3.67 | kg/h | intake - to beds, hot day | computed | 22 |
| `water_condensate_wet` | 7.64 | kg/h | intake - to beds, wet case | computed | 22 |
| `availability_one_train` | 0.9651 | - | 1 - MTTR/(MTBF + MTTR) - t_p/8760 | computed | 23 |
| `availability_generation` | 0.99568 | - | 1 - U, at least one train runs with power | computed | 23 |
| `outage_hours_generation` | 37.9 | h/year | U x 8760: hours on stored gas | computed | 23 |
| `backup_duration_day` | 28.8 | h | backup volume / design-day mean, no train runs | computed | 23 |
| `backup_duration_outbreak` | 12.3 | h | backup volume / outbreak mean, no train runs | computed | 23 |
| `backup_duration_outbreak_one_train` | 30.7 | h | backup volume / (outbreak mean - one train) | computed | 23 |
| `unavailability_common` | 0.00234 | - | term of U: beta U1, one cause stops both trains | computed | 23 |
| `unavailability_double` | 0.00044 | - | term of U: ((1 - beta) U1)^2, two separate failures | computed | 23 |
| `unavailability_planned` | 0.00054 | - | term of U: 2 (t_p/8760) U1, failure during planned work | computed | 23 |
| `unavailability_power` | 0.001 | - | term of U: u_grid u_gen, no electricity | computed | 23 |

## `equipment.py`

| Key | Value | Unit | Formula or meaning | Tag | Chapter |
|---|---|---|---|---|---|
| `compressor_suction_flow` | 510 | m3/h | plate of the machine | assumed | 24 |
| `compressor_motor_power` | 55 | kW | nameplate, shaft output | assumed | 24 |
| `compressor_rated_gauge` | 7.5 | bar | gauge; the least value that WHO asks for | assumed | 24 |
| `compressor_stages` | 1 | - | one oil-injected screw stage, fixed speed | assumed | 24 |
| `compressor_intake_drop` | 0.015 | bar | intake filter | assumed | 24 |
| `compressor_air_lost` | 0.03 | - | l: drains, leaks, control air | assumed | 24 |
| `compressor_flow_tolerance` | 0.05 | - | d: maker's tolerance | assumed | 24 |
| `compressor_cooler_approach` | 10 | K | aftercooler - outdoors | assumed | 24 |
| `dryer_plate` | 1200 | m3/h | refrigerated dryer, chosen size; holds ONLY if aftercooler and condenser take outdoor air by duct | assumed | 24 |
| `filter_fine_grade` | 0.01 | um | fine coalescing filter | assumed | 24 |
| `filter_coarse_grade` | 1 | um | coarse coalescing filter | assumed | 24 |
| `filter_oil_limit` | 0.01 | mg/m3 | total oil at the beds | assumed | 24 |
| `air_receiver_volume` | 6 | m3 | one per train, behind dryer and filters | assumed | 24 |
| `valve_count_train` | 10 | - | 2 x (two parallel feed valves, waste, product) + purge + equalising | assumed | 25 |
| `valve_waste_kv` | 60 | m3/h | waste valve alone | assumed | 25 |
| `valve_silencer_kv` | 80 | m3/h | clean silencer | assumed | 25 |
| `line_air_bore` | 0.053 | m | compressor to receiver, DN 50 | assumed | 25 |
| `line_feed_bore` | 0.053 | m | receiver to bed, DN 50 | assumed | 25 |
| `line_waste_bore` | 0.065 | m | bed to silencer, DN 65 | assumed | 25 |
| `line_vent_bore` | 0.154 | m | silencer to the open air, DN 150 | assumed | 25 |
| `line_equalise_bore` | 0.041 | m | bed to bed, DN 40 | assumed | 25 |
| `line_product_bore` | 0.021 | m | bed to buffer, DN 20 | assumed | 25 |
| `oxygen_buffer_volume` | 1 | m3 | one per train, at bed pressure | assumed | 26 |
| `oxygen_tank_volume` | 7 | m3 | delivery tank of the plant, all vessels together | assumed | 26 |
| `oxygen_tank_count` | 2 | - | equal vessels side by side, both open; one can be shut for a test | assumed | 26 |
| `oxygen_tank_volume_each` | 3.5 | m3 | one vessel | assumed | 26 |
| `oxygen_tank_bore` | 1.2 | m | inside diameter of one vessel | assumed | 26 |
| `oxygen_tank_wall_heat` | 5 | W/(m2 K) | h, still gas to the wall while the tank empties | assumed | 26 |
| `first_tank_volume` | 3 | m3 | before revision 2; only for the comparison | assumed | 26 |
| `first_generator_size` | 100 | kVA | before revision 2; only for the comparison | assumed | 29 |
| `plant_restart_time` | 15 | min | t_re, from a grid cut to accepted product; to be measured | assumed | 23 |
| `oxygen_tank_start` | 7 | bar | a train starts, absolute | assumed | 26 |
| `oxygen_tank_stop` | 8 | bar | the train idles, absolute | assumed | 26 |
| `delivery_booster_motor` | 2.2 | kW | one per train, oil-free; a non-return bypass lets gas pass it | assumed | 26 |
| `filling_booster_flow` | 15 | Nm3/h | one for the plant; only spare product is filled | assumed | 26 |
| `filling_booster_stages` | 4 | - | N, cooled between | assumed | 26 |
| `filling_booster_motor` | 5.5 | kW | nameplate | assumed | 26 |
| `motor_efficiency` | 0.957 | - | ABB IE4, 55 kW, read by Ch 29 | assumed | 29 |
| `motor_power_factor` | 0.83 | - | the same motor | assumed | 29 |
| `motor_rated_current` | 100 | A | the same motor, 400 V | assumed | 29 |
| `motor_start_ratio` | 7.8 | - | k = I_start/I_n, same motor | assumed | 29 |
| `cable_section` | 35 | mm2 | copper, to the compressor | assumed | 29 |
| `cable_length` | 60 | m | board to compressor | assumed | 29 |
| `generator_dip_allowed` | 0.25 | - | largest dip of the voltage | assumed | 29 |
| `bed_air_temperature_hot` | 43.25 | C | outdoor 42 + aftercooler 10 - 8.75 at the dryer: air to the beds, hot day, Herat | computed | 24 |
| `compressor_suction_needed` | 501 | m3/h | V = F (P0/(P1 - p_w)) (T1/T0)/((1 - l)(1 - d)), hot day, Herat | computed | 24 |
| `compressor_discharge_pressure` | 7.1 | bar | P2 = P_receiver + swing/2 + losses at the end of filter life | computed | 24 |
| `compressor_discharge_gauge` | 6.2 | bar | P2 - P_atm in Herat, gauge; the set pressure | computed | 24 |
| `compressor_pressure_ratio` | 8.01 | - | P2/(P_atm - dP_filter), Herat | computed | 24 |
| `compressor_package_efficiency` | 0.736 | - | isentropic / electric power of the package, sheet of GA45VSD | computed | 24 |
| `compressor_power_duty` | 45.3 | kW | P1 V 3.5 (r^(2/7) - 1)/eta, electric, full product, hot day | computed | 24 |
| `compressor_power_rated` | 53.8 | kW | the same with the full plate and 7.5 bar gauge: for the supply | computed | 24 |
| `compressor_shaft_power` | 49.4 | kW | (package - fan) x motor efficiency; must be below the nameplate | computed | 24 |
| `compressor_motor_limit_herat` | 54.2 | kW | nameplate x factor of ABB for 42 C (below 1000 m) | computed | 24 |
| `compressor_isentropic_temperature` | 298 | C | T1 r^(2/7), dry one-stage machine: too hot, so oil injection | computed | 24 |
| `compressor_two_stage_saving` | 0.148 | - | 1 - 2 (r^(1/7) - 1)/(r^(2/7) - 1), ideal gas work | computed | 24 |
| `compressor_delivery_cold` | 472 | Nm3/h | V (P1/P0)(T0/T1) at the cold design temperature: most air that the relief valves can meet | computed | 24 |
| `compressor_heat` | 45.3 | kW | all electric power leaves as heat in the cooling air | computed | 24 |
| `compressor_idle_share` | 0.265 | - | power unloaded / loaded, sheet of a GA 250-5.2 | computed | 24 |
| `compressor_vsd_saving` | 2.45 | kW | fixed speed - variable speed (4 % worse at full flow), mean day | computed | 24 |
| `compressor_condensate_wet` | 6.16 | kg/h | intake - saturated air behind the aftercooler, wet case | computed | 24 |
| `compressor_condensate_hot` | 0 | kg/h | the same on the hot day: the air stays unsaturated | computed | 24 |
| `dryer_condensate_wet` | 1.47 | kg/h | water behind the cooler - water to the beds, wet case | computed | 24 |
| `dryer_condensate_hot` | 3.67 | kg/h | the same on the hot day | computed | 24 |
| `dryer_inlet_temperature` | 52 | C | outdoor + approach of the aftercooler, hot day, Herat | computed | 24 |
| `dryer_flow` | 387 | m3/h | F/(1 - l) at 20 C and 1 bar, the state of the maker's plate | computed | 24 |
| `dryer_factor` | 0.349 | - | f_in f_room f_pressure, table of a maker, hot day, Herat | computed | 24 |
| `dryer_plate_needed` | 1110 | m3/h | V_plate = V/(f_in f_room f_pressure), Herat | computed | 24 |
| `dryer_plate_full_flow` | 1189 | m3/h | the same for the whole delivery of the compressor | computed | 24 |
| `dryer_plate_room_air` | 1280 | m3/h | the same if aftercooler and condenser take the 44 C air of the room: more than the chosen plate, so both must have outdoor air | computed | 24 |
| `dryer_power` | 2.1 | kW | 1100 W per 630 m3/h of the plate, scaled from one sheet | computed | 24 |
| `filter_loss_new` | 0.41 | bar | sum of the losses, compressor to receiver, clean | computed | 24 |
| `filter_loss_old` | 0.95 | bar | the same when the filters must be changed | computed | 24 |
| `filter_oil_before` | 10.17 | kg/year | 3 mg/m3 x flow x 8760 h, behind the compressor | computed | 24 |
| `filter_oil_after` | 0.034 | kg/year | 0.01 mg/m3 x flow x 8760 h, class 1 of oil | computed | 24 |
| `air_receiver_volume_needed` | 5.23 | m3 | V = R T dn_max/dP, range of the running surplus of the feed | computed | 24 |
| `air_receiver_swing` | 0.26 | bar | R T dn_max/V with the chosen volume | computed | 24 |
| `air_receiver_feed_peak` | 2.03 | - | largest / mean flow into the beds | computed | 24 |
| `air_receiver_load_cycle` | 100 | s | 4 V dP/(R T n_c), shortest load cycle of the compressor | computed | 24 |
| `valve_feed_kv_start` | 5.26 | m3/h | C A 1e5/sonic(1), first stage of the feed path | computed | 25 |
| `valve_feed_kv_full` | 7.73 | m3/h | the same, fully open | computed | 25 |
| `valve_feed_kv_second` | 2.47 | m3/h | full - first stage: the second of the two parallel feed valves | computed | 25 |
| `valve_waste_kv_simulated` | 18.6 | m3/h | the whole waste path of the simulator; the least size | computed | 25 |
| `valve_waste_path_kv` | 40.4 | m3/h | (sum 1/Kv^2)^(-1/2) of valve, pipe and silencer | computed | 25 |
| `valve_waste_time` | 11.6 | s | sum (dn/dP) dP/n, from the equalised pressure to 1.2 bar | computed | 25 |
| `valve_product_kv` | 4.64 | m3/h | C A 1e5/sonic(1) | computed | 25 |
| `valve_purge_kv` | 0.309 | m3/h | the same; set by an orifice | computed | 25 |
| `valve_equalise_kv` | 6.96 | m3/h | the same; smaller than in the base case, so the bed is not lifted | computed | 25 |
| `valve_openings_once` | 366698 | 1/year | 8760 x 3600/t_cycle: each feed, waste and product valve | computed | 25 |
| `valve_openings_twice` | 733395 | 1/year | twice that: purge and equalising valve | computed | 25 |
| `valve_openings_train` | 4400372 | 1/year | 12 openings a cycle, all ten valves: 8 x 1 + 2 x 2 | computed | 25 |
| `valve_service_years_once` | 4.09 | year | 1.5 million/openings, first service, never stopped | computed | 25 |
| `valve_service_years_twice` | 2.05 | year | the same for purge and equalising valve | computed | 25 |
| `instrument_air_flow` | 0.33 | Nm3/h | 10 strokes of 75 x 20 mm + 2 of 90 x 26 mm a cycle, 7 bar/(R T) | computed | 25 |
| `line_air_velocity` | 7.6 | m/s | n R T/(P A), compressor to receiver, hot day | computed | 25 |
| `line_air_drop` | 0.025 | bar | (f L/D + 30 f n_elbow + 1.5) rho v^2/2, compressor to receiver, hot day | computed | 25 |
| `line_feed_velocity` | 16.3 | m/s | n R T/(P A), receiver to bed, peak flow | computed | 25 |
| `line_feed_drop` | 0.057 | bar | (f L/D + 30 f n_elbow + 1.5) rho v^2/2, receiver to bed, peak flow | computed | 25 |
| `line_equalise_velocity` | 23.9 | m/s | n R T/(P A), first moment, upper bound | computed | 25 |
| `line_equalise_drop` | 0.098 | bar | (f L/D + 30 f n_elbow + 1.5) rho v^2/2, first moment, upper bound | computed | 25 |
| `line_product_velocity` | 5.7 | m/s | n R T/(P A), bed to buffer, mean over the 39 s of the feed step; not the largest, see the peak | computed | 25 |
| `line_product_drop` | 0.011 | bar | (f L/D + 30 f n_elbow + 1.5) rho v^2/2, bed to buffer, mean over the 39 s of the feed step; not the largest, see the peak | computed | 25 |
| `line_product_peak_velocity` | 15.4 | m/s | n R T/(P A), bed to buffer, largest flow | computed | 25 |
| `line_product_peak_drop` | 0.072 | bar | (f L/D + 30 f n_elbow + 1.5) rho v^2/2, bed to buffer, largest flow | computed | 25 |
| `line_product_peak_flow` | 1.2 | mol/s | (peak/mean) n_P t_half/t_o, t_o = line_product_open_time | computed | 25 |
| `line_product_peak_pressure` | 5.6 | bar | bed pressure at that moment, absolute, simulated | computed | 25 |
| `line_product_open_time` | 18.9 | s | part of a half cycle in which gas passes the product valve | computed | 25 |
| `line_product_bore_needed` | 0.015 | m | sqrt(4 n R T/(pi P v_max)), largest flow, v_max 30 m/s | computed | 25 |
| `line_vent_velocity` | 39 | m/s | n R T/(P A) behind the silencer, first moment of the blowdown | computed | 25 |
| `oxygen_tank_pressure_needed` | 5.4 | bar | P_atm + pipeline set pressure + regulator drop, Herat | computed | 26 |
| `oxygen_tank_volume_needed` | 1.78 | m3 | gas of the 15-minute event between start and needed pressure | computed | 26 |
| `oxygen_tank_gas` | 9.57 | Nm3 | V (P_start - P_need)/P0 x T0/T, worst moment, hot day | computed | 26 |
| `oxygen_tank_event_pressure` | 6.59 | bar | start pressure - event gas x P0 T/(V T0) | computed | 26 |
| `oxygen_tank_time_peak` | 17.1 | min | gas/design peak, no train running | computed | 26 |
| `oxygen_tank_time_average` | 23 | min | gas/design-day mean, no train running | computed | 26 |
| `oxygen_tank_shell_length` | 2.69 | m | (V - pi D^3/12)/(pi D^2/4), one vessel, 2:1 heads, D 1.2 m | computed | 26 |
| `oxygen_tank_restart_gas` | 8.38 | Nm3 | Q_peak t_re: design peak x 15 min, no train running | computed | 26 |
| `oxygen_tank_volume_restart` | 6.13 | m3 | restart gas x P0 T/((P_start - P_need) T0), gas kept warm | computed | 26 |
| `oxygen_tank_time_cooling` | 15.7 | min | covered at the design peak if the gas cools, h A = 5 W/(m2 K) x inside surface: sizes the tank | computed | 26 |
| `oxygen_tank_time_adiabatic` | 12.7 | min | P1 V/(R T) (1 - (P2/P1)^(1/1.4))/n: no heat at all, a bound | computed | 26 |
| `oxygen_tank_refill_time` | 37 | min | 15 min of design-day mean/(capacity - mean), one train | computed | 26 |
| `reserve_calls` | 2.9 | 1/year | stops of the plant + grid cuts x share of hours in which the tank is too small; design day | computed | 23 |
| `grid_cut_count` | 100 | 1/year | u_grid x 8760 h/mean cut of 4.38 h | computed | 23 |
| `first_tank_gas` | 4.1 | Nm3 | before revision 2: usable gas of the 3 m3 tank | computed | 26 |
| `first_tank_time_peak` | 7.3 | min | before revision 2: gas/design peak | computed | 26 |
| `first_reserve_calls` | 102.9 | 1/year | before revision 2: every grid cut called the cylinders | computed | 23 |
| `oxygen_tank_starts` | 1.46 | 1/h | R T n/(4 V dP), most loadings per hour, at half demand | computed | 26 |
| `delivery_booster_ratio` | 1.66 | - | stop pressure of the tank/lowest buffer pressure, Herat | computed | 26 |
| `delivery_booster_power` | 1.03 | kW | n R T 3.5 (r^(2/7) - 1)/eta, shaft, one stage | computed | 26 |
| `delivery_booster_temperature` | 103 | C | T (1 + (r^(2/7) - 1)/eta_s), outlet, not cooled | computed | 26 |
| `delivery_booster_energy` | 0.03 | kWh/Nm3 | shaft work per Nm3 at the largest ratio | computed | 26 |
| `filling_booster_stages_needed` | 4 | - | ln(P2/P1)/ln(r_max), r_max for the temperature limit | computed | 26 |
| `filling_booster_stage_ratio` | 2.15 | - | (P2/P1)^(1/N) | computed | 26 |
| `filling_booster_temperature` | 136 | C | T (1 + (r^(2/7) - 1)/eta_s), hottest stage outlet | computed | 26 |
| `filling_booster_energy` | 0.133 | kWh/Nm3 | shaft work, mean over the filling from 10 to 150 bar | computed | 26 |
| `filling_booster_power` | 2.76 | kW | shaft power at the end of the filling | computed | 26 |
| `load_connected` | 125.1 | kW | sum of all inputs: two trains and the one filling booster | computed | 29 |
| `load_active` | 64.1 | kW | sum P, one train | computed | 29 |
| `load_reactive` | 43.3 | kvar | sum P tan(phi) | computed | 29 |
| `load_apparent` | 77.3 | kVA | sqrt(P^2 + Q^2) | computed | 29 |
| `load_current` | 112 | A | S/(sqrt(3) x 400 V) | computed | 29 |
| `load_generator_active` | 60.9 | kW | one train without the filling booster | computed | 29 |
| `load_generator_apparent` | 73.5 | kVA | the same, S | computed | 29 |
| `motor_start_current_direct` | 780 | A | k I_n | computed | 29 |
| `motor_start_current_star` | 260 | A | k I_n/3 | computed | 29 |
| `motor_start_power_direct` | 540 | kVA | sqrt(3) U k I_n | computed | 29 |
| `motor_start_power_star` | 180 | kVA | one third of it: star-delta start | computed | 29 |
| `cable_drop_running` | 0.0147 | - | sqrt(3) I L (r cos + x sin)/U at the rated current | computed | 29 |
| `cable_drop_start` | 0.0179 | - | the same at the star-delta starting current, cos 0.3 | computed | 29 |
| `generator_limit_alternator` | 74 | kVA | S/f_alternator, Herat, one train | computed | 29 |
| `generator_limit_engine` | 91 | kVA | P/(0.8 f_engine), Herat, one train | computed | 29 |
| `generator_limit_start` | 108 | kVA | X S_start (1 - d)/d, star-delta | computed | 29 |
| `generator_size` | 125 | kVA | next size sold above the largest limit; one train, Herat | computed | 29 |
| `generator_size_two_trains` | 200 | kVA | the same if both trains must run on it: needed in an outbreak with a grid cut, open decision of the hospital | computed | 29 |
| `generator_limit_engine_two_trains` | 182 | kVA | P/(0.8 f_engine), Herat, both trains | computed | 29 |
| `generator_dip` | 0.224 | - | X/(X + S_set/S_start), X 0.20 | computed | 29 |
| `first_generator_dip` | 0.265 | - | the same with the 100 kVA set of the first design: too much | computed | 29 |
| `generator_load_share` | 0.729 | - | P/(0.8 S f_engine), Herat, one train, hot day | computed | 29 |
| `generator_step_start` | 0.39 | - | S_start cos_0 (1 - d)^2/(0.8 S f_engine), cos_0 = 0.3, star | computed | 29 |
| `generator_step_load` | 0.473 | - | (1 - x0) P_screw/(0.8 S f_engine): idling -> load; the maker must confirm this step | computed | 29 |
| `generator_engine_factor_herat` | 0.836 | - | 1 - 0.015 h/100 - 0.005 (t - 25)/5, engine without turbocharger | computed | 29 |
| `generator_fuel_flow` | 15.5 | L/h | fuel per kWh x P/(eta rho), one train | computed | 29 |
| `room_heat` | 64.1 | kW | all electric input, one train | computed | 29 |
| `room_duct_flow` | 2.88 | m3/s | 0.9 Q/(rho cp 20 K), exhaust duct of the package, hot day | computed | 29 |
| `room_air_flow` | 1.07 | m3/s | 0.1 Q/(rho cp 6 K), room air, hot day | computed | 29 |
| `room_air_for_waste_leak` | 1423 | Nm3/h | W (0.195 - y_W)/(y_air - 0.195), all waste gas in the room | computed | 29 |
| `room_air_for_product_leak` | 956 | Nm3/h | P (y_P - 0.235)/(0.235 - y_air), all product in the room | computed | 29 |
| `energy_specific_full` | 1.401 | kWh/Nm3 | (P_plate (x0 + (1 - x0) x) + rest)/product, x = V/V_plate: the larger compressor idles; full load, mean temperature | computed | 29 |
| `energy_specific_design_day` | 1.613 | kWh/Nm3 | the same at the design-day mean, compressor idles in between | computed | 29 |
| `energy_specific_first_year` | 1.842 | kWh/Nm3 | the same at the mean demand of the first year | computed | 29 |
| `energy_compressor_specific` | 1.199 | kWh/Nm3 | P_plate (x0 + (1 - x0) x)/C, compressor package alone, idling included, full load | computed | 29 |
| `energy_year_first` | 308 | MWh/year | mean power x 8760 h, first year, one train; no cylinder filling | computed | 29 |
| `energy_year_design` | 353 | MWh/year | the same at the design-day mean: upper value, tenth year | computed | 29 |
| `kabul_recovery_factor` | 1.0089 | - | recovery Kabul/Herat, simulator, same gauge pressure | computed | 29 |
| `kabul_air_factor` | 0.9255 | - | dry air in the same suction volume, Kabul/Herat, hot days | computed | 29 |
| `kabul_train_product` | 33.2 | Nm3/h | capacity x plate/plate needed there, hot day, worst tolerance | computed | 29 |
| `kabul_train_product_mean` | 36.3 | Nm3/h | the same at the mean temperature; at most what the beds give | computed | 29 |
| `kabul_beds_product` | 36.3 | Nm3/h | what the beds could give with enough air, simulator | computed | 29 |
| `kabul_suction_needed` | 537 | m3/h | suction volume for the full capacity in Kabul, hot day | computed | 29 |
| `kabul_power_factor` | 0.956 | - | power Kabul/Herat, same plate and same gauge pressure | computed | 29 |
| `kabul_compressor_power_rated` | 54.1 | kW | package with the larger suction at 7.5 bar gauge | computed | 29 |
| `kabul_compressor_shaft_power` | 49.7 | kW | (package - fan) x motor efficiency, larger machine | computed | 29 |
| `kabul_motor_limit` | 53.3 | kW | nameplate x ABB factors for 1790 m and 35 C | computed | 29 |
| `kabul_dryer_plate_needed` | 717 | m3/h | V/(f_in f_room f_pressure) in Kabul: the dryer is large enough | computed | 29 |
| `kabul_generator_limit_engine` | 101 | kVA | P/(0.8 f_engine), Kabul, one train | computed | 29 |
| `kabul_generator_size` | 125 | kVA | next size sold, one train, Kabul | computed | 29 |
| `kabul_generator_size_two_trains` | 250 | kVA | the same for both trains | computed | 29 |
| `kabul_generator_limit_engine_larger` | 106 | kVA | the same with the larger compressor that Kabul needs | computed | 29 |
| `kabul_generator_dip` | 0.224 | - | X/(X + S_set/S_start), one train, Kabul | computed | 29 |
| `kabul_generator_load_share` | 0.81 | - | P/(0.8 S f_engine), Kabul, one train, hot day | computed | 29 |
| `kabul_generator_step_load` | 0.523 | - | (1 - x0) P_screw/(0.8 S f_engine), Kabul | computed | 29 |
| `kabul_engine_factor` | 0.722 | - | 1 - 0.015 h/100 - 0.005 (t - 25)/5 | computed | 29 |
| `kabul_room_duct_flow` | 2.99 | m3/s | 0.9 Q/(rho cp 20 K) in the thinner air of Kabul | computed | 29 |
| `generator_reactance` | 0.2 | - | X, per unit of the set; four points of the printed dip curve of a 150 kVA set give it | document | 29 |
| `line_product_velocity_limit` | 30 | m/s | v_max of oxygen where it hits a wall, 3 to 15 bar absolute | document | 25 |
| `load_list` | 7 values | kW | rows: name, electric input (kW), cos phi, runs normally, runs on the generator; one train, hot day, Herat | computed | 29 |

## `hospital.py`

| Key | Value | Unit | Formula or meaning | Tag | Chapter |
|---|---|---|---|---|---|
| `pipeline_set_pressure` | 4.2 | bar | P_set1, plant regulator, gauge | assumed | 30 |
| `changeover_set_pressure` | 3.98 | bar | P_set2, manifold, gauge | assumed | 30 |
| `changeover_droop` | 0.1 | bar | d_r, regulator at design flow | assumed | 30 |
| `changeover_valve_loss` | 0.05 | bar | d_v, non-return valve | assumed | 30 |
| `changeover_gap` | 0.1 | bar | d_g, distance between two sources | assumed | 30 |
| `pipeline_regulator_drop` | 0.3 | bar | dP_reg, least drop over the plant regulator | assumed | 30 |
| `manifold_connected_time` | 4 | h | t_c, least time of the connected cylinders in the outbreak | assumed | 26 |
| `manifold_store_temperature` | 20 | C | heated cylinder room | assumed | 26 |
| `pipeline_drop_length` | 1035 | m | 207 patient places x 5 m of 15 mm tube, one outlet each | assumed | 30 |
| `pipeline_drop_count` | 207 | - | beds + operating rooms + recovery places | assumed | 30 |
| `pipeline_m1_length` | 120 | m | length of main M1 | assumed | 30 |
| `pipeline_m2_length` | 45 | m | length of main M2 | assumed | 30 |
| `pipeline_m3_length` | 45 | m | length of main M3 | assumed | 30 |
| `pipeline_m4_length` | 60 | m | length of main M4 | assumed | 30 |
| `pipeline_m5_length` | 110 | m | length of main M5 | assumed | 30 |
| `pipeline_m1_size` | 42 | mm | outside diameter of main M1 | assumed | 30 |
| `pipeline_m2_size` | 35 | mm | outside diameter of main M2 | assumed | 30 |
| `pipeline_m3_size` | 35 | mm | outside diameter of main M3 | assumed | 30 |
| `pipeline_m4_size` | 35 | mm | outside diameter of main M4 | assumed | 30 |
| `pipeline_m5_size` | 35 | mm | outside diameter of main M5 | assumed | 30 |
| `pipeline_emergency_length` | 30 | m | length of the branch from node 1 | assumed | 30 |
| `pipeline_theatres_length` | 30 | m | length of the branch from node 1 | assumed | 30 |
| `pipeline_family_length` | 40 | m | length of the branch from node 2 | assumed | 30 |
| `pipeline_wards_length` | 40 | m | length of the branch from node 3 | assumed | 30 |
| `pipeline_high_dependency_length` | 25 | m | length of the branch from node 4 | assumed | 30 |
| `pipeline_intensive_care_length` | 25 | m | length of the branch from node 4 | assumed | 30 |
| `pipeline_outlet_pressure_min` | 3.7 | bar | P_min, least pressure at the bed, gauge | document | 30 |
| `pipeline_loss_allowed` | 0.2 | bar | 0.05 x 4 bar, source to outlet | document | 30 |
| `manifold_bank_size` | 10 | - | largest bank of an automatic manifold | document | 26 |
| `pipeline_flow_first` | 977 | L/min | flow of the main M1, first year; 20 C, 101.325 kPa | computed | 30 |
| `pipeline_flow_design` | 1191 | L/min | flow of the main M1, after 10 years; 20 C, 101.325 kPa | computed | 30 |
| `pipeline_flow_outbreak` | 1442 | L/min | flow of the main M1, outbreak, 30 severe patients more; 20 C, 101.325 kPa | computed | 30 |
| `pipeline_flow_design_nm3h` | 66.6 | Nm3/h | the design flow of M1 in the reference state | computed | 30 |
| `pipeline_supply_flow` | 1488 | L/min | 1.25 x flow after 10 years: line from the sources to M1 | computed | 30 |
| `pipeline_supply_bore_needed` | 34.9 | mm | D from Darcy at the allowed loss per metre; M1 is 39.6 mm | computed | 30 |
| `pipeline_loss_gradient` | 67.8 | Pa/m | g = 0.05 x 4 bar / 295 m, loss allowed per metre of path | computed | 30 |
| `pipeline_loss_normal` | 0.038 | bar | worst outlet, first year, ring closed; P1^2 - P2^2 = 1.3 f L G^2 R T/(D M) | computed | 30 |
| `pipeline_loss_first` | 0.072 | bar | the same with the worst section of the ring shut | computed | 30 |
| `pipeline_loss_design` | 0.102 | bar | the same after 10 years, worst section shut | computed | 30 |
| `pipeline_loss_outbreak` | 0.153 | bar | the same in the outbreak, worst section shut | computed | 30 |
| `pipeline_outlet_pressure_plant` | 3.95 | bar | P_set1 - d_r - d_v - dP, gauge, farthest outlet, after 10 years | computed | 30 |
| `pipeline_outlet_pressure_backup` | 3.73 | bar | P_set2 - d_r - d_v - dP, gauge, the same on the manifold | computed | 30 |
| `pipeline_outlet_pressure_outbreak` | 3.68 | bar | the same on the manifold in the outbreak, gauge | computed | 30 |
| `changeover_set_min` | 3.952 | bar | P_min + dP + d_v + d_r, gauge, flows after 10 years | computed | 30 |
| `changeover_set_max` | 4 | bar | P_set1 - d_r - d_g, gauge | computed | 30 |
| `changeover_time` | 4.9 | s | V (P_set1 - P_set2)/(P_b Q), gas of the pipes only | computed | 30 |
| `pipeline_hold_time` | 11.1 | s | V (P_set1 - P_min)/(P_b Q), no source at all, design flow | computed | 30 |
| `pipeline_volume` | 447 | L | sum pi D^2 L/4, mains and branches, without the 15 mm drops | computed | 30 |
| `pipeline_tank_pressure_needed` | 5.4 | bar | P_atm + P_set1 + dP_reg, absolute, Herat; full set pressure | computed | 30 |
| `pipeline_tank_pressure_margin` | -0.58 | bar | product_pressure_min_herat - needed, before the delivery booster; negative = the booster is needed | computed | 30 |
| `pipeline_set_fallback` | 3.62 | bar | product_pressure_min_herat - P_atm - dP_reg, gauge: set pressure that this pressure can hold if the booster stands still | computed | 30 |
| `pipeline_outlet_pressure_fallback` | 3.37 | bar | farthest outlet with that set pressure, gauge; WHO minimum 3.0 | computed | 30 |
| `manifold_cylinder_gas` | 6.712 | Nm3 | V_c (rho_150 - rho_14) v_n, real gas, 20 C; one 50 L cylinder | computed | 26 |
| `manifold_cylinder_gas_cold` | 6.618 | Nm3 | the same cylinder emptied at -15 C | computed | 26 |
| `manifold_cylinder_count` | 108 | - | ceil(backup volume / gas of one cylinder) | computed | 26 |
| `manifold_gas_total` | 724.9 | Nm3 | count x gas of one | computed | 26 |
| `manifold_bank_count` | 4 | - | even number >= Q_outbreak t_c / (10 V_u); two banks each manifold | computed | 26 |
| `manifold_cylinders_connected` | 40 | - | banks x 10 | computed | 26 |
| `manifold_cylinders_stored` | 68 | - | count - connected; full, in the store | computed | 26 |
| `manifold_bank_gas` | 67.1 | Nm3 | 10 x gas of one | computed | 26 |
| `manifold_bank_time_day` | 2.69 | h | one bank / design-day mean, no train runs | computed | 26 |
| `manifold_bank_time_outbreak` | 1.15 | h | one bank / outbreak mean, no train runs | computed | 26 |
| `manifold_connected_time_day` | 10.7 | h | connected gas / design-day mean, no train runs | computed | 26 |
| `manifold_connected_time_outbreak` | 4.6 | h | connected gas / outbreak mean, no train runs | computed | 26 |
| `manifold_total_time_day` | 29 | h | all cylinders / design-day mean, no train runs | computed | 26 |
| `manifold_total_time_outbreak` | 12.4 | h | all cylinders / outbreak mean, no train runs | computed | 26 |
| `manifold_total_time_outbreak_one_train` | 30.9 | h | all cylinders / (outbreak mean - one train) | computed | 26 |
| `manifold_refill_time` | 72 | h | all cylinders / min(train capacity - design mean, booster flow) | computed | 26 |
| `pipeline_emergency_size` | 22 | mm | outside diameter: first tube with D >= D needed, >= 22 | computed | 30 |
| `pipeline_emergency_flow` | 83 | L/min | design flow of the branch after 10 years | computed | 30 |
| `pipeline_theatres_size` | 22 | mm | outside diameter: first tube with D >= D needed, >= 22 | computed | 30 |
| `pipeline_theatres_flow` | 115 | L/min | design flow of the branch after 10 years | computed | 30 |
| `pipeline_family_size` | 22 | mm | outside diameter: first tube with D >= D needed, >= 22 | computed | 30 |
| `pipeline_family_flow` | 43 | L/min | design flow of the branch after 10 years | computed | 30 |
| `pipeline_wards_size` | 28 | mm | outside diameter: first tube with D >= D needed, >= 22 | computed | 30 |
| `pipeline_wards_flow` | 140 | L/min | design flow of the branch after 10 years | computed | 30 |
| `pipeline_high_dependency_size` | 22 | mm | outside diameter: first tube with D >= D needed, >= 22 | computed | 30 |
| `pipeline_high_dependency_flow` | 122 | L/min | design flow of the branch after 10 years | computed | 30 |
| `pipeline_intensive_care_size` | 35 | mm | outside diameter: first tube with D >= D needed, >= 22 | computed | 30 |
| `pipeline_intensive_care_flow` | 731 | L/min | design flow of the branch after 10 years | computed | 30 |

## `vessel.py`

| Key | Value | Unit | Formula or meaning | Tag | Chapter |
|---|---|---|---|---|---|
| `vessel_design_pressure` | 10 | bar | P_d, gauge | assumed | 31 |
| `vessel_corrosion_allowance` | 1 | mm | c_a, inside | assumed | 31 |
| `vessel_joint_efficiency` | 0.85 | - | E, spot radiography | document | 31 |
| `vessel_allowable_stress` | 138 | MPa | S of SA-516 grade 70; ASME table not opened | assumed | 31 |
| `vessel_yield` | 260 | MPa | SA-516 grade 70, least value | document | 31 |
| `vessel_tensile` | 485 | MPa | SA-516 grade 70, least value | document | 31 |
| `vessel_pipe_allowable_stress` | 118 | MPa | SA-106 grade B; ASME table not opened | assumed | 31 |
| `vessel_port_outer_diameter` | 168.3 | mm | N3, DN 150, side port for emptying and inspection | assumed | 31 |
| `vessel_port_wall` | 10.97 | mm | N3, schedule 80 | assumed | 31 |
| `vessel_wall` | 8 | mm | shell and heads, set by fatigue; heads: least after forming | assumed | 31 |
| `vessel_insert_wall` | 12 | mm | plate around the side port | assumed | 31 |
| `vessel_insert_size` | 360 | mm | side of the square insert | assumed | 32 |
| `vessel_head_plate` | 10 | mm | plate before forming a head | assumed | 32 |
| `vessel_head_edge` | 40 | mm | straight edge of a head; part of the shell length | assumed | 32 |
| `vessel_temperature_max` | 90 | C | design metal temperature; above the hottest bed on the hot day, see hot_bed() | assumed | 31 |
| `vessel_temperature_min` | -30 | C | lowest metal temperature, below the records of Herat and Kabul; impact test 27 J there | assumed | 31 |
| `vessel_nozzle_outer_diameter` | 114.3 | mm | N1 feed, N2 product: DN 100, crown of the heads | assumed | 31 |
| `vessel_nozzle_wall` | 8.56 | mm | schedule 80, recalled size | assumed | 31 |
| `vessel_port_height` | 300 | mm | axis of N3 above the lower tangent line | assumed | 32 |
| `vessel_nozzle_count` | 3 | - | N1, N2, N3; gauge, relief and drain sit on the pipes, since each nozzle adds a weld under cycles | assumed | 32 |
| `vessel_skirt_wall` | 6 | mm | skirt, outside diameter = shell | assumed | 31 |
| `vessel_base_height` | 750 | mm | lower tangent line above the underside of the base ring | assumed | 32 |
| `vessel_anchor_bolts` | 8 | - | M16 on a circle of 700 mm | assumed | 31 |
| `vessel_strainer_length` | 130 | mm | N1, part inside the head | assumed | 32 |
| `vessel_strainer_length_top` | 80 | mm | N2, part inside the head; end plate closed, balls up to its end | assumed | 32 |
| `vessel_ball_low` | 13 | mm | inert balls of the lower head | assumed | 32 |
| `vessel_ball_top` | 6 | mm | inert balls above the zeolite | assumed | 32 |
| `vessel_material` | SA-516 grade 70 | - | plate of shell and heads, normalised; pipe SA-106 grade B, flanges SA-105 | assumed | 31 |
| `vessel_wall_needed` | 2.579 | mm | P R/(S E - 0.6 P), corroded R, without allowance | computed | 31 |
| `vessel_head_needed` | 2.568 | mm | P D/(2 S E - 0.2 P), corroded D, without allowance | computed | 31 |
| `vessel_mawp_shell` | 26.9 | bar | S E t/(R + 0.6 t), corroded, gauge; the plate still says 10 | computed | 31 |
| `vessel_mawp_head` | 27.2 | bar | 2 S E t/(D + 0.2 t), corroded, gauge | computed | 31 |
| `vessel_test_pressure` | 14.3 | bar | max(1.43 P, 1.25 P), gauge, water; ped2014 7.4 | computed | 31 |
| `vessel_test_stress` | 55.1 | MPa | (P_T + water column)(D + t)/(2 t), new wall | computed | 31 |
| `vessel_test_of_yield` | 0.212 | - | test stress / yield strength | computed | 31 |
| `vessel_crown_area_ratio` | 3.08 | - | metal present / metal needed at N1, N2; must be >= 1 | computed | 31 |
| `vessel_port_area_ratio` | 5.07 | - | metal present / metal needed at N3; must be >= 1 | computed | 31 |
| `vessel_pressure_range` | 4.886 | bar | highest - lowest bed pressure in one cycle | computed | 31 |
| `vessel_cycles_design` | 3666977 | - | cycles per year x 10 years, one per cycle time | computed | 31 |
| `vessel_hoop_range` | 21.25 | MPa | dP (D + 2 c_a + t_c)/(2 t_c) | computed | 31 |
| `vessel_life_crown` | 28 | year | 1/Miner sum, K = 2, class 90/1.35: the weld that decides | computed | 31 |
| `vessel_life_crown_herat` | 22.7 | year | the same with vessel_pressure_range_herat; write: about 22 years (a life is rounded down) | computed | 31 |
| `vessel_pressure_range_herat` | 5.1 | bar | P_F - P_atm: upper bound in Herat, 6.0 - 0.90 | computed | 31 |
| `vessel_life_port` | 85 | year | the same, K = 2.5, 12 mm plate | computed | 31 |
| `vessel_life_insert` | 46 | year | the same, K = hole x offset of the middle lines | computed | 31 |
| `vessel_life_seams` | 47 | year | the same, worst of L1 and C1, both welded from two sides | computed | 31 |
| `vessel_life_closing` | 74 | year | the same, closing girth seam C2: K 1.30, class 71 (assumed), root fully fused from outside | computed | 31 |
| `vessel_life_skirt` | 182 | year | the same, class 71 (assumed) | computed | 31 |
| `vessel_bed_load` | 32.1 | kPa | g sum(m)/A + dp of 20 kPa, at the lower tangent line | computed | 32 |
| `vessel_bed_load_force` | 9.09 | kN | bed load x A; carried by the balls and the lower head | computed | 32 |
| `vessel_bed_drop_down` | 13.2 | kPa | largest loss with downward flow; below 20 kPa | computed | 32 |
| `vessel_strainer_open_ratio` | 2.05 | - | open area of the clean strainer of N1 / bore of its tube | computed | 32 |
| `vessel_strainer_open_ratio_top` | 1.07 | - | the same for N2: phi 4 d l/(d - 2 t)^2, side only; must be >= 1 | computed | 32 |
| `vessel_nozzle_velocity_blowdown` | 33.9 | m/s | n R T/(P a_n), chosen waste path fully open at once, N1 | computed | 32 |
| `vessel_nozzle_velocity_equalise` | 33.2 | m/s | u_down A/a_n, first moment, N2 of the empty bed | computed | 32 |
| `vessel_shell_blank` | 1910.1 | mm | pi (D + t) | computed | 32 |
| `vessel_head_blank` | 782 | mm | sqrt(4 A_head/pi + 4 d_m s_f), first estimate | computed | 32 |
| `vessel_ball_mass` | 138.5 | kg | bulk density x (2 heads + top layer), both heads full; used for loads, upper bound | computed | 34 |
| `vessel_ball_mass_poured` | 124.7 | kg | that - bulk density x vessel_top_free_volume: what goes in | computed | 32 |
| `vessel_top_free_volume` | 9.9 | L | pi a^2 b (2/3 - x + x^3/3), x = (b - l)/b: head above the end of the strainer of N2, no balls | computed | 31 |
| `vessel_zeolite_space` | 1350 | mm | height above the alumina up to the tangent line; the zeolite needs 1200, the balls give the reserve | computed | 34 |
| `vessel_mass_steel` | 372 | kg | sum of rho x area x thickness, skirt included | computed | 31 |
| `vessel_mass_operating` | 761 | kg | steel + filling with both heads full: upper bound | computed | 31 |
| `vessel_mass_test` | 852 | kg | steel + water, no filling | computed | 31 |
| `vessel_centre_height` | 1340 | mm | sum(m z)/sum(m) above the underside of the base, full | computed | 31 |
| `vessel_overturning_moment` | 4 | kN m | a_e W h_c, a_e = 0.4 g | computed | 31 |
| `vessel_skirt_stress` | 3.91 | MPa | W/(pi d t) + 4 M/(pi d^2 t), pipe opening included | computed | 31 |
| `vessel_anchor_pull` | 1.92 | kN | 4 M/(n d_b) - W/n, one bolt, a_e = 0.4 g | computed | 31 |
| `vessel_anchor_pull_herat` | 3.5 | kN | the same with 0.62 g, spectral value of Herat | computed | 31 |
| `vessel_weld_metal` | 4.46 | kg | sum of groove section x length, without caps | computed | 33 |
| `vessel_weld_length_pressure` | 8.98 | m | all welds that hold the pressure | computed | 33 |

## `cost.py`

| Key | Value | Unit | Formula or meaning | Tag | Chapter |
|---|---|---|---|---|---|
| `cost_study_years` | 10 | year | N, study period | assumed | 43 |
| `cost_discount_rate` | 0.08 | 1/year | r, real rate | assumed | 2 |
| `cost_plant_price_per_capacity` | 6000 | USD/(Nm3/h) | k, installed, with room and generator | assumed | 2 |
| `cost_maintenance_share` | 0.06 | 1/year | m, contract as a part of the price; we take filters and valve kits as included | assumed | 2 |
| `cost_zeolite_price` | 15 | USD/kg | p_z, lithium zeolite, delivered | assumed | 43 |
| `cost_zeolite_life` | 5 | year | years between two new fillings | assumed | 43 |
| `cost_electricity_grid` | 0.1805 | USD/kWh | price of the grid | assumed | 2 |
| `cost_electricity_diesel` | 0.3126 | USD/kWh | fuel only, generator at 3/4 load | assumed | 2 |
| `cost_cylinder_price` | 10 | USD | one full 50 L cylinder, delivered | assumed | 2 |
| `cost_cylinder_steel` | 200 | USD | one steel cylinder of the reserve | assumed | 2 |
| `cost_liquid_price` | 0.8532 | USD/Nm3 | p_L, bulk liquid. The source gives a DELIVERED price, an upper bound; we add the long road, so a part of the road is counted twice (see cost_liquid_unit_delivered) | assumed | 2 |
| `cost_liquid_distance` | 370 | km | one way, liquid plant to hospital | assumed | 2 |
| `cost_liquid_road_km` | 1.89 | USD/km | c, truck of 20 t | assumed | 2 |
| `cost_liquid_tank_rent` | 24000 | USD/year | R, rent and service of the tank | assumed | 2 |
| `cost_operators` | 12000 | USD/year | the same for every source | assumed | 2 |
| `cost_electricity_mean` | 0.1871 | USD/kWh | p_e = (1 - s_d) p_grid + s_d p_diesel, s_d = 0.05 | computed | 43 |
| `cost_cylinder_gas` | 1.49 | USD/Nm3 | p_g = cylinder price/gas of one cylinder, 99.5 % O2 | computed | 43 |
| `cost_liquid_road` | 0.0998 | USD/Nm3 | p_road = 2 L c/n, n = gas of 20 t | computed | 43 |
| `cost_oxygen_first_year` | 155301 | Nm3/year | O_1 = 8760 q_1 y_P, contained oxygen | computed | 43 |
| `cost_oxygen_last_year` | 185599 | Nm3/year | O_N = O_1 (1 + g)^(N - 1) | computed | 43 |
| `cost_annuity_factor` | 6.7101 | year | a = (1 - (1 + r)^-N)/r | computed | 43 |
| `cost_oxygen_discounted` | 1126888 | Nm3 | sum of O_t/(1 + r)^t | computed | 43 |
| `cost_plant_first_year_maintenance` | 25200 | USD/year | maintenance: item of C_1 | computed | 43 |
| `cost_plant_first_year_electricity` | 57303 | USD/year | electricity: item of C_1 | computed | 43 |
| `cost_plant_first_year_stops` | 1005 | USD/year | stops: item of C_1 | computed | 43 |
| `cost_plant_first_year` | 95509 | USD/year | C_1, all payments of year 1, operators included | computed | 43 |
| `cost_plant_present_price` | 420000 | USD | price: present value over N years | computed | 43 |
| `cost_plant_present_zeolite` | 8747 | USD | zeolite: present value over N years | computed | 43 |
| `cost_plant_present_maintenance` | 169094 | USD | maintenance: present value over N years | computed | 43 |
| `cost_plant_present_electricity` | 399365 | USD | electricity: present value over N years | computed | 43 |
| `cost_plant_present_stops` | 7296 | USD | stops: present value over N years | computed | 43 |
| `cost_plant_lcc` | 1106623 | USD | LCC = C_0 + sum of C_t/(1 + r)^t | computed | 43 |
| `cost_plant_equal_year` | 164919 | USD/year | LCC/a, equal payment every year | computed | 43 |
| `cost_plant_unit` | 0.982 | USD/Nm3 | LCC/sum of O_t/(1 + r)^t, per Nm3 of contained oxygen | computed | 43 |
| `cost_cylinder_first_year_gas` | 232537 | USD/year | gas: item of C_1 | computed | 43 |
| `cost_cylinder_first_year` | 244537 | USD/year | C_1, all payments of year 1, operators included | computed | 43 |
| `cost_cylinder_present_gas` | 1687326 | USD | gas: present value over N years | computed | 43 |
| `cost_cylinder_lcc` | 1789447 | USD | LCC = C_0 + sum of C_t/(1 + r)^t | computed | 43 |
| `cost_cylinder_equal_year` | 266680 | USD/year | LCC/a, equal payment every year | computed | 43 |
| `cost_cylinder_unit` | 1.588 | USD/Nm3 | LCC/sum of O_t/(1 + r)^t, per Nm3 of contained oxygen | computed | 43 |
| `cost_liquid_first_year_rent` | 24000 | USD/year | rent: item of C_1 | computed | 43 |
| `cost_liquid_first_year_gas` | 133175 | USD/year | gas: item of C_1 | computed | 43 |
| `cost_liquid_first_year_road` | 15582 | USD/year | road: item of C_1 | computed | 43 |
| `cost_liquid_first_year` | 184757 | USD/year | C_1, all payments of year 1, operators included | computed | 43 |
| `cost_liquid_present_rent` | 161042 | USD | rent: present value over N years | computed | 43 |
| `cost_liquid_present_gas` | 966337 | USD | gas: present value over N years | computed | 43 |
| `cost_liquid_present_road` | 113064 | USD | road: present value over N years | computed | 43 |
| `cost_liquid_lcc` | 1342565 | USD | LCC = C_0 + sum of C_t/(1 + r)^t | computed | 43 |
| `cost_liquid_equal_year` | 200082 | USD/year | LCC/a, equal payment every year | computed | 43 |
| `cost_liquid_unit` | 1.191 | USD/Nm3 | LCC/sum of O_t/(1 + r)^t, per Nm3 of contained oxygen | computed | 43 |
| `cost_common_operators` | 80521 | USD | present value a x yearly cost, in every source | computed | 43 |
| `cost_common_reserve` | 21600 | USD | manifold_cylinder_count x cost_cylinder_steel, in every source | computed | 43 |
| `cost_zeolite_charge` | 12853 | USD | M p_z, all beds of the plant | computed | 43 |
| `cost_liquid_unit_delivered` | 1.091 | USD/Nm3 | the same LCC with p_road = 0: p_L already pays the road | computed | 43 |
| `cost_saving_liquid_delivered` | 122877 | USD | D = LCC(liquid, p_road = 0) - LCC(plant) | computed | 43 |
| `cost_saving_cylinder` | 682824 | USD | D = LCC(cylinder) - LCC(plant) | computed | 43 |
| `cost_payback_cylinder` | 3.2 | year | t at which the discounted savings have paid the price | computed | 43 |
| `cost_return_cylinder` | 0.358 | 1/year | r at which D = 0 | computed | 43 |
| `cost_even_flow_cylinder` | 10.28 | Nm3/h | first-year mean product flow at which D = 0, same plant | computed | 43 |
| `cost_even_plant_price_cylinder` | 12955 | USD/(Nm3/h) | k at which D = 0 | computed | 43 |
| `cost_even_electricity_cylinder` | 0.517 | USD/kWh | price of the grid at which D = 0 | computed | 43 |
| `cost_saving_liquid` | 235942 | USD | D = LCC(liquid) - LCC(plant) | computed | 43 |
| `cost_payback_liquid` | 5.8 | year | t at which the discounted savings have paid the price | computed | 43 |
| `cost_return_liquid` | 0.187 | 1/year | r at which D = 0 | computed | 43 |
| `cost_even_flow_liquid` | 13.92 | Nm3/h | first-year mean product flow at which D = 0, same plant | computed | 43 |
| `cost_even_plant_price_liquid` | 8403 | USD/(Nm3/h) | k at which D = 0 | computed | 43 |
| `cost_even_electricity_liquid` | 0.297 | USD/kWh | price of the grid at which D = 0 | computed | 43 |
| `cost_even_cylinder_price` | 5.94 | USD | price of a delivered cylinder at which D = 0 | computed | 43 |
| `cost_even_liquid_price` | 0.645 | USD/Nm3 | p_L at which D = 0 | computed | 43 |
| `cost_even_flow_cylinder_liquid` | 5.46 | Nm3/h | R/(8760 (y_P/y_S)(p_g - p_L - p_road)), cylinders = liquid, product flow | computed | 43 |
| `cost_sensitivity` | 10 values | USD | rows: input, low, high, D against cylinders at low and high, D against liquid at low and high; one input at a time | computed | 43 |

## Reasons and conditions

Source of this part: `companion/design/notes.md`; the numbers are filled in by `publish.py`.

- **Dead gas, `recovery_factor_dead_gas` = 0.879, kept.**
  f = (1 - x n_top/n_P)/(1 + n_low/n_F). The published value takes n_F and n_P of a bed WITHOUT dead gas that makes
  35 Nm3/h (135 and 18.65 mol per half cycle) and both heads full of balls. With the flows of the 0.60 m bed itself
  (179 and 20.3 mol) the same relation gives 0.894: the first basis is too severe. But the upper head
  cannot be filled above the end of the strainer of N2; with this free space the second basis gives
  0.878. The two corrections cancel, so the value stays.
- **Sensitivity.** The estimate psi = psi_sim f_model f_dead f_age is 0.45 with the published factor, 0.458 with
  0.894 and 0.441 with 0.861 (free space AND the severe basis). The design value 0.45 stands in this range. Larger
  doubts lie elsewhere: the assumed x = 0.5, and f_model (0.845 instead of 0.921 if compared at equal purity: psi 0.41).
- **Air, two numbers.** `feed_flow` = 345.2 Nm3/h is what the BALANCE asks for: F = y_P P/(y_F psi) for 35 Nm3/h at recovery 0.45.
  `feed_flow_simulated` = 343.5 Nm3/h is what the 0.60 m BED takes in the simulator: flux x area. They differ by 0.5 %
  because two small effects do not cancel: the diameter was rounded up from 0.595 to 0.60 m (area + 1.6 %), and the project
  cycle takes 2.1 % less air than the base cycle from which the 0.595 m came. With this air one train makes
  34.8 Nm3/h at recovery 0.45, still above the design peak of 33.54. Machines, pipes and balances use `feed_flow`;
  the judgement of an acceptance test uses the MEASURED air.
- **Dryer, a condition.** The plate of 1200 m3/h holds only if BOTH the aftercooler and the condenser of the dryer take outdoor
  air by a duct: then 1110 m3/h is needed, 1189 for the whole delivery of the compressor. If both take the room air of 44 C,
  1280 m3/h is needed and the dryer is too small on the hot day.
- **Upper head.** The balls and the strainer use the same nozzle N2. The strainer of N2 is therefore 80 mm long inside the head (N1: 130 mm)
  with a closed end plate; the balls are poured and levelled up to its end, 70 mm above the tangent line. The free space is
  9.9 L and 124.7 kg of balls go in. `vessel_ball_mass` = 138.5 kg, with both heads full, stays the mass for loads and supports
  (upper bound). Still open: grains can sink through the four-ball gap between two layers (chapter 32).
- **Fatigue in Herat.** Upper bound of the pressure range 5.1 bar: the crown welds last 22.7 years. Write "about 22 years" everywhere;
  a life is rounded down. The closing seam C2 has class 71 (recalled, not verified): 74 years, and only if its root is fully fused.
