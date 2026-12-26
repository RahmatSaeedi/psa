# Rules and typical values for sizing

Written by `companion/design/rules.py` from `rules.yml`; do not edit here.
`document` = read in the source named (keys of `references.bib`);
`assumed` = chosen or recalled; `computed` = calculated in `rules.py`.
A typical value checks a design, it does not replace the calculation.

| Key | Value | Unit | Meaning | Tag | Source |
|---|---|---|---|---|---|
| `rule_product_purity_min` | 0.9 | - | lowest oxygen fraction of oxygen 93; WHO asks for 93 +/- 3 % and an alarm below 90 % | document | WHO 2020, p. 1 and points 1 and 2 (who2020psa) |
| `rule_product_purity_nominal` | 0.93 | - | nominal oxygen fraction, dry | document | WHO 2020, point 1 (who2020psa) |
| `rule_product_purity_max` | 0.96 | - | highest oxygen fraction of oxygen 93 | document | WHO 2020, p. 1, both pharmacopoeias as quoted there (who2020psa) |
| `rule_product_purity_alarm_uk` | 0.94 | - | United Kingdom only: the plant is isolated below 94 %, stricter than WHO | document | HTM 02-01 Part A 2026, par. 6.122 (nhs2026htm0201a) |
| `rule_product_analyser_error` | 0.01 | - | accuracy asked of the oxygen monitor, +/- | document | WHO 2020, point 2 (who2020psa) |
| `rule_product_dew_point` | -46 | C | product drier than this, at atmospheric pressure (67 ppm water by volume) | document | HTM 02-01 Part A 2026, table of gas quality, row Oxygen (PSA plant) (nhs2026htm0201a) |
| `rule_product_dew_point_measured` | -79 | C | dew point measured in the product of a pilot plant fed with air of +3 C pressure dew point | document | Sulc and Kos 2023, Table 2 (sulc2023) |
| `rule_delivery_pressure_min` | 300 | kPa | lowest outlet pressure, gauge (gauge is our reading: the text does not say); alarm below it | document | WHO 2020, point 2 (who2020psa) |
| `rule_delivery_pressure_max` | 600 | kPa | highest outlet pressure, gauge (our reading) | document | WHO 2020, point 2 (who2020psa) |
| `rule_delivery_pipeline_nominal` | 400 | kPa | nominal pressure of the oxygen pipeline, gauge | document | HTM 02-01 Part A 2026, Table 2 (nhs2026htm0201a) |
| `rule_delivery_pipeline_loss` | 0.05 | - | largest pressure loss from the plant to the outlet, as a part of the nominal pressure | document | HTM 02-01 Part A 2026, par. 4.7 and 4.47 (nhs2026htm0201a) |
| `rule_delivery_ward_test_flow` | 40 | L/min | test flow of one ordinary oxygen outlet | document | HTM 02-01 Part A 2026, Table 2 (nhs2026htm0201a) |
| `rule_feed_air_compressor_pressure_min` | 750 | kPa | least pressure of the feed-air compressor, gauge (our reading) | document | WHO 2020, point 2 (who2020psa) |
| `rule_feed_air_dryer_alarm` | 3 | C | alarm when the pressure dew point of the dryer is above this | document | WHO 2020, point 4 (who2020psa) |
| `rule_feed_air_generator_inlet_dew_point` | 3 | C | pressure dew point of the feed that a maker asks for (ISO 8573-1 class 1.4.1) | document | Inmatec PO series data sheets, note 5 (inmatec2025) |
| `rule_feed_air_air_factor` | 11 | - | Nm3 of feed air per Nm3 of product at 93 %, models PO 220 N to PO 2000 N; 10.9 to 15.3 for the smaller models | document | Inmatec PO series data sheets (inmatec2025) |
| `rule_feed_air_air_factor_second` | 11 | - | the same at 93 % and 7 bar, model IM-GO 120 (11.5 Nm3/h) | document | Ideal Makina IM-GO 120 data sheet (idealmakina2023) |
| `rule_site_limits_temperature_min` | 10 | C | lowest outdoor temperature at which WHO asks for full output (minimum range) | document | WHO 2020, point 8 (who2020psa) |
| `rule_site_limits_temperature_max` | 40 | C | highest outdoor temperature at which WHO asks for full output (minimum range) | document | WHO 2020, point 8 (who2020psa) |
| `rule_site_limits_elevation_who` | 1000 | m | highest site of the minimum range of WHO | document | WHO 2020, point 8 (who2020psa) |
| `rule_site_limits_elevation_path` | 2000 | m | elevation that the PATH brief asks a plant to reach at least | document | PATH 2021, p. 1 (path2021psa) |
| `rule_energy_specific_typical` | 1.2 | kWh/Nm3 | conventional PSA plant, product at 65 psig (4.5 bar gauge); 'notable variation' | document | PATH 2021, p. 2 (path2021psa) |
| `rule_energy_specific_vsa` | 0.39 | kWh/Nm3 | VSA, product at only 2.7 psig, before any booster; per Nm3 of 'total flow' | document | PATH 2021, p. 2 (path2021psa) |
| `rule_energy_small_unit_low` | 1450 | kWh/t | measured, small generator with zeolite 5A, 95 %, 5.5 bar gauge: low end | document | Gizicki and Banaszkiewicz 2020 as quoted by Sulc and Kos 2023, p. 223; original not opened (sulc2023) |
| `rule_energy_small_unit_high` | 1530 | kWh/t | the same: high end | document | Gizicki and Banaszkiewicz 2020 as quoted by Sulc and Kos 2023, p. 223; original not opened (sulc2023) |
| `rule_energy_compression_only` | 0.621 | kWh/Nm3 | CALCULATED compression work of a pilot plant per Nm3 of O2 at 93.3 %, efficiency 0.76; no dryer, no losses, so a lower bound | document | Sulc and Kos 2023, Table 5, set 8 (sulc2023) |
| `rule_compressor_overall_efficiency` | 0.76 | - | overall efficiency (against isentropic) taken from a maker's data sheet of small screw compressors | document | Sulc and Kos 2023, p. 228 (sulc2023) |
| `rule_adsorbent_column_mass` | 8.69 | kg | zeolite in ONE of the two columns of the pilot plant | document | Sulc and Kos 2023, p. 224 (sulc2023) |
| `rule_adsorbent_product_flow` | 1.7 | kg/h | product of the pilot plant at 93.3 % | document | Sulc and Kos 2023, Table 2, set 8 (sulc2023) |
| `rule_adsorbent_recovery` | 0.39 | - | recovery of oxygen of the pilot plant at 93.3 %; 0.32 at 94.7 % and 0.44 at 89.4 % | document | Sulc and Kos 2023, abstract and Table 5, set 8 (sulc2023) |
| `rule_adsorbent_rapid_low` | 41 | kg/(t/d) | bed size factor of a laboratory rapid cycle of 3 to 9 s; not a hospital plant | document | TechConnect Briefs 2015, medical concentrator (techconnect2015) |
| `rule_valves_service_soft` | 1.5e+06 | cycles | first check of a VSA butterfly valve; bearings and seals of its actuator are replaced | document | Valmet VMR009EN, 2022 (valmet2022) |
| `rule_valves_service_seat` | 3e+06 | cycles | replacement of bearings, seals and seat of the same valve | document | Valmet VMR009EN, 2022 (valmet2022) |
| `rule_valves_cycle_time` | 120 | s | example of a full cycle of a two-bed plant, to count strokes | assumed | chosen for teaching |
| `rule_valves_hours_per_year` | 8760 | h | a plant that runs all year | assumed | chosen for teaching |
| `rule_life_plant` | 10 | year | least life asked of the plant | document | WHO 2020, point 1 (who2020psa) |
| `rule_feed_air_recovery` | 0.4036 | - | recovery that an air factor of 11 means at 93 % | computed | companion/design/rules.py, from Inmatec data sheets |
| `rule_adsorbent_per_flow` | 14.7 | kg/(Nm3/h) | zeolite of both columns per Nm3/h of product, pilot plant at 93.3 %; the published bed size factor counts one column only | computed | companion/design/rules.py, from Sulc and Kos 2023 |
| `rule_energy_small_unit_low_per_nm3` | 2.07 | kWh/Nm3 | low end of the small generator, per Nm3 of oxygen | computed | companion/design/rules.py, from Sulc and Kos 2023 |
| `rule_energy_small_unit_high_per_nm3` | 2.184 | kWh/Nm3 | high end of the small generator, per Nm3 of oxygen | computed | companion/design/rules.py, from Sulc and Kos 2023 |
| `rule_compressor_minimum_efficiency_300cfm` | 0.6923 | - | least package isentropic efficiency allowed in the USA, air-cooled, fixed speed, 300 cfm (510 m3/h) | computed | companion/design/rules.py, from 10 CFR 431.345 (cfr431345) |
| `rule_valves_strokes_per_year` | 262800 | 1/year | openings of one valve in a year at the example cycle | computed | companion/design/rules.py, from the assumed cycle |

## Read before use

- **Site limits.** WHO asks for full output from 10 to 40 C and up to 1000 m
  as a minimum. Herat (hot design 42 C, winter below 0 C) is outside
  the temperature range at both ends, and Kabul (1790 m) lies too high. The
  order must state the real site.
- **Energy.** 0.62 kWh/Nm3 is calculated compression work only; 1.2 is a
  whole plant; about 2.1 was measured on a very small unit. Never compare
  them without saying what is counted, at what pressure and what size.
- **VSA energy** (0.39) is for product at 2.7 psig. The booster is extra.
- **Zeolite.** One pilot plant gives about 15 kg per Nm3/h, both columns.
  No open source with the inventory of a hospital-size plant was found; the
  mass must come from the bed calculation.
- **Compressor efficiency.** 0.76 is an overall value from a data sheet
  quoted by Sulc and Kos; the US minimum includes the motor and package.
  The two have different bases.
- **Valves.** The service counts belong to one large butterfly valve of
  Valmet. No open rating of small angle-seat valves was found.
- **Dew point.** -46 C is at atmospheric pressure, +3 C of the dryer is at
  line pressure. The two numbers are not on one scale.
- **Not verified (paid standards):** ISO 7396-1, ISO 8573-1, ISO 10083, the
  pharmacopoeias in force, and the rules valid in Afghanistan.
- **HTM 02-01, Table 3** (diversified flows): the 2026 PDF prints rows such
  as `Qd = Qw [1 + (nW - 1)6]` that give flows far too high and look like
  lost fractions. They are not used here; only Table 2 and the operating-room
  rule of par. 4.51 are safe to quote.
