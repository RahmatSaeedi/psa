## Reasons and conditions

Source of this part: `companion/design/notes.md`; the numbers are filled in by `publish.py`.

- **Dead gas, `recovery_factor_dead_gas` = {recovery_factor_dead_gas}, kept.**
  f = (1 - x n_top/n_P)/(1 + n_low/n_F). The published value takes n_F and n_P of a bed WITHOUT dead gas that makes
  35 Nm3/h (135 and 18.65 mol per half cycle) and both heads full of balls. With the flows of the 0.60 m bed itself
  (179 and 20.3 mol) the same relation gives {recovery_factor_dead_gas_bed}: the first basis is too severe. But the upper head
  cannot be filled above the end of the strainer of N2; with this free space the second basis gives
  {recovery_factor_dead_gas_filled}. The two corrections cancel, so the value stays.
- **Sensitivity.** The estimate psi = psi_sim f_model f_dead f_age is {recovery_estimate} with the published factor, 0.458 with
  {recovery_factor_dead_gas_bed} and 0.441 with 0.861 (free space AND the severe basis). The design value {recovery_design} stands in this range. Larger
  doubts lie elsewhere: the assumed x = 0.5, and f_model (0.845 instead of 0.921 if compared at equal purity: psi 0.41).
- **Air, two numbers.** `feed_flow` = {feed_flow} Nm3/h is what the BALANCE asks for: F = y_P P/(y_F psi) for 35 Nm3/h at recovery 0.45.
  `feed_flow_simulated` = {feed_flow_simulated} Nm3/h is what the 0.60 m BED takes in the simulator: flux x area. They differ by 0.5 %
  because two small effects do not cancel: the diameter was rounded up from 0.595 to 0.60 m (area + 1.6 %), and the project
  cycle takes 2.1 % less air than the base cycle from which the 0.595 m came. With this air one train makes
  {feed_product_simulated} Nm3/h at recovery 0.45, still above the design peak of {demand_design_peak}. Machines, pipes and balances use `feed_flow`;
  the judgement of an acceptance test uses the MEASURED air.
- **Dryer, a condition.** The plate of {dryer_plate} m3/h holds only if BOTH the aftercooler and the condenser of the dryer take outdoor
  air by a duct: then {dryer_plate_needed} m3/h is needed, {dryer_plate_full_flow} for the whole delivery of the compressor. If both take the room air of 44 C,
  {dryer_plate_room_air} m3/h is needed and the dryer is too small on the hot day.
- **Upper head.** The balls and the strainer use the same nozzle N2. The strainer of N2 is therefore {vessel_strainer_length_top} mm long inside the head (N1: {vessel_strainer_length} mm)
  with a closed end plate; the balls are poured and levelled up to its end, 70 mm above the tangent line. The free space is
  {vessel_top_free_volume} L and {vessel_ball_mass_poured} kg of balls go in. `vessel_ball_mass` = {vessel_ball_mass} kg, with both heads full, stays the mass for loads and supports
  (upper bound). Still open: grains can sink through the four-ball gap between two layers (chapter 32).
- **Fatigue in Herat.** Upper bound of the pressure range {vessel_pressure_range_herat} bar: the crown welds last {vessel_life_crown_herat} years. Write "about 22 years" everywhere;
  a life is rounded down. The closing seam C2 has class 71 (recalled, not verified): {vessel_life_closing} years, and only if its root is fully fused.
