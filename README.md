# Cryogenic Flow & Chilldown Simulator V2

Exploratory Streamlit application for a horizontal straight cryogenic transfer line. Run locally with Python 3.11:

```bash
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

To deploy, upload this directory to a GitHub repository and select `app.py` in Streamlit Community Cloud. GitHub Pages alone cannot execute the Python server.

## Model
- Absolute inlet and outlet pressure between triple and critical pressures; inlet liquid saturation or subcooling. ParaHydrogen default, normal Hydrogen and Nitrogen selectable.
- CoolProp P,H flash; homogeneous equilibrium quality clipped to [0,1] in single-phase regions. Volumetric flows at local thermodynamic conditions, not standard conditions.
- Prescribed linear pressure distribution, integrated Darcy friction (laminar or Swamee-Jain) and acceleration pressure loss. Scalar root search matches overall pressure drop. Local momentum is not solved.
- Radial cylindrical wall and insulation resistance, constant effective internal/external HTC. No insulation heat capacity, axial conduction or radiation separately modeled.
- Implicit per-cell steady enthalpy balance; kinetic energy omitted. Transient wall energy balance with explicit, automatically limited time step; hydraulics recomputed quasi-steadily. Initial fluid inventory and front propagation not modeled. No independent fluid initial temperature; inlet temperature is imposed immediately.
- Outlet vapor includes equilibrium flashing due to pressure drop and heat input, not just heat-induced vapor. No separate attribution. Integrated vapor mass is outlet vapor, not tank boil-off.
- Default geometry/material/HTC values are illustrative and not validated. Constant wall heat capacity is a rough effective approximation; use measured effective values for screening.

## Limitations
Not a validated engineering solver. No choking or slip, no boiling-regime transitions, no minor losses, no hydrostatic head, no tank blowdown, no ortho-para conversion, no transient fluid storage. Do not use for safety decisions, relief sizing or hardware qualification. Validate against experiments and check mesh/time-step sensitivity. High pressure ratios can yield nonphysical flow estimates. No claimed numerical accuracy.

## References
- https://coolprop.org/coolprop/HighLevelAPI
- https://ntrs.nasa.gov/citations/20230009910 (cryogenic boiling correlations, not implemented)
- https://ntrs.nasa.gov/citations/20250004455 (LH2 chilldown modeling)

## Tests
`python -m unittest -v` checks basic balances and short transient for all three fluids. CI runs these tests on GitHub. Local syntax checked; dependencies unavailable in authoring environment, so numerical tests have not been executed there.

## Output schema V2
Phase columns use liquid and gas instead of LH2 and GH2. Each row includes the CoolProp fluid identifier. Nitrogen uses the same equilibrium solver with its own properties. No fluid-specific boiling correlation is implemented.
