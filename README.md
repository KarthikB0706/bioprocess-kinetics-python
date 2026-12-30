# Bioprocess Reactor & Kinetics Modeling Toolkit (Python)

A collection of reusable Python scripts (`numpy`, `scipy`, `pandas`, `statsmodels`, `matplotlib`) for core biochemical engineering kinetics, experimental design, and reactor sizing.

## Modules
- **Day 1 (`mm_template.py`)**: Weighted non-linear regression for Michaelis-Menten kinetics ($V_{max}$, $K_m$) using `scipy.optimize.curve_fit`.
- **Day 2 (`rsm_template.py`)**: Quadratic Response Surface Methodology (RSM), ANOVA, and 2D contour mapping via `statsmodels`.
- **Day 3 (`batch_reactor_template.py`)**: Time-course ODE integration for batch enzyme reactors using `scipy.integrate.solve_ivp`.
- **Day 4 (`cstr_template.py`)**: Steady-state CSTR mass balance and conversion curves using `scipy.optimize.fsolve`.
- **Day 5 (`pfr_vs_cstr_day5.py`)**: Direct comparison of PFR/Batch vs. single CSTR residence times to reach 90% conversion.
- **Day 6 (`inhibition_day6.py`)**: Reaction rate comparison for normal, competitive, and substrate-inhibited enzyme kinetics.

## Key Takeaway
With identical kinetic parameters ($V_{max} = 0.05\text{ mM/min}$, $K_m = 5.0\text{ mM}$, $S_0 = 20\text{ mM}$), a PFR/Batch reactor achieves 90% conversion in ~591 min, while a single CSTR requires over 1200 min due to immediate feed dilution.

## Plots
![PFR vs CSTR](pfr_vs_cstr_day5.png)
![Enzyme Inhibition](inhibition_day6.png)
