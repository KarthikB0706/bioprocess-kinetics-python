import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from pyDOE3 import bbdesign

# 1. Verify Box-Behnken design matrix structure (3 factors, 3 center points)
design_coded = bbdesign(3, center=3)
print(f"Generated Box-Behnken matrix shape: {design_coded.shape} (15 runs)\n")

# 2. Load experimental data from CSV
df = pd.read_csv("enzyme_doe_data.csv")
print("=== First 5 Rows of Experimental Data ===")
print(df.head(), "\n")

# 3. Fit full quadratic Response Surface Model (RSM)
# I(x**2) adds quadratic curvature terms; pH:Temp_C adds interaction terms
formula = (
    "Yield_pct ~ pH + Temp_C + Time_h "
    "+ I(pH**2) + I(Temp_C**2) + I(Time_h**2) "
    "+ pH:Temp_C + pH:Time_h + Temp_C:Time_h"
)
model = smf.ols(formula=formula, data=df).fit()

print("=== RSM Regression Summary (Check R^2, Adj R^2, and p-values) ===")
print(model.summary())

# 4. Generate 2D Contour Plot (pH vs Temp_C at fixed Time_h = 4 h)
pH_grid = np.linspace(6.0, 8.0, 50)
T_grid = np.linspace(30.0, 50.0, 50)
PH, T = np.meshgrid(pH_grid, T_grid)

grid_df = pd.DataFrame({
    "pH": PH.ravel(),
    "Temp_C": T.ravel(),
    "Time_h": 4.0  # hold 3rd factor at center point
})
Z = model.predict(grid_df).values.reshape(PH.shape)

plt.figure(figsize=(7, 5.5))
contour = plt.contourf(PH, T, Z, levels=20, cmap="viridis")
plt.colorbar(contour, label="Predicted Yield (%)")
lines = plt.contour(PH, T, Z, levels=10, colors="white", linewidths=0.6)
plt.clabel(lines, inline=True, fontsize=8, fmt="%.1f")

plt.xlabel("pH")
plt.ylabel("Temperature (°C)")
plt.title("RSM Contour Plot: Enzyme Yield (%) at Time = 4 h")
plt.tight_layout()
plt.savefig("rsm_contour_day2.png", dpi=300)
print("\nSaved contour plot as: rsm_contour_day2.png")
plt.show()