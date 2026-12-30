import numpy as np
import matplotlib.pyplot as plt

# Same enzyme settings
Vmax = 0.05   # mM/min
Km   = 5.0    # mM
Ki   = 10.0   # mM (inhibitor strength — smaller = stronger block)
I    = 10.0   # mM (amount of fake customer present)

# Test syrup concentrations from 0 to 100 mM
S = np.linspace(0, 100, 200)

# --- 1. Three Reaction Speeds ---
# Normal Michaelis-Menten rate
v_normal = Vmax * S / (Km + S)

# Competitive inhibition (Km gets multiplied by (1 + I/Ki))
v_comp = Vmax * S / (Km * (1 + I / Ki) + S)

# Substrate inhibition (add S**2 / Ki at the bottom)
v_sub = Vmax * S / (Km + S + (S**2) / Ki)

# --- 2. Universal 7-Line Plot Wrapper ---
plt.figure(figsize=(8, 5))
plt.plot(S, v_normal, "-",  linewidth=2.2, label="Normal (No Inhibition)")
plt.plot(S, v_comp,   "--", linewidth=2.2, label="Competitive Inhibition")
plt.plot(S, v_sub,    ":",  linewidth=2.5, label="Substrate Inhibition")
plt.xlabel("Substrate Concentration [S] (mM)")
plt.ylabel("Reaction Rate v (mM/min)")
plt.title("Day 6: Enzyme Inhibition Comparison")
plt.grid(True, linestyle="--", alpha=0.5)
plt.legend()
plt.tight_layout()
plt.savefig("inhibition_day6.png", dpi=200)
plt.show()