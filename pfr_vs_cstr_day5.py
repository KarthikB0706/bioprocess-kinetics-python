import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve

# Same enzyme & feed as Days 3 & 4
Vmax = 0.05   # mM/min
Km   = 5.0    # mM
S0   = 20.0   # mM

# Residence times from 10 to 1500 minutes
tau_vals = np.linspace(10, 1500, 100)

# --- 1. PFR / Batch (uses solve_ivp) ---
def pfr_ode(tau, y):
    S = max(y[0], 0)
    return [-Vmax * S / (Km + S)]

# BLANK 1: Solve pfr_ode from 0 to 1500 starting at [S0]
sol_pfr = solve_ivp(pfr_ode, [0, 1500], [S0], t_eval=tau_vals)
X_pfr = (1 - sol_pfr.y[0] / S0) * 100

# --- 2. CSTR (uses fsolve) ---
X_cstr = []
for tau in tau_vals:
    # Balance: S_in - S_out - tau * rate = 0
    def balance(S):
        return S0 - S - tau * (Vmax * S / (Km + S))
    # BLANK 2: Find the root S_out starting from guess S0/2
    S_out = fsolve(balance, S0 / 2)[0]
    X_cstr.append((1 - S_out / S0) * 100)

# --- 3. Universal 7-Line Plot Wrapper ---
plt.figure(figsize=(8, 5))
plt.plot(tau_vals, X_pfr,  "-",  linewidth=2.2, label="PFR / Batch (%)")
plt.plot(tau_vals, X_cstr, "--", linewidth=2.2, label="Single CSTR (%)")
# BLANK 3: Draw a horizontal dotted line at 90% target
plt.axhline(90, color="gray", linestyle=":", label="90% Target")
plt.xlabel("Residence Time τ (min)")
plt.ylabel("Conversion (%)")
plt.title("Day 5: PFR / Batch vs. Single CSTR")
plt.grid(True, linestyle="--", alpha=0.5)
plt.legend()
plt.tight_layout()
plt.savefig("pfr_vs_cstr_day5.png", dpi=200)
plt.show()