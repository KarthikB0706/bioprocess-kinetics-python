#1.
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import fsolve

#2.
VMAX = 0.050   # Top speed of the workers
KM = 5.0       # How easily workers get busy
S0 = 20.0      # Starting syrup concentration (20)
tau_vals = np.linspace(10, 1000, 100)  # 100 different wait times from 10 to 1000 min

def cstr_balance(S, S0, tau, Vmax, Km):
    rate = (Vmax * max(S, 0.0)) / (Km + max(S, 0.0))
    return S0 - S - tau * rate
#3.
S_out = []
for tau in tau_vals:
    S_ss = fsolve(cstr_balance, x0=S0/2, args=(S0, tau, VMAX, KM))[0]
    S_out.append(S_ss)

S_out = np.array(S_out)
X_cstr = (S0 - S_out) / S0 * 100
#4.
plt.figure(figsize=(7, 5))
plt.plot(tau_vals, X_cstr, "-", linewidth=2.2, label="CSTR Conversion (%)")
plt.axhline(90, color="gray", linestyle=":", label="90% Target")
plt.xlabel("Residence Time τ (min)")
plt.ylabel("Conversion (%)")
plt.title("Steady-State CSTR: Conversion vs. Residence Time")
plt.grid(True, linestyle="--", alpha=0.5)
plt.legend()
plt.tight_layout()
plt.savefig("cstr_day4.png", dpi=300)
plt.show()