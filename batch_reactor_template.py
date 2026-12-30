import numpy as np 
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

#1.#Kinetic parameters
VMAX=0.050
KM=5.0

#Initial conditions
S0=20.0
P0=0.0
T_END=600.00 ## in min

#2.#ODE Mass balances

def batch_odes(t,y,Vmax,Km):
    S,P=y
    S_pos=max(S,0.0)
    rate=(Vmax*S_pos)/(Km+S_pos)
    dS_dt=-rate
    dP_dt=rate
    return[dS_dt, dP_dt]

#3.Solve ODEs from t=0 to t=T_END

t_eval=np.linspace(0,T_END,200)
sol=solve_ivp(batch_odes,t_span=(0,T_END),y0=[S0,P0],args=(VMAX,KM),t_eval=t_eval, method="RK45")
t=sol.t
S_t=sol.y[0]
P_t=sol.y[1]

#Calculage conversion

conversion=(S0-S_t)/S0*100
idx_90=np.argmax(conversion>=90.0)
print("==batch simulation results==")
print(f"Final[S] at t={T_END:.0f}min:{S_t[-1]:.3f}mM")
print(f"Final[P] at t={T_END:.0f}min:{P_t[-1]:.3f}mM")
print(f"Final coversion :{conversion[-1]:.2f}%")

if conversion[-1]>=90.0:
    print(f"Time to 90% coversion  :{t[idx_90]:.1f}min")

#4.Plotting

plt.figure(figsize=(7, 5))
plt.plot(t, S_t, "-", linewidth=2.2, label="Substrate [S]")
plt.plot(t, P_t, "--", linewidth=2.2, label="Product [P]")
plt.axhline(0.1 * S0, color="gray", linestyle=":", linewidth=1, label="10% [S]₀ (90% conv.)")

plt.xlabel("Time (min)")
plt.ylabel("Concentration (mM)")
plt.title("Batch Enzyme Reactor: [S](t) and [P](t) Profiles")
plt.grid(True, linestyle="--", alpha=0.5)
plt.legend()
plt.tight_layout()
plt.savefig("batch_reactor_day3.png", dpi=300)
print("\nSaved plot as: batch_reactor_day3.png")
plt.show()