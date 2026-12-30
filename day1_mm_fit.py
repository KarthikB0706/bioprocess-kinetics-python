import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.stats import t

data = {
    'S_mM': [0.10, 0.25, 0.50, 1.00, 2.00, 4.00, 6.00, 10.00],
    'r1':   [0.0081, 0.0165, 0.0252, 0.0328, 0.0395, 0.0439, 0.0462, 0.0481],
    'r2':   [0.0086, 0.0174, 0.0241, 0.0345, 0.0408, 0.0445, 0.0470, 0.0472],
    'r3':   [0.0079, 0.0169, 0.0248, 0.0332, 0.0399, 0.0431, 0.0468, 0.0485]
}
df = pd.DataFrame(data)

##Finding mean and STD

rate_cols=['r1','r2','r3']
df['v_mean']=df[rate_cols].mean(axis=1)
df['v_std']=df[rate_cols].std(axis=1,ddof=1)

def michaelis_menten(S,Vmax,Km):
    return(Vmax*S)/(Km+S)

S=df['S_mM'].values
v=df['v_mean'].values
sigma=df['v_std'].values

popt, pcov=curve_fit(michaelis_menten,
S,v,p0=[0.05,0.5],sigma=sigma,
absolute_sigma=True,bounds=(0,np.inf))

Vmax_fit,Km_fit= popt

perr=np.sqrt(np.diag(pcov))
dof =max(0,len(S)-(len(popt)))
tval=t.ppf(0.975,dof)
ci95=tval*perr

v_pred=michaelis_menten(S,*popt)
ss_res=np.sum((v-v_pred)**2)
ss_tot=np.sum((v-np.mean(v))**2)
r_squared=1-(ss_res/ss_tot)

print("===Michaelis-Menten results===")
print(f"Vmax={Vmax_fit:.4f} +/-{ci95[0]:.4f} mol/(m^3*s) [95% CI]")
print(f"Km={Km_fit:.4f} +/-{ci95[1]:.4f}mM) [95% CI]")
print(f"R^2={r_squared:.4f}")

S_smooth =np.linspace(0,10.5,200)
plt.figure(figsize=(7,4.5),dpi=150)
plt.errorbar(S, v, yerr=sigma, fmt='ko', capsize=4, markersize=6,
             label='Experimental Data (n=3, mean ± SD)')
plt.plot(S_smooth, michaelis_menten(S_smooth, *popt), 'b-', linewidth=2,
         label=f'MM Fit ($V_{{max}}$={Vmax_fit:.4f}, $K_m$={Km_fit:.3f})')

plt.xlabel('Substrate Concentration [S] (mM)', fontsize=11)
plt.ylabel('Initial Rate $v_0$ (mol/m³·s)', fontsize=11)
plt.title('Michaelis-Menten Kinetic Parameter Estimation', fontsize=12)
plt.legend(loc='lower right', frameon=True)
plt.grid(True, linestyle='--', alpha=0.4)
plt.tight_layout()

plt.savefig('mm_fit_day1.png', dpi=300)
print("\nSaved figure as: mm_fit_day1.png")
plt.show()
