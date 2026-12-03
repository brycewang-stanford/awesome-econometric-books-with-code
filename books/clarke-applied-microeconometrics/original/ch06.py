# ---- Code Call-out 6.1: Non-parametric estimation procedures
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

x = np.linspace(-3, 3, 500)
y = np.sin(x) + np.random.normal(0, 0.1, 500)

df = pd.DataFrame({'x': x, 'y': y})

plt.figure(figsize=(8, 6))
plt.scatter(df['x'], df['y'], s=10, alpha=0.7)

plt.xlim(-3, 3)
plt.xticks(np.arange(-3, 4, 1))
plt.ylim(-1.5, 1.5)
plt.yticks(np.arange(-1.5, 2, 0.5))

plt.title(r"Simulated data: $y = \sin(x) + \epsilon$, $\epsilon \sim \mathcal{N}(0,0.1)$")

plt.show()

# ---- Bandwidth and Kernel Choices
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.neighbors import KernelDensity

df = pd.DataFrame({'x': np.linspace(-3, 3, 500)})
df['y'] = np.sin(df['x']) + np.random.normal(0, 0.1, 500)


kernels = ['epanechnikov', 'linear', 'gaussian', 'tophat']  # Epanechnikov, triangular, normal, uniforme
colors = ['cyan', 'purple', 'navy', 'red']
labels = ['Epanechnikov', 'Triangle', 'Normal', 'Uniform']
bandwidth = 0.190244857389878

x_vals = np.linspace(df['y'].min(), df['y'].max(), 500).reshape(-1, 1)
plt.figure(figsize=(8, 5))
for kernel, color, label in zip(kernels, colors, labels):
    kde = KernelDensity(kernel=kernel, bandwidth=bandwidth).fit(df['y'].values.reshape(-1, 1))
    log_dens = kde.score_samples(x_vals)
    plt.plot(x_vals, np.exp(log_dens), color=color, linewidth=1.5, label=label)

plt.title(f"Kernel density estimations (bandwidth={bandwidth})")
plt.xlabel("y")
plt.ylabel("Density")
plt.legend(title="Kernel Function", loc='upper right')
plt.grid(True, linestyle='--', alpha=0.5)
plt.show()

# ---- Bandwidth and Kernel Choices
bandwidths = [None, 0.1, 0.2, 0.4, 0.8]  # None representa el bandwidth óptimo
colors = ['purple', 'red', 'navy', 'forestgreen', 'magenta']
labels = ['Optimal', '0.1', '0.2', '0.4', '0.8']

x_vals = np.linspace(df['y'].min(), df['y'].max(), 500).reshape(-1, 1)
plt.figure(figsize=(8, 5))
for bw, color, label in zip(bandwidths, colors, labels):
    if bw is None:
        bw = 1.06 * df['y'].std() * (len(df['y']) ** -0.2)  # Regla de Silverman
    kde = KernelDensity(kernel='linear', bandwidth=bw).fit(df['y'].values.reshape(-1, 1))
    log_dens = kde.score_samples(x_vals)
    plt.plot(x_vals, np.exp(log_dens), color=color, linewidth=1.5, label=label)

plt.title("Kernel density estimations with different bandwidths for triangular kernel")
plt.xlabel("y")
plt.ylabel("Density")
plt.legend(title="Bandwidth", loc='upper right')
plt.grid(True, linestyle='--', alpha=0.5)
plt.show()

# ---- Local Linear and Nadaraya-Watson Estimation
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

df = pd.DataFrame({'x': np.linspace(-3, 3, 500)})
df['y'] = np.sin(df['x']) + np.random.normal(0, 0.1, 500)

def epanechnikov_kernel(u):
    return 0.75 * (1 - u**2) * (np.abs(u) <= 1)

def triangular_kernel(u):
    return (1 - np.abs(u)) * (np.abs(u) <= 1)

# Estimador de Nadaraya-Watson
def nadaraya_watson(x_train, y_train, x_eval, bandwidth, kernel):
    y_pred = np.zeros_like(x_eval)
    for i, x0 in enumerate(x_eval):
        weights = kernel((x_train - x0) / bandwidth)
        if np.sum(weights) > 0:
            y_pred[i] = np.sum(weights * y_train) / np.sum(weights)
        else:
            y_pred[i] = 0  # Evitar divisiones por cero
    return y_pred
x_eval = np.linspace(-3, 3, 500)
bandwidth = 0.3

# Kernel predictions
nw_pred_epa = nadaraya_watson(df['x'].values, df['y'].values, x_eval, bandwidth, epanechnikov_kernel)
nw_pred_tri = nadaraya_watson(df['x'].values, df['y'].values, x_eval, bandwidth, triangular_kernel)

# ---- Local Linear and Nadaraya-Watson Estimation
def epanechnikov_kernel(u):
    return 0.75 * (1 - u**2) * (np.abs(u) <= 1)

def triangular_kernel(u):
    return (1 - np.abs(u)) * (np.abs(u) <= 1)

def local_linear_regression(x_train, y_train, x_eval, bandwidth, kernel):
    y_pred = np.zeros_like(x_eval)
    for i, x0 in enumerate(x_eval):
        weights = kernel((x_train - x0) / bandwidth)
        X = np.vstack([np.ones_like(x_train), x_train - x0]).T
        W = np.diag(weights)
        if np.linalg.det(X.T @ W @ X) > 1e-10:  # Evitar matrices singulares
            beta = np.linalg.inv(X.T @ W @ X) @ (X.T @ W @ y_train)
            y_pred[i] = beta[0]  # Intercepto como predicción
        else:
            y_pred[i] = np.mean(y_train)  # Valor medio si no hay pesos significativos
    return y_pred


x_eval = np.linspace(-3, 3, 500)
bandwidth = 0.3

# Kernel predictions
llr_pred_epa = local_linear_regression(df['x'].values, df['y'].values, x_eval, bandwidth, epanechnikov_kernel)
llr_pred_tri = local_linear_regression(df['x'].values, df['y'].values, x_eval, bandwidth, triangular_kernel)

# ---- Local Linear and Nadaraya-Watson Estimation
plt.figure(figsize=(10,15))
plt.scatter(df['x'], df['y'], s=15, alpha=0.2, label='Data')
plt.plot(x_eval, nw_pred_epa, color='cyan', linewidth=1, label='NW Epanechnikov')
plt.plot(x_eval, nw_pred_tri, color='red', linewidth=1, label='NW Triangle')
plt.plot(x_eval, llr_pred_epa, color='forestgreen', linewidth=1, label='LLR Epanechnikov')
plt.plot(x_eval, llr_pred_tri, color='purple', linewidth=1, label='LLR Triangle')
plt.xlabel("x")
plt.ylabel("y")
plt.title("Non-parametric regressions with different methods")
plt.legend()
plt.grid(True, linestyle='--', alpha=0.2)
plt.show()

# ---- Local Linear and Nadaraya-Watson Estimation
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

df = pd.DataFrame({'x': np.linspace(-3, 3, 500)})
df['y'] = np.sin(df['x']) + np.random.normal(0, 0.1, 500)

def triangular_kernel(u):
    return (1 - np.abs(u)) * (np.abs(u) <= 1)

def local_linear_regression(x_train, y_train, x_eval, bandwidth, kernel):
    y_pred = np.zeros_like(x_eval)
    for i, x0 in enumerate(x_eval):
        weights = kernel((x_train - x0) / bandwidth)
        X = np.vstack([np.ones_like(x_train), x_train - x0]).T
        W = np.diag(weights)
        if np.linalg.det(X.T @ W @ X) > 1e-10:  # Evitar matrices singulares
            beta = np.linalg.inv(X.T @ W @ X) @ (X.T @ W @ y_train)
            y_pred[i] = beta[0]  # Intercepto como predicción
        else:
            y_pred[i] = np.mean(y_train)  # Valor medio si no hay pesos significativos
    return y_pred

x_eval = np.linspace(-3, 3, 500)
bandwidths = [0.25, 0.5]

nw_preds = {bw: nadaraya_watson(df['x'].values, df['y'].values, x_eval, bw, triangular_kernel) for bw in bandwidths}
llr_preds = {bw: local_linear_regression(df['x'].values, df['y'].values, x_eval, bw, triangular_kernel) for bw in bandwidths}

plt.figure(figsize=(8, 5))
plt.scatter(df['x'], df['y'], s=10, alpha=0.5, label='Data')
plt.plot(x_eval, nw_preds[0.25], color='red', linewidth=2, label='0.25 (NW)')
plt.plot(x_eval, nw_preds[0.5], color='cyan', linewidth=2, label='0.5 (NW)')
plt.plot(x_eval, llr_preds[0.25], color='forestgreen', linewidth=2, label='0.25 (LL)')
plt.plot(x_eval, llr_preds[0.5], color='blue', linewidth=2, label='0.5 (LL)')
plt.xlabel("x")
plt.ylabel("y")
plt.title("Non-parametric fits (NW and LLR) with different bandwidths")
plt.legend()
plt.grid(True, linestyle='--', alpha=0.5)
plt.show()

# ---- Examining the implications for regression-discontinuity estimation
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

df = pd.DataFrame({'x': np.linspace(-3, 3, 500)})
df['y'] = np.sin(df['x']) + np.random.normal(0, 0.1, 500)
df['y'] += (df['x'] > 0)

plt.figure(figsize=(8, 5))
plt.scatter(df['x'], df['y'], s=10, alpha=0.5, label='Data')
plt.axvline(x=0, color='red', linestyle='dashed', linewidth=1, label='Discontinuity at x=0')
plt.xlim(-3, 3)
plt.ylim(-1.5, 2.5)
plt.xticks(np.arange(-3, 4, 1))
plt.yticks(np.arange(-1.5, 3, 0.5))
plt.xlabel("x")
plt.ylabel("y")
plt.title("Simulated data with discontinuity at x = 0")
plt.legend()
plt.grid(True, linestyle='--', alpha=0.5)
plt.show()

# ---- Examining the implications for regression-discontinuity estimation
x_eval_left = np.linspace(-3, 0, 250)
x_eval_right = np.linspace(0, 3, 250)
bandwidth = 0.3

nw_pred_left = nadaraya_watson(df['x'][df['x'] <= 0].values, df['y'][df['x'] <= 0].values, x_eval_left, bandwidth, triangular_kernel)
nw_pred_right = nadaraya_watson(df['x'][df['x'] > 0].values, df['y'][df['x'] > 0].values, x_eval_right, bandwidth, triangular_kernel)
llr_pred_left = local_linear_regression(df['x'][df['x'] <= 0].values, df['y'][df['x'] <= 0].values, x_eval_left, bandwidth, triangular_kernel)
llr_pred_right = local_linear_regression(df['x'][df['x'] > 0].values, df['y'][df['x'] > 0].values, x_eval_right, bandwidth, triangular_kernel)

plt.figure(figsize=(8, 5))
plt.scatter(df['x'], df['y'], s=10, alpha=0.5, label='Data')
plt.axvline(x=0, color='red', linestyle='dashed', linewidth=1, label='Discontinuity at x=0')
plt.plot(x_eval_left, nw_pred_left, color='blue', linewidth=2, linestyle='solid', label='NW (Left)')
plt.plot(x_eval_right, nw_pred_right, color='blue', linewidth=2, linestyle='solid', label='NW (Right)')
plt.plot(x_eval_left, llr_pred_left, color='forestgreen', linewidth=2,label='LLR (Left)')
plt.plot(x_eval_right, llr_pred_right, color='forestgreen', linewidth=2,label='LLR (Right)')
plt.xlabel("x")
plt.ylabel("y")
plt.title("Non-parametric fits (NW and LLR) with Discontinuity at x = 0")
plt.legend()
plt.grid(True, linestyle='--', alpha=0.5)
plt.show()

# ---- Examining the implications for regression-discontinuity estimation
nw_pred_left = nadaraya_watson(df['x'][df['x'] <= 0].values, df['y'][df['x'] <= 0].values, x_eval_left, bandwidth, triangular_kernel)
nw_pred_right = nadaraya_watson(df['x'][df['x'] > 0].values, df['y'][df['x'] > 0].values, x_eval_right, bandwidth, triangular_kernel)
llr_pred_left = local_linear_regression(df['x'][df['x'] <= 0].values, df['y'][df['x'] <= 0].values, x_eval_left, bandwidth, triangular_kernel)
llr_pred_right = local_linear_regression(df['x'][df['x'] > 0].values, df['y'][df['x'] > 0].values, x_eval_right, bandwidth, triangular_kernel)

NWs_l = np.empty((1000, len(x_eval_left)))
NWs_r = np.empty((1000, len(x_eval_right)))
LLRs_l = np.empty((1000, len(x_eval_left)))
LLRs_r = np.empty((1000, len(x_eval_right)))

# ---- Examining the implications for regression-discontinuity estimation
for i in range(1000):
    # Simular datos
    df_aux = df.copy()
    df_aux['y'] = np.sin(df_aux['x']) + (df_aux['x'] > 0) + np.random.normal(0, 0.1, len(df_aux))
    
    # Estimaciones
    ## NW
    nw_l_aux = nadaraya_watson(df_aux['x'][df_aux['x'] <= 0].values, 
                               df_aux['y'][df_aux['x'] <= 0].values, 
                               x_eval_left, 0.25, triangular_kernel)
    
    nw_r_aux = nadaraya_watson(df_aux['x'][df_aux['x'] > 0].values, 
                               df_aux['y'][df_aux['x'] > 0].values, 
                               x_eval_right, 0.25, triangular_kernel)
    
    ## LLR
    llr_l_aux = local_linear_regression(df_aux['x'][df_aux['x'] <= 0].values, 
                                        df_aux['y'][df_aux['x'] <= 0].values, 
                                        x_eval_left, 0.25, triangular_kernel)
    
    llr_r_aux = local_linear_regression(df_aux['x'][df_aux['x'] > 0].values, 
                                        df_aux['y'][df_aux['x'] > 0].values, 
                                        x_eval_right, 0.25, triangular_kernel)
    
    # Almacenar resultados
    ## NW
    NWs_l[i, :] = nw_l_aux
    NWs_r[i, :] = nw_r_aux
    
    ## LLR
    LLRs_l[i, :] = llr_l_aux
    LLRs_r[i, :] = llr_r_aux

# ---- Examining the implications for regression-discontinuity estimation
NWs_l_aux = pd.DataFrame({'x': x_eval_left, 'p2_5': np.nan, 'p97_5': np.nan})
for i in range(len(NWs_l_aux)):
    NWs_l_aux.at[i, 'p2_5'] = np.quantile(NWs_l[:, i], 0.025)
    NWs_l_aux.at[i, 'p97_5'] = np.quantile(NWs_l[:, i], 0.975)

NWs_r_aux = pd.DataFrame({'x': x_eval_right, 'p2_5': np.nan, 'p97_5': np.nan})
for i in range(len(NWs_r_aux)):
    NWs_r_aux.at[i, 'p2_5'] = np.quantile(NWs_r[:, i], 0.025)
    NWs_r_aux.at[i, 'p97_5'] = np.quantile(NWs_r[:, i], 0.975)

LLRs_l_aux = pd.DataFrame({'x': x_eval_left, 'p2_5': np.nan, 'p97_5': np.nan})
for i in range(len(LLRs_l_aux)):
    LLRs_l_aux.at[i, 'p2_5'] = np.quantile(LLRs_l[:, i], 0.025)
    LLRs_l_aux.at[i, 'p97_5'] = np.quantile(LLRs_l[:, i], 0.975)

LLRs_r_aux = pd.DataFrame({'x': x_eval_right, 'p2_5': np.nan, 'p97_5': np.nan})
for i in range(len(LLRs_r_aux)):
    LLRs_r_aux.at[i, 'p2_5'] = np.quantile(LLRs_r[:, i], 0.025)
    LLRs_r_aux.at[i, 'p97_5'] = np.quantile(LLRs_r[:, i], 0.975)

# ---- Examining the implications for regression-discontinuity estimation
import matplotlib.pyplot as plt

fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(12, 5))

# Gráfico de Nadaraya-Watson
ax = axes[0]
ax.plot(df['x'], np.sin(df['x']) + (df['x'] > 0), color='black', linewidth=1, alpha=0.7, label="DGP")
ax.axvline(x=0, color='red', linestyle='dashed', linewidth=1)
ax.plot(NWs_l_aux['x'], NWs_l_aux['p2_5'], color='blue', linestyle='dashed', linewidth=1, label="IC")
ax.plot(NWs_l_aux['x'], NWs_l_aux['p97_5'], color='blue', linestyle='dashed', linewidth=1)
ax.plot(NWs_r_aux['x'], NWs_r_aux['p2_5'], color='blue', linestyle='dashed', linewidth=1)
ax.plot(NWs_r_aux['x'], NWs_r_aux['p97_5'], color='blue', linestyle='dashed', linewidth=1)
ax.set_xlim(-3, 3)
ax.set_ylim(-1.5, 2.5)
ax.set_xticks(np.arange(-3, 4, 1))
ax.set_yticks(np.arange(-1.5, 3, 0.5))
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_title("Nadaraya-Watson Regression")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.15), ncol=2)
ax.grid(True, linestyle='--', alpha=0.5)

# Gráfico de Regresión Local Lineal
ax = axes[1]
ax.plot(df['x'], np.sin(df['x']) + (df['x'] > 0), color='black', linewidth=1, alpha=0.7, label="DGP")
ax.axvline(x=0, color='red', linestyle='dashed', linewidth=1)
ax.plot(LLRs_l_aux['x'], LLRs_l_aux['p2_5'], color='blue', linestyle='dashed', linewidth=1, label="IC")
ax.plot(LLRs_l_aux['x'], LLRs_l_aux['p97_5'], color='blue', linestyle='dashed', linewidth=1)
ax.plot(LLRs_r_aux['x'], LLRs_r_aux['p2_5'], color='blue', linestyle='dashed', linewidth=1)
ax.plot(LLRs_r_aux['x'], LLRs_r_aux['p97_5'], color='blue', linestyle='dashed', linewidth=1)
ax.set_xlim(-3, 3)
ax.set_ylim(-1.5, 2.5)
ax.set_xticks(np.arange(-3, 4, 1))
ax.set_yticks(np.arange(-1.5, 3, 0.5))
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_title("Local Linear Regression")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.15), ncol=2)
ax.grid(True, linestyle='--', alpha=0.5)

plt.tight_layout()
plt.show()

# ---- Examining the implications for regression-discontinuity estimation
import matplotlib.pyplot as plt

fig, axes = plt.subplots(nrows=1, ncols=2, figsize=(12, 5))

# Gráfico de Nadaraya-Watson
ax = axes[0]
# Datos
ax.plot(df[df['x'] <= 0]['x'], np.sin(df[df['x'] <= 0]['x']) + (df[df['x'] <= 0]['x'] > 0),
        color='black', linewidth=1, alpha=0.7, label="DGP")
ax.plot(df[df['x'] > 0]['x'], np.sin(df[df['x'] > 0]['x']) + (df[df['x'] > 0]['x'] > 0),
        color='black', linewidth=1, alpha=0.7)

ax.axvline(x=0, color='red', linestyle='dashed', linewidth=1)

# Intervalos de confianza NW
ax.plot(NWs_l_aux['x'], NWs_l_aux['p2_5'], color='blue', linestyle='dashed', linewidth=1, label="CI")
ax.plot(NWs_l_aux['x'], NWs_l_aux['p97_5'], color='blue', linestyle='dashed', linewidth=1)
ax.plot(NWs_r_aux['x'], NWs_r_aux['p2_5'], color='blue', linestyle='dashed', linewidth=1)
ax.plot(NWs_r_aux['x'], NWs_r_aux['p97_5'], color='blue', linestyle='dashed', linewidth=1)

ax.set_xlim(-0.5, 0.5)
ax.set_ylim(-0.75, 1.75)
ax.set_xticks(np.arange(-0.5, 0.6, 0.25))
ax.set_yticks(np.arange(-1, 2.1, 0.5))
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_title("Nadaraya-Watson Regression")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.15), ncol=2)
ax.grid(True, linestyle='--', alpha=0.5)

# Gráfico de Regresión Local Lineal
ax = axes[1]
# Datos
ax.plot(df[df['x'] <= 0]['x'], np.sin(df[df['x'] <= 0]['x']) + (df[df['x'] <= 0]['x'] > 0),
        color='black', linewidth=1, alpha=0.7, label="DGP")
ax.plot(df[df['x'] > 0]['x'], np.sin(df[df['x'] > 0]['x']) + (df[df['x'] > 0]['x'] > 0),
        color='black', linewidth=1, alpha=0.7)

ax.axvline(x=0, color='red', linestyle='dashed', linewidth=1)

# Intervalos de confianza LLR
ax.plot(LLRs_l_aux['x'], LLRs_l_aux['p2_5'], color='blue', linestyle='dashed', linewidth=1, label="CI")
ax.plot(LLRs_l_aux['x'], LLRs_l_aux['p97_5'], color='blue', linestyle='dashed', linewidth=1)
ax.plot(LLRs_r_aux['x'], LLRs_r_aux['p2_5'], color='blue', linestyle='dashed', linewidth=1)
ax.plot(LLRs_r_aux['x'], LLRs_r_aux['p97_5'], color='blue', linestyle='dashed', linewidth=1)

ax.set_xlim(-0.5, 0.5)
ax.set_ylim(-0.75, 1.75)
ax.set_xticks(np.arange(-0.5, 0.6, 0.25))
ax.set_yticks(np.arange(-1, 2.1, 0.5))
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_title("Local Linear Regression")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.15), ncol=2)
ax.grid(True, linestyle='--', alpha=0.5)

plt.tight_layout()
plt.show()

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
# Import libraries
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
sns.set_theme()
from statsmodels.formula.api import ols
import statsmodels.api as sm
from rdrobust import rdrobust

# Load data
dwi = pd.read_stata("data/Hansen_2015.dta")

# Create a binary variable for DUI cutoff
dwi['dui'] = (dwi['bac1'] >= 0.08).astype(int)

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
# Visualize the distribution of BAC
plt.figure(figsize=(10, 6))
sns.histplot(dwi['bac1'], bins=250, color='skyblue', kde=False)
plt.axvline(x=0.08, color='tomato', linestyle='--', linewidth=2, alpha=0.7)
plt.axvline(x=0.15, color='tomato', linestyle='--', linewidth=2, alpha=0.7)
plt.xlabel("BAC")
plt.ylabel("Frequency")
plt.title("BAC histogram")
plt.show()

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
# Scatter plot of DUI status by BAC
plt.figure(figsize=(10, 6))
sns.scatterplot(x='bac1', y='dui', data=dwi, alpha=0.2)
plt.axvline(x=0.08, color='tomato', linestyle='--')
plt.xlabel("BAC")
plt.ylabel("DUI")
plt.show()

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
# Center the bac1 variable around the DUI threshold by subtracting 0.08
dwi['bac1'] = dwi['bac1'] - 0.08

# Run rdrobust with uniform kernel
rdd_result = rdrobust(y=dwi['recidivism'], x=dwi['bac1'], kernel='uniform')
print(rdd_result)

# Save the RD estimate coefficient for reference
coef_rdrobust_value = rdd_result.coef.iloc[0,0]
print("Coefficient from rdrobust:", coef_rdrobust_value)

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
# Create interaction terms
dwi['bacXabove'] = dwi['bac1'] * dwi['dui']

# OLS regression
ols_model = ols("recidivism ~ dui + bac1 + bacXabove", data=dwi).fit()

# Extract coefficients
b0 = ols_model.params['Intercept']
b_dui = ols_model.params['dui']
b_bac1 = ols_model.params['bac1']
b_bacXabove = ols_model.params['bacXabove']

# Generate predicted values for below and above threshold groups
dwi['y_below'] = np.where(dwi['bac1'] < 0, b0 + b_bac1 * dwi['bac1'], np.nan)
dwi['y_above'] = np.where(dwi['bac1'] > 0, (b0 + b_dui) + (b_bac1 + b_bacXabove) * dwi['bac1'], np.nan)

# Plot predicted recidivism vs. centered BAC
plt.figure(figsize=(10, 6))
plt.plot(dwi['bac1'], dwi['y_below'], color='black')
plt.plot(dwi['bac1'], dwi['y_above'], color='black')
plt.axvline(x=0, color='red', linestyle='-', linewidth=1)
plt.xlabel("Normalized Blood Alcohol Content")
plt.ylabel("Predicted Recidivism")
plt.show()

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
# Calculate optimal bandwidths from rdrobust
left_bandwidth = rdd_result.bws.iloc[0,0]
right_bandwidth = rdd_result.bws.iloc[0,1]

# Filter observations within bandwidth
filtered_data = dwi[(dwi['bac1'] > -left_bandwidth) & (dwi['bac1'] < right_bandwidth)]

# Manual OLS within bandwidth
manual_ols = ols("recidivism ~ dui + bac1 + bacXabove", data=filtered_data).fit()
coef_manual = manual_ols.params['dui']

print("Coefficient from rdrobust with controls:", coef_rdrobust_value)
print("Manual coefficient with controls:", coef_manual)

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
# Run rdrobust with the default triangular kernel
rdd_result_triangle = rdrobust(y=dwi['recidivism'], x=dwi['bac1'])

# Extract lower and upper bandwidths
lower = -rdd_result.bws.iloc[0,0]
upper = rdd_result.bws.iloc[0,1]
coef_rdrobust_triangle = rdd_result_triangle.coef.iloc[0,0]

print(f"Our estimation bandwidth is from {lower} to {upper}")
print("Our RD Robust coefficient with triangular kernel:", coef_rdrobust_triangle)

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
# Generate triangular weights
dwi['K'] = left_bandwidth - abs(dwi['bac1'])
dwi.loc[dwi['K'] < 0, 'K'] = np.nan  # Replace negative weights with NA

# Sort the data frame by bac1 for plot
dwi = dwi.sort_values(by=['bac1'])

# Plot kernel weights
plt.figure(figsize=(10, 6))
plt.plot(dwi['bac1'], dwi['K'], color='red')
plt.xlim(-0.05, 0.05)
plt.xlabel("Blood Alcohol Content (recentred)")
plt.ylabel("Kernel Weight")
plt.show()

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
# Manual OLS with kernel weights
manual_ols_weighted = ols("recidivism ~ dui + bac1 + bacXabove", data=dwi, weights=dwi['K']).fit()
coef_manual_triangle = manual_ols_weighted.params['dui']

print(f"rdrobust triangular kernel: {coef_rdrobust_triangle:08.7f}")
print(f"manual triangular kernel  : {coef_manual_triangle:08.7f}")

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
# Generate linear and quadratic interaction terms
dwi['bac_sq'] = dwi['bac1'] ** 2
dwi['bac_sqXabove'] = dwi['bac_sq'] * dwi['dui']

# Run rdrobust with quadratic fit
rdd_result_quad = rdrobust(y=dwi['recidivism'], x=dwi['bac1'], p=2, kernel="uniform")

# Extract bandwidths and manually replicate the quadratic fit within the bandwidth
left_bandwidth = rdd_result_quad.bws.iloc[0,0]
right_bandwidth = rdd_result_quad.bws.iloc[0,1]
filtered_data_quad = dwi[(dwi['bac1'] > -left_bandwidth) & (dwi['bac1'] < right_bandwidth)]

# Manual OLS with quadratic fit
manual_ols_quad = ols("recidivism ~ dui + bac1 + bacXabove + bac_sq + bac_sqXabove", data=filtered_data_quad).fit()

# Display manual OLS summary
print(manual_ols_quad.summary())

# ---- Code Call-out 6.3: Fuzzy RDD, First Stages, and Reduced Forms
import pandas as pd
import matplotlib.pyplot as plt
from rdrobust import rdrobust, rdplot

# Load data
data = pd.read_stata("data/Angrist_Lavy_1999.dta")

# ---- Code Call-out 6.3: Fuzzy RDD, First Stages, and Reduced Forms
collapsed = data.groupby("c_size")[["avgverb", "classize"]].mean().reset_index()
plt.plot(collapsed["c_size"], collapsed["classize"], color="black")
plt.axvline(39, linestyle="dashed", color="grey")
plt.axvline(79, linestyle="dashed", color="grey")
plt.xlabel("Cohort size")
plt.ylabel("Class size")
plt.tight_layout()
plt.show()

# ---- Estimating the “First Stage”
# Implement rdrobust with default settings (cut-off = 40)
first_stage_results = rdrobust(y=data["classize"], x=data["c_size"], c=40)
print(first_stage_results)

# Extract coefficient for the first stage
coef_first_stage = first_stage_results.coef.values[0][0]

# Extract the optimal bandwidth
bandwidth_fs = first_stage_results.bws.values[0, 1]
print(f"Optimal bandwidth: {bandwidth_fs:.3f}")

# ---- Estimating the “First Stage”
# Visualise the discontinuity in class size at 40 students
out = rdplot(y=data["classize"], x=data["c_size"], c=40,
             x_label="Enrollment", y_label="Class size",
             p=2,kernel="Triangular")
print(out)
plt.tight_layout()
plt.show()

# ---- Estimating the Reduced Form
# Implement rdrobust with the first-stage bandwidth (cut-off = 40)
reduced_form_results = rdrobust(y=data["avgverb"], x=data["c_size"], c=40, h=bandwidth_fs)
print(reduced_form_results)

# Extract coefficient from the reduced form model
coef_reduced_form = reduced_form_results.coef.values[0][0]

# ---- Estimating the Reduced Form
out = rdplot(y=data["avgverb"], x=data["c_size"], c=40, p=2,
             kernel="Triangular", x_label="Enrollment", 
             y_label="Test scores Verbal (reading scores)")
print(out)
plt.tight_layout()
plt.show()

# ---- Putting things together
# Run Fuzzy RD
fuzzy_rd_results = rdrobust(y=data["avgverb"], x=data["c_size"], c=40,
                            fuzzy=data["classize"], h=bandwidth_fs)
print(fuzzy_rd_results)

# Now compare with ratio of previously generated point estimates
manual_RDF = coef_reduced_form / coef_first_stage
print(f"Fuzzy RD (Manual) Estimate: {manual_RDF:9.3f}")

# ---- Working with the Optimal Bandwidth
# Estimate Fuzzy RD for optimal bandwidth
fuzzy_rd_results = rdrobust(y=data["avgverb"], x=data["c_size"], c=40,
                            fuzzy=data["classize"])
print(fuzzy_rd_results)
fuzzy_bandwidth = fuzzy_rd_results.bws.values[0, 1]

# Estimate reduced form with this bandwidth
reduced_form_results = rdrobust(y=data["avgverb"], x=data["c_size"], c=40,
                                h=fuzzy_bandwidth)
RF = reduced_form_results.coef.values[0][0]

# Estimate first stage with this bandwidth
first_stage_results = rdrobust(y=data["classize"], x=data["c_size"], c=40,
                               h=fuzzy_bandwidth)
FS = first_stage_results.coef.values[0][0]

# Compare with automatic implementation
print(f"Fuzzy RD (Manual) Estimate is: {RF / FS:9.3f}")

# ---- Code Call-out 6.4: Manipulation and balance tests in RDD
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from rdrobust import rdrobust
from rddensity import rddensity, rdplotdensity

# Load the dataset
df = pd.read_stata("data/Holden_2016.dta")

# Keep only primary schools and generate normalised running variable
df = df[df['stype'] == 'E'].copy()
df['norm'] = df['api_rank'] - 643

# Generate normalised scores for reading and math
df['z_mathscore'] = (df['mathscore']    - df['mathscore'].mean())    / df['mathscore'].std()
df['z_readscore'] = (df['readingscore'] - df['readingscore'].mean()) / df['readingscore'].std()

# Generate average score
df['average_score'] = df[['z_mathscore', 'z_readscore']].mean(axis=1)

# ---- Tests of Balance of the Running Variable
plt.figure(figsize=(10, 6))
plt.hist(df['norm'], bins=50, edgecolor='black')
plt.xlabel("Normalized API Score (norm)")
plt.ylabel("Frequency")
plt.title("Histogram of Norm Variable Around Cutoff")
plt.tight_layout()
plt.show()

# ---- Tests of Balance of the Running Variable
# Filter data after 2004
df_filtered = df[df['year'] > 2004].copy()

# Run rddensity test
results = rddensity(df_filtered['norm'], c=0, bino_flag=False)
results

# Plot the density
rdplotdensity(results, df_filtered['norm'])

# ---- Tests of Balance of the Running Variable
# Run rddensity with binomial test, window of 2 points
results_bino = rddensity(df_filtered['norm'], c=0, binoW=2)
results_bino

# ---- Tests of Covariate Balance
# Run rdrobust with main outcome
rdrobust_results = rdrobust(
    y        = df[df['year'] > 2004]['average_score'].values,
    x        = df[df['year'] > 2004]['norm'].values,
    scalepar = -1
)
print(rdrobust_results)

# ---- Tests of Covariate Balance
covars = [
    "average_score", "total", "pct_hi", "pct_wh",
    "pct_other", "fte_t", "fte_a", "fte_p", "classsize"
]

# ---- Tests of Covariate Balance
# Pre-treatment data
df_pre = df[df['year'] < 2004].copy()

# Create DataFrame to store results
rd_balance = pd.DataFrame({
    "variable": covars,
    "mean":     np.nan,
    "RDest":    np.nan,
    "LB":       np.nan,
    "UB":       np.nan
})

# Loop through each covariate
for i, covar in enumerate(covars):
    # Compute mean of covariate in pre-treatment period
    rd_balance.loc[i, "mean"] = df_pre[covar].mean()

    # Implement rdrobust
    res = rdrobust(
        y        = df_pre[covar].values,
        x        = df_pre['norm'].values,
        scalepar = -1
    )
    print(f"RD estimate for variable {covar} is: {res.coef.loc['Conventional', 'Coeff']:.6f}")

    # Save key results: use robust bias-corrected CI
    rd_balance.loc[i, "RDest"] = res.coef.loc["Conventional", "Coeff"]
    rd_balance.loc[i, "LB"]    = res.ci.loc["Robust", "CI Lower"]
    rd_balance.loc[i, "UB"]    = res.ci.loc["Robust", "CI Upper"]

# ---- Tests of Covariate Balance
rd_balance

# ---- A Donut Regression Discontinuity
# Run rdrobust omitting observations within 2 points of the cut-off
rdrobust_results = rdrobust(
    y        = df[(df['year'] > 2004) & (df['norm'].abs() > 2)]['average_score'].values,
    x        = df[(df['year'] > 2004) & (df['norm'].abs() > 2)]['norm'].values,
    scalepar = -1
)
print(rdrobust_results)

# ---- A Donut Regression Discontinuity
# Generate variables to hold results
results_donut = pd.DataFrame({
    "radius": range(0, 7),
    "RDest":  np.nan,
    "RD_LB":  np.nan,
    "RD_UB":  np.nan
})

for i, r in enumerate(results_donut["radius"]):
    # Run donut RD
    res = rdrobust(
        y        = df[(df['year'] > 2004) & (df['norm'].abs() > r)]['average_score'].values,
        x        = df[(df['year'] > 2004) & (df['norm'].abs() > r)]['norm'].values,
        scalepar = -1
    )
    # Save output
    results_donut.loc[i, "RDest"] = res.coef.loc["Conventional", "Coeff"]
    results_donut.loc[i, "RD_LB"] = res.ci.loc["Robust", "CI Lower"]
    results_donut.loc[i, "RD_UB"] = res.ci.loc["Robust", "CI Upper"]

# Plot results
plt.figure(figsize=(10, 6))
plt.errorbar(
    results_donut["radius"], results_donut["RDest"],
    yerr=[
        results_donut["RDest"] - results_donut["RD_LB"],
        results_donut["RD_UB"] - results_donut["RDest"]
    ],
    fmt='o', capsize=5, label="Point Estimate"
)
plt.axhline(0, color='red', linestyle='--', label="No Effect Line")
plt.xlabel("Radius of donut hole")
plt.ylabel("Estimated Test Score Effect")
plt.legend(loc="best")
plt.tight_layout()
plt.show()
