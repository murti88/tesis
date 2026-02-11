# =========================================================
# SIMULASI SMS (ETCHED/MMF CORE TERBUKA) - SWEEP n_external
# TANPA LOAD & PLOT DATA EKSPERIMEN
#
# Output:
# 1) Plot spektrum simulasi (semua n_external)
# 2) Tabel tracking lambda_peak vs n_external
# 3) Sensitivitas (nm/RIU) + R^2
# =========================================================

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.special import jv, kn, jn_zeros
from scipy.optimize import root_scalar
from scipy.integrate import simpson
from scipy.ndimage import gaussian_filter1d


# =========================================================
# 0) PATH
# =========================================================
BASE_DIR = os.path.dirname(os.path.abspath(__file__))


# =========================================================
# 1) SETTING PLOT
# =========================================================
plt.style.use("seaborn-v0_8-whitegrid")
plt.rcParams["font.family"] = "serif"
plt.rcParams["figure.dpi"] = 150


# =========================================================
# 2) PARAMETER FISIK
# =========================================================
N_CORE = 1.4440

CORE_DIAM_UM = 124.5
A_CORE = (CORE_DIAM_UM * 1e-6) / 2.0

SMF_W_IN  = 4.1e-6
SMF_W_OUT = 4.1e-6

NUM_MODES = 15

L_MM = 10.00
L_M  = L_MM * 1e-3


# =========================================================
# 3) GRID PANJANG GELOMBANG
# =========================================================
WL_MIN, WL_MAX = 1500.0, 1600.0
WL_NM = np.arange(WL_MIN, WL_MAX + 0.1, 0.1)
WAVELENGTHS_M = WL_NM * 1e-9

SMOOTH_SIGMA_PLOT = 0.6


# =========================================================
# 4) VARIASI n_external
# =========================================================
SAMPLE_RI = {
    0.00: 1.3330,
    0.01: 1.3335,
    0.02: 1.3340,
    0.03: 1.3345,
    0.04: 1.3350,
    0.05: 1.3350,
    0.06: 1.3353,
    0.07: 1.3355,
    0.08: 1.3357,
    0.09: 1.3358,
    0.10: 1.3360,
}


# =========================================================
# 5) MODE LP0m STEP-INDEX
# =========================================================
def persamaan_karakteristik_lp0m(U, V):
    if U <= 1e-12 or U >= V:
        return np.inf
    W = np.sqrt(V**2 - U**2)
    J0 = jv(0, U)
    K0 = kn(0, W)
    if np.abs(J0) < 1e-12 or np.abs(K0) < 1e-300:
        return np.inf
    return (U * jv(1, U) / J0) + (W * kn(1, W) / K0)


def hitung_mode_etched_mmf(n_core, n_ext, a, lambda_val, jumlah_mode):
    k0 = 2 * np.pi / lambda_val
    if n_core <= n_ext:
        return np.array([]), np.array([]), np.linspace(0, a * 2, 600)

    V = k0 * a * np.sqrt(n_core**2 - n_ext**2)

    betas, profiles = [], []
    r_vec = np.linspace(0, a * 2.0, 600)

    zJ0 = jn_zeros(0, jumlah_mode + 12)
    intervals = [(1e-8, zJ0[0] - 1e-8)]
    for i in range(1, len(zJ0)):
        intervals.append((zJ0[i-1] + 1e-8, zJ0[i] - 1e-8))

    for lo, hi in intervals:
        if hi >= V:
            break
        try:
            sol = root_scalar(
                persamaan_karakteristik_lp0m,
                args=(V,),
                bracket=[lo, hi],
                method="brentq"
            )
            if not sol.converged:
                continue

            U = sol.root
            W = np.sqrt(V**2 - U**2)
            beta = np.sqrt((k0 * n_core)**2 - (U / a)**2)

            F = np.zeros_like(r_vec)
            core = r_vec <= a
            F[core] = jv(0, U * r_vec[core] / a)
            F[~core] = (jv(0, U) / kn(0, W)) * kn(0, W * r_vec[~core] / a)

            norm = np.sqrt(2 * np.pi * simpson(F**2 * r_vec, r_vec))
            F /= (norm + 1e-30)

            betas.append(beta)
            profiles.append(F)

            if len(betas) >= jumlah_mode:
                break
        except Exception:
            continue

    return np.array(betas), np.array(profiles), r_vec


# =========================================================
# 6) PROFIL SMF
# =========================================================
def profil_gaussian_smf(r, w):
    return (1 / (np.sqrt(np.pi) * w)) * np.exp(-0.5 * (r / w)**2)


# =========================================================
# 7) MODEL RE-COUPLING
# =========================================================
def titik_spektrum_recouple(L, betas, profiles, r_vec, w_in, w_out):
    Es_in = profil_gaussian_smf(r_vec, w_in)
    Es_out = profil_gaussian_smf(r_vec, w_out)

    c = np.array([2 * np.pi * simpson(Es_in * F * r_vec, r_vec) for F in profiles])
    E_out = np.sum((c * np.exp(1j * betas * L))[:, None] * profiles, axis=0)

    A = 2 * np.pi * simpson(Es_out * E_out * r_vec, r_vec)
    P = np.abs(A)**2
    return 10 * np.log10(P) if P > 1e-14 else -90.0


def hitung_spektrum(L, wavelengths_m, n_core, n_ext, a, w_in, w_out, jumlah_mode):
    out = []
    for wl in wavelengths_m:
        betas, profiles, r_vec = hitung_mode_etched_mmf(
            n_core, n_ext, a, wl, jumlah_mode
        )
        out.append(
            titik_spektrum_recouple(L, betas, profiles, r_vec, w_in, w_out)
            if len(betas) > 0 else -90.0
        )
    return np.array(out)


# =========================================================
# 8) UTILITAS
# =========================================================
def normalisasi_ke_maksimum(y):
    return y - np.nanmax(y)


def cari_lambda_peak(wl_nm, y_norm):
    idx = int(np.nanargmax(y_norm))
    return wl_nm[idx], y_norm[idx]


def hitung_r2(y_true, y_pred):
    ss_res = np.sum((y_true - y_pred)**2)
    ss_tot = np.sum((y_true - np.mean(y_true))**2)
    return 1.0 - ss_res / (ss_tot + 1e-30)


# =========================================================
# 9) SIMULASI & TRACKING PEAK
# =========================================================
sim_by_ri = {}
peak_table = []

for k in sorted(SAMPLE_RI.keys()):
    n_ext = SAMPLE_RI[k]
    y = hitung_spektrum(
        L_M, WAVELENGTHS_M, N_CORE, n_ext,
        A_CORE, SMF_W_IN, SMF_W_OUT, NUM_MODES
    )
    y_norm = normalisasi_ke_maksimum(gaussian_filter1d(y, SMOOTH_SIGMA_PLOT))
    sim_by_ri[n_ext] = y_norm

    lam, val = cari_lambda_peak(WL_NM, y_norm)
    peak_table.append({
        "n_external": n_ext,
        "lambda_peak_nm": lam,
        "peak_norm_db": val
    })

df_peak = pd.DataFrame(peak_table)

# =========================================================
# 10) FIT LINEAR & R^2
# =========================================================
x = df_peak["n_external"].to_numpy()
y = df_peak["lambda_peak_nm"].to_numpy()

a, b = np.polyfit(x, y, 1)
y_fit = a * x + b

sens = a
r2 = hitung_r2(y, y_fit)

print("\n=== HASIL TRACKING PEAK (SIMULASI) ===")
print(df_peak.to_string(index=False))

print("\n=== FIT LINEAR ===")
print(f"Sensitivitas = {sens:.3f} nm/RIU")
print(f"R^2          = {r2:.6f}")


# =========================================================
# 11) PLOT SPEKTRUM SIMULASI
# =========================================================
plt.figure(figsize=(14, 6))
for n_ext in sorted(sim_by_ri.keys()):
    plt.plot(WL_NM, sim_by_ri[n_ext], label=f"n_ext={n_ext:.4f}")

plt.xlabel("Panjang Gelombang (nm)")
plt.ylabel("Transmisi Ternormalisasi (dB)")
plt.title(f"Sweep n_external – Simulasi SMS (L={L_MM:.2f} mm)")
plt.xlim(WL_MIN, WL_MAX)
plt.legend(fontsize=8, ncols=2)
plt.grid(True)

plt.savefig(f"SIM_SWEEP_next_L{L_MM:.2f}mm.png", dpi=400, bbox_inches="tight")
plt.show()

# =========================================================
# 11b) PLOT PERGESERAN PEAK PANJANG GELOMBANG
# =========================================================
fig2, ax2 = plt.subplots(figsize=(8, 5), constrained_layout=True)

# Data hasil tracking
ax2.plot(
    df_peak["n_external"],
    df_peak["lambda_peak_nm"],
    marker="o",
    linestyle="-",
    linewidth=1.8,
    label="λ_peak (hasil simulasi)"
)

# Garis fit linear
x_fit_plot = np.linspace(
    df_peak["n_external"].min(),
    df_peak["n_external"].max(),
    200
)
y_fit_plot = a * x_fit_plot + b

ax2.plot(
    x_fit_plot,
    y_fit_plot,
    linestyle="--",
    linewidth=1.6,
    label=f"Fit linear\nS = {sens:.2f} nm/RIU\nR² = {r2:.4f}"
)

ax2.set_title("Pergeseran Puncak Panjang Gelombang (λ_peak)")
ax2.set_xlabel("n_external (RIU)")
ax2.set_ylabel("λ_peak (nm)")
ax2.grid(True)
ax2.legend()

outname_peakshift = f"SHIFT_lambda_peak_vs_next_L{L_MM:.2f}mm.png"
fig2.savefig(outname_peakshift, dpi=400, bbox_inches="tight")
plt.show()

print(f"Plot pergeseran λ_peak disimpan: {outname_peakshift}")

# =========================================================
# 12) SIMPAN CSV
# =========================================================
df_peak.to_csv(f"TRACKING_PEAK_L{L_MM:.2f}mm.csv", index=False)
