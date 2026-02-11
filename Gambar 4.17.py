# # =========================================================
# # SIMULASI SMS (ETCHED/MMF CORE TERBUKA) - SWEEP n_external
# #
# # Tambahan sesuai permintaan:
# # - Hitung R^2 (koefisien determinasi) dari fit linear lambda_peak vs n_external
# #
# # Output utama:
# # 1) Plot spektrum untuk semua n_external + (opsional) eksperimen 0_cl.csv
# # 2) Tabel tracking peak (lambda_peak) vs n_external
# # 3) Sensitivitas (nm/RIU) + R^2
# # =========================================================

# import os
# import numpy as np
# import pandas as pd
# import matplotlib.pyplot as plt

# from scipy.special import jv, kn, jn_zeros
# from scipy.optimize import root_scalar
# from scipy.integrate import simpson
# from scipy.ndimage import gaussian_filter1d


# # =========================================================
# # 0) PATH FOLDER
# # =========================================================
# BASE_DIR = os.path.dirname(os.path.abspath(__file__))


# # =========================================================
# # 1) SETTING PLOT
# # =========================================================
# plt.style.use("seaborn-v0_8-whitegrid")
# plt.rcParams["font.family"] = "serif"
# plt.rcParams["figure.dpi"] = 150


# # =========================================================
# # 2) PARAMETER FISIK (FIX)
# # =========================================================
# N_CORE = 1.4446

# CORE_DIAM_UM = 104.7
# A_CORE = (CORE_DIAM_UM * 1e-6) / 2.0

# SMF_W_IN  = 4.1e-6
# SMF_W_OUT = 4.1e-6

# NUM_MODES = 15

# # Panjang MMF fixed
# L_MM = 13.00
# L_M  = L_MM * 1e-3

# # =========================================================
# # 3) GRID PANJANG GELOMBANG
# # =========================================================
# WL_MIN, WL_MAX = 1500.0, 1600.0
# WL_NM = np.arange(WL_MIN, WL_MAX + 0.1, 0.1)
# WAVELENGTHS_M = WL_NM * 1e-9

# SMOOTH_SIGMA_PLOT = 0.6


# # =========================================================
# # 4) DEFINISI n_external untuk tiap kondisi sampel
# # =========================================================
# SAMPLE_RI = {
#     0.00: 1.3330,
#     0.01: 1.3335,
#     0.02: 1.3340,
#     0.03: 1.3345,
#     0.04: 1.3350,
#     0.05: 1.3350,
#     0.06: 1.3353,
#     0.07: 1.3355,
#     0.08: 1.3357,
#     0.09: 1.3358,
#     0.10: 1.3360,
# }

# # =========================================================
# # 5) MODE LP0m STEP-INDEX (rod in external medium)
# # =========================================================
# def persamaan_karakteristik_lp0m(U, V):
#     if U <= 1e-12 or U >= V:
#         return np.inf

#     W = np.sqrt(V**2 - U**2)
#     J0 = jv(0, U)
#     K0 = kn(0, W)

#     if np.abs(J0) < 1e-12 or np.abs(K0) < 1e-300:
#         return np.inf

#     return (U * jv(1, U) / J0) + (W * kn(1, W) / K0)


# def hitung_mode_etched_mmf(n_core, n_ext, a, lambda_val, jumlah_mode):
#     k0 = 2 * np.pi / lambda_val

#     if n_core <= n_ext:
#         r_vec = np.linspace(0, a * 8.0, 2000)
#         return np.array([]), np.array([]), r_vec

#     V = k0 * a * np.sqrt(n_core**2 - n_ext**2)

#     betas = []
#     profiles = []
#     r_vec = np.linspace(0, a * 2.0, 600)

#     zJ0 = jn_zeros(0, jumlah_mode + 12)
#     intervals = [(1e-8, float(zJ0[0] - 1e-8))]
#     for i in range(1, len(zJ0)):
#         intervals.append((float(zJ0[i-1] + 1e-8), float(zJ0[i] - 1e-8)))

#     for (lo, hi) in intervals:
#         if hi <= lo:
#             continue
#         if hi >= V:
#             break

#         try:
#             sol = root_scalar(
#                 persamaan_karakteristik_lp0m,
#                 args=(V,),
#                 bracket=[lo, hi],
#                 method="brentq",
#                 xtol=1e-12,
#                 rtol=1e-10,
#                 maxiter=200
#             )
#             if not sol.converged:
#                 continue

#             U = sol.root
#             W = np.sqrt(V**2 - U**2)
#             beta = np.sqrt((k0 * n_core)**2 - (U / a)**2)

#             F = np.zeros_like(r_vec)
#             core_mask = r_vec <= a
#             F[core_mask] = jv(0, U * r_vec[core_mask] / a)
#             F[~core_mask] = (jv(0, U) / kn(0, W)) * kn(0, W * r_vec[~core_mask] / a)

#             norm = np.sqrt(2 * np.pi * simpson(F**2 * r_vec, r_vec))
#             F = F / (norm + 1e-30)

#             betas.append(beta)
#             profiles.append(F)

#             if len(betas) >= jumlah_mode:
#                 break

#         except Exception:
#             continue

#     return np.array(betas), np.array(profiles), r_vec


# # =========================================================
# # 6) PROFIL SMF (Gaussian)
# # =========================================================
# def profil_gaussian_smf(r, w):
#     return (1 / (np.sqrt(np.pi) * w)) * np.exp(-0.5 * (r / w)**2)


# # =========================================================
# # 7) MODEL RE-COUPLING
# # =========================================================
# def titik_spektrum_recouple(L, betas, profiles, r_vec, w_in, w_out):
#     Es_in = profil_gaussian_smf(r_vec, w_in)
#     Es_out = profil_gaussian_smf(r_vec, w_out)

#     c = np.array(
#         [2 * np.pi * simpson(Es_in * F * r_vec, r_vec) for F in profiles],
#         dtype=float
#     )

#     phases = np.exp(1j * betas * L)
#     E_out_mmf = np.sum((c * phases)[:, None] * profiles, axis=0)

#     A = 2 * np.pi * simpson(Es_out * E_out_mmf * r_vec, r_vec)
#     P = np.abs(A)**2

#     return 10 * np.log10(P) if P > 1e-14 else -90.0


# def hitung_spektrum(L, wavelengths_m, n_core, n_ext, a, w_in, w_out, jumlah_mode, label):
#     print(f"[SIM] {label}")
#     out = []
#     for wl in wavelengths_m:
#         betas, profiles, r_vec = hitung_mode_etched_mmf(n_core, n_ext, a, wl, jumlah_mode)
#         if len(betas) == 0:
#             out.append(-90.0)
#         else:
#             out.append(titik_spektrum_recouple(L, betas, profiles, r_vec, w_in, w_out))
#     return np.array(out)


# # =========================================================
# # 8) NORMALISASI
# # =========================================================
# def normalisasi_ke_maksimum(y):
#     y = np.asarray(y, dtype=float)
#     return y - np.nanmax(y)


# # =========================================================
# # 9) LOAD CSV EKSPERIMEN: eksperimen.csv (opsional)
# # =========================================================
# def load_csv_eksperimen(path_csv):
#     df = pd.read_csv(path_csv)

#     num_cols = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
#     if len(num_cols) >= 2:
#         x = df[num_cols[0]].to_numpy()
#         y = df[num_cols[1]].to_numpy()
#     else:
#         x = pd.to_numeric(df.iloc[:, 0], errors="coerce").to_numpy()
#         y = pd.to_numeric(df.iloc[:, 1], errors="coerce").to_numpy()

#     mask = np.isfinite(x) & np.isfinite(y)
#     x = x[mask]
#     y = y[mask]

#     if np.nanmedian(x) < 1e-3:
#         x_nm = x * 1e9
#     else:
#         x_nm = x

#     m2 = (x_nm >= WL_MIN) & (x_nm <= WL_MAX)
#     return x_nm[m2], y[m2]


# # =========================================================
# # 10) TRACKING PEAK + FIT LINEAR + R^2
# # =========================================================
# def cari_lambda_peak(wl_nm, y_db_norm, mode="peak"):
#     if mode == "dip":
#         idx = int(np.nanargmin(y_db_norm))
#     else:
#         idx = int(np.nanargmax(y_db_norm))
#     return float(wl_nm[idx]), float(y_db_norm[idx])


# def hitung_r2(y_true, y_pred):
#     """R^2 = 1 - SS_res/SS_tot"""
#     y_true = np.asarray(y_true, dtype=float)
#     y_pred = np.asarray(y_pred, dtype=float)
#     ss_res = np.sum((y_true - y_pred)**2)
#     ss_tot = np.sum((y_true - np.mean(y_true))**2)
#     return 1.0 - (ss_res / (ss_tot + 1e-30))


# # =========================================================
# # 11) SIMULASI UNTUK SEMUA n_external
# # =========================================================
# sim_by_ri = {}
# peak_table = []

# keys_sorted = sorted(SAMPLE_RI.keys())

# for k in keys_sorted:
#     n_ext = SAMPLE_RI[k]

#     label = (
#         f"D={CORE_DIAM_UM:.0f} µm | L={L_MM:.2f} mm | "
#         f"n_ext={n_ext:.4f} | modes={NUM_MODES}"
#     )

#     y = hitung_spektrum(
#         L_M, WAVELENGTHS_M, N_CORE, n_ext, A_CORE,
#         SMF_W_IN, SMF_W_OUT, NUM_MODES, label
#     )

#     y_smooth = gaussian_filter1d(y, sigma=SMOOTH_SIGMA_PLOT)
#     y_norm = normalisasi_ke_maksimum(y_smooth)

#     sim_by_ri[n_ext] = y_norm

#     lam_peak, y_peak = cari_lambda_peak(WL_NM, y_norm, mode="peak")
#     peak_table.append({
#         "k_label": k,
#         "n_external": n_ext,
#         "lambda_peak_nm": lam_peak,
#         "peak_value_norm_db": y_peak
#     })

# df_peak = pd.DataFrame(peak_table).sort_values("n_external").reset_index(drop=True)

# # fit linear: lambda_peak = a*n_external + b
# x = df_peak["n_external"].to_numpy()
# y = df_peak["lambda_peak_nm"].to_numpy()
# a, b = np.polyfit(x, y, 1)

# y_fit = a * x + b
# sens_nm_per_RIU = a
# r2 = hitung_r2(y, y_fit)

# df_peak["delta_lambda_nm"] = df_peak["lambda_peak_nm"] - df_peak["lambda_peak_nm"].iloc[0]
# df_peak["delta_n"] = df_peak["n_external"] - df_peak["n_external"].iloc[0]

# print("\n=== HASIL TRACKING PEAK (SIMULASI) ===")
# print(df_peak.to_string(index=False))

# print("\n=== HASIL FIT LINEAR lambda_peak vs n_external ===")
# print(f"lambda_peak ≈ ({a:.3f})*n_external + ({b:.3f})")
# print(f"Sensitivitas (nm/RIU) = {sens_nm_per_RIU:.3f} nm/RIU")
# print(f"R^2 (goodness of fit) = {r2:.6f}\n")


# # =========================================================
# # 12) LOAD EKSPERIMEN (opsional)
# # =========================================================
# exp_path = os.path.join(BASE_DIR, "eksperimen.csv")
# exp_wl, exp_y, exp_y_norm = (None, None, None)

# if os.path.exists(exp_path):
#     exp_wl, exp_y = load_csv_eksperimen(exp_path)
#     exp_y_smooth = gaussian_filter1d(exp_y, sigma=SMOOTH_SIGMA_PLOT)
#     exp_y_norm = normalisasi_ke_maksimum(exp_y_smooth)
# else:
#     print("[INFO] File eksperimen eksperimen.csv tidak ditemukan. Plot eksperimen dilewati.")


# # =========================================================
# # 13) PLOT 1: Spektrum Simulasi untuk semua n_external + eksperimen
# # =========================================================
# fig, ax = plt.subplots(figsize=(14, 6), constrained_layout=True)

# if exp_wl is not None:
#     ax.plot(exp_wl, exp_y_norm, linewidth=2.6, linestyle="-",
#             label="Eksperimen - ternormalisasi")

# for n_ext in sorted(sim_by_ri.keys()):
#     ax.plot(WL_NM, sim_by_ri[n_ext], linewidth=1.2, linestyle="--",
#             label=f"Sim n_ext={n_ext:.4f}")

# ax.set_title(f"Sweep n_external (L={L_MM:.2f} mm): Spektrum Simulasi vs Eksperimen")
# ax.set_xlabel("Panjang Gelombang (nm)")
# ax.set_ylabel("Transmisi Ternormalisasi (dB)")
# ax.set_xlim(WL_MIN, WL_MAX)
# ax.grid(True)
# ax.legend(fontsize=8, frameon=True, ncols=2)

# outname1 = f"SWEEP_next_L{L_MM:.2f}mm_spektrum.png"
# fig.savefig(outname1, dpi=400, bbox_inches="tight")
# plt.show()
# print(f"Plot disimpan: {outname1}")


# # =========================================================
# # 14) PLOT 2: Lambda_peak vs n_external + garis fit + tampilkan S dan R^2
# # =========================================================
# fig2, ax2 = plt.subplots(figsize=(8, 5), constrained_layout=True)

# ax2.plot(df_peak["n_external"], df_peak["lambda_peak_nm"], marker="o", linewidth=1.8,
#          label="Data tracking peak")

# x_fit_plot = np.linspace(df_peak["n_external"].min(), df_peak["n_external"].max(), 200)
# y_fit_plot = a * x_fit_plot + b
# ax2.plot(x_fit_plot, y_fit_plot, linestyle="--", linewidth=1.6,
#          label=f"Fit linear: S={sens_nm_per_RIU:.2f} nm/RIU | R²={r2:.4f}")

# ax2.set_title("Tracking Peak: λ_peak vs n_external")
# ax2.set_xlabel("n_external (RIU)")
# ax2.set_ylabel("λ_peak (nm)")
# ax2.grid(True)
# ax2.legend()

# outname2 = f"TRACK_peak_vs_next_L{L_MM:.2f}mm.png"
# fig2.savefig(outname2, dpi=400, bbox_inches="tight")
# plt.show()
# print(f"Plot disimpan: {outname2}")


# # =========================================================
# # 15) SIMPAN TABEL HASIL TRACKING PEAK
# # =========================================================
# csv_out = f"TRACKING_PEAK_L{L_MM:.2f}mm.csv"
# df_peak.to_csv(csv_out, index=False)
# print(f"Tabel tracking peak disimpan: {csv_out}")

# =========================================================
# SIMULASI SMS (ETCHED/MMF CORE TERBUKA) - SWEEP n_external
#
# Tambahan:
# - Hitung R^2 (koefisien determinasi) dari fit linear lambda_peak vs n_external
#
# Output utama:
# 1) Plot spektrum untuk semua n_external (SIMULASI SAJA)
# 2) Tabel tracking peak (lambda_peak) vs n_external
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
# 0) PATH FOLDER
# =========================================================
BASE_DIR = os.path.dirname(os.path.abspath(__file__))


# =========================================================
# 1) SETTING PLOT
# =========================================================
plt.style.use("seaborn-v0_8-whitegrid")
plt.rcParams["font.family"] = "serif"
plt.rcParams["figure.dpi"] = 150


# =========================================================
# 2) PARAMETER FISIK (FIX)
# =========================================================
N_CORE = 1.4446

CORE_DIAM_UM = 104.7
A_CORE = (CORE_DIAM_UM * 1e-6) / 2.0

SMF_W_IN  = 4.1e-6
SMF_W_OUT = 4.1e-6

NUM_MODES = 15

# Panjang MMF fixed
L_MM = 13.00
L_M  = L_MM * 1e-3


# =========================================================
# 3) GRID PANJANG GELOMBANG
# =========================================================
WL_MIN, WL_MAX = 1500.0, 1600.0
WL_NM = np.arange(WL_MIN, WL_MAX + 0.1, 0.1)
WAVELENGTHS_M = WL_NM * 1e-9

SMOOTH_SIGMA_PLOT = 0.6


# =========================================================
# 4) DEFINISI n_external untuk tiap kondisi sampel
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
# 5) MODE LP0m STEP-INDEX (rod in external medium)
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
        r_vec = np.linspace(0, a * 8.0, 2000)
        return np.array([]), np.array([]), r_vec

    V = k0 * a * np.sqrt(n_core**2 - n_ext**2)

    betas = []
    profiles = []
    r_vec = np.linspace(0, a * 2.0, 600)

    zJ0 = jn_zeros(0, jumlah_mode + 12)
    intervals = [(1e-8, float(zJ0[0] - 1e-8))]
    for i in range(1, len(zJ0)):
        intervals.append((float(zJ0[i-1] + 1e-8), float(zJ0[i] - 1e-8)))

    for (lo, hi) in intervals:
        if hi <= lo:
            continue
        if hi >= V:
            break

        try:
            sol = root_scalar(
                persamaan_karakteristik_lp0m,
                args=(V,),
                bracket=[lo, hi],
                method="brentq",
                xtol=1e-12,
                rtol=1e-10,
                maxiter=200
            )
            if not sol.converged:
                continue

            U = sol.root
            W = np.sqrt(V**2 - U**2)
            beta = np.sqrt((k0 * n_core)**2 - (U / a)**2)

            F = np.zeros_like(r_vec)
            core_mask = r_vec <= a
            F[core_mask] = jv(0, U * r_vec[core_mask] / a)
            F[~core_mask] = (jv(0, U) / kn(0, W)) * kn(0, W * r_vec[~core_mask] / a)

            norm = np.sqrt(2 * np.pi * simpson(F**2 * r_vec, r_vec))
            F = F / (norm + 1e-30)

            betas.append(beta)
            profiles.append(F)

            if len(betas) >= jumlah_mode:
                break

        except Exception:
            continue

    return np.array(betas), np.array(profiles), r_vec


# =========================================================
# 6) PROFIL SMF (Gaussian)
# =========================================================
def profil_gaussian_smf(r, w):
    return (1 / (np.sqrt(np.pi) * w)) * np.exp(-0.5 * (r / w)**2)


# =========================================================
# 7) MODEL RE-COUPLING
# =========================================================
def titik_spektrum_recouple(L, betas, profiles, r_vec, w_in, w_out):
    Es_in = profil_gaussian_smf(r_vec, w_in)
    Es_out = profil_gaussian_smf(r_vec, w_out)

    c = np.array(
        [2 * np.pi * simpson(Es_in * F * r_vec, r_vec) for F in profiles],
        dtype=float
    )

    phases = np.exp(1j * betas * L)
    E_out_mmf = np.sum((c * phases)[:, None] * profiles, axis=0)

    A = 2 * np.pi * simpson(Es_out * E_out_mmf * r_vec, r_vec)
    P = np.abs(A)**2

    return 10 * np.log10(P) if P > 1e-14 else -90.0


def hitung_spektrum(L, wavelengths_m, n_core, n_ext, a, w_in, w_out, jumlah_mode, label):
    print(f"[SIM] {label}")
    out = []
    for wl in wavelengths_m:
        betas, profiles, r_vec = hitung_mode_etched_mmf(n_core, n_ext, a, wl, jumlah_mode)
        if len(betas) == 0:
            out.append(-90.0)
        else:
            out.append(titik_spektrum_recouple(L, betas, profiles, r_vec, w_in, w_out))
    return np.array(out)


# =========================================================
# 8) NORMALISASI
# =========================================================
def normalisasi_ke_maksimum(y):
    y = np.asarray(y, dtype=float)
    return y - np.nanmax(y)


# =========================================================
# 9) TRACKING PEAK + FIT LINEAR + R^2
# =========================================================
def cari_lambda_peak(wl_nm, y_db_norm, mode="peak"):
    if mode == "dip":
        idx = int(np.nanargmin(y_db_norm))
    else:
        idx = int(np.nanargmax(y_db_norm))
    return float(wl_nm[idx]), float(y_db_norm[idx])


def hitung_r2(y_true, y_pred):
    """R^2 = 1 - SS_res/SS_tot"""
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    ss_res = np.sum((y_true - y_pred)**2)
    ss_tot = np.sum((y_true - np.mean(y_true))**2)
    return 1.0 - (ss_res / (ss_tot + 1e-30))


# =========================================================
# 10) SIMULASI UNTUK SEMUA n_external
# =========================================================
sim_by_ri = {}
peak_table = []

keys_sorted = sorted(SAMPLE_RI.keys())

for k in keys_sorted:
    n_ext = SAMPLE_RI[k]

    label = (
        f"D={CORE_DIAM_UM:.0f} µm | L={L_MM:.2f} mm | "
        f"n_ext={n_ext:.4f} | modes={NUM_MODES}"
    )

    y = hitung_spektrum(
        L_M, WAVELENGTHS_M, N_CORE, n_ext, A_CORE,
        SMF_W_IN, SMF_W_OUT, NUM_MODES, label
    )

    y_smooth = gaussian_filter1d(y, sigma=SMOOTH_SIGMA_PLOT)
    y_norm = normalisasi_ke_maksimum(y_smooth)

    sim_by_ri[n_ext] = y_norm

    lam_peak, y_peak = cari_lambda_peak(WL_NM, y_norm, mode="peak")
    peak_table.append({
        "k_label": k,
        "n_external": n_ext,
        "lambda_peak_nm": lam_peak,
        "peak_value_norm_db": y_peak
    })

df_peak = pd.DataFrame(peak_table).sort_values("n_external").reset_index(drop=True)

# fit linear: lambda_peak = a*n_external + b
x = df_peak["n_external"].to_numpy()
y = df_peak["lambda_peak_nm"].to_numpy()
a, b = np.polyfit(x, y, 1)

y_fit = a * x + b
sens_nm_per_RIU = a
r2 = hitung_r2(y, y_fit)

df_peak["delta_lambda_nm"] = df_peak["lambda_peak_nm"] - df_peak["lambda_peak_nm"].iloc[0]
df_peak["delta_n"] = df_peak["n_external"] - df_peak["n_external"].iloc[0]

print("\n=== HASIL TRACKING PEAK (SIMULASI) ===")
print(df_peak.to_string(index=False))

print("\n=== HASIL FIT LINEAR lambda_peak vs n_external ===")
print(f"lambda_peak ≈ ({a:.3f})*n_external + ({b:.3f})")
print(f"Sensitivitas (nm/RIU) = {sens_nm_per_RIU:.3f} nm/RIU")
print(f"R^2 (goodness of fit) = {r2:.6f}\n")


# =========================================================
# 11) PLOT 1: Spektrum Simulasi untuk semua n_external (TANPA EKSPERIMEN)
# =========================================================
fig, ax = plt.subplots(figsize=(14, 6), constrained_layout=True)

for n_ext in sorted(sim_by_ri.keys()):
    ax.plot(WL_NM, sim_by_ri[n_ext], linewidth=1.2, linestyle="--",
            label=f"Sim n_ext={n_ext:.4f}")

ax.set_title(f"Sweep n_external (SIMULASI) | L={L_MM:.2f} mm")
ax.set_xlabel("Panjang Gelombang (nm)")
ax.set_ylabel("Transmisi Ternormalisasi (dB)")
ax.set_xlim(WL_MIN, WL_MAX)
ax.grid(True)
ax.legend(fontsize=8, frameon=True, ncols=2)

outname1 = f"SWEEP_next_L{L_MM:.2f}mm_spektrum_SIMONLY.png"
fig.savefig(outname1, dpi=400, bbox_inches="tight")
plt.show()
print(f"Plot disimpan: {outname1}")


# =========================================================
# 12) PLOT 2: Lambda_peak vs n_external + garis fit + tampilkan S dan R^2
# =========================================================
fig2, ax2 = plt.subplots(figsize=(8, 5), constrained_layout=True)

ax2.plot(df_peak["n_external"], df_peak["lambda_peak_nm"], marker="o", linewidth=1.8,
         label="Data tracking peak")

x_fit_plot = np.linspace(df_peak["n_external"].min(), df_peak["n_external"].max(), 200)
y_fit_plot = a * x_fit_plot + b
ax2.plot(x_fit_plot, y_fit_plot, linestyle="--", linewidth=1.6,
         label=f"Fit linear: S={sens_nm_per_RIU:.2f} nm/RIU | R²={r2:.4f}")

ax2.set_title("Tracking Peak: λ_peak vs n_external (SIMULASI)")
ax2.set_xlabel("n_external (RIU)")
ax2.set_ylabel("λ_peak (nm)")
ax2.grid(True)
ax2.legend()

outname2 = f"TRACK_peak_vs_next_L{L_MM:.2f}mm_SIMONLY.png"
fig2.savefig(outname2, dpi=400, bbox_inches="tight")
plt.show()
print(f"Plot disimpan: {outname2}")


# =========================================================
# 13) SIMPAN TABEL HASIL TRACKING PEAK
# =========================================================
csv_out = f"TRACKING_PEAK_L{L_MM:.2f}mm_SIMONLY.csv"
df_peak.to_csv(csv_out, index=False)
print(f"Tabel tracking peak disimpan: {csv_out}")
