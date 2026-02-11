# # =========================================================
# # MODEL SMS - CLADDING MMF DIKUPAS + SWEEP DIAMETER CORE
# #
# # Target revisi:
# # - diameter MMF 105 +1/-3 µm ---> 102–106 µm (datasheet toleransi)
# # - indeks bias :
# #   1) glass rod mmf 1.444 @1550 (datasheet)
# #   2) core mmf step-index 1.4446 (Freier et al., 2025)
# # - wavelength 1450 - 1650 nm
# # - n_ext (sample) = 1.3330 (air)
# # - bandingkan dengan eksperimen: "eksperimen.csv" (step unclad) / "0_cl.csv" (coreless)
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
# # 0) PATH FOLDER (folder tempat script berada)
# # =========================================================
# BASE_DIR = os.path.dirname(os.path.abspath(__file__))

# # =========================================================
# # 1) SETTING PLOT
# # =========================================================
# plt.style.use("seaborn-v0_8-whitegrid")
# plt.rcParams["font.family"] = "serif"
# plt.rcParams["figure.dpi"] = 150

# # =========================================================
# # 2) PARAMETER FISIK: ETCHED-MMF CORE (step-index)
# # =========================================================
# N_CORE = 1.4446
# N_EXT  = 1.3330

# # >>> SWEEP DIAMETER CORE (µm) <<<
# # contoh diskrit toleransi datasheet 102–106 µm
# CORE_DIAM_LIST_UM = np.array([104.7, 105.0, 106.0], dtype=float)

# # SMF input/output (tetap)
# SMF_W_IN  = 4.1e-6
# SMF_W_OUT = 4.1e-6

# NUM_MODES = 15

# # =========================================================
# # 2b) PANJANG MMF yang disimulasikan (mm)
# # =========================================================
# L_LIST_MM = np.array([13.00], dtype=float)
# L_LIST_M  = L_LIST_MM * 1e-3

# # =========================================================
# # 3) GRID PANJANG GELOMBANG
# # =========================================================
# WL_MIN, WL_MAX = 1480.0, 1620.0
# WL_NM = np.arange(WL_MIN, WL_MAX + 0.1, 0.1)
# WAVELENGTHS_M = WL_NM * 1e-9

# # smoothing hanya untuk tampilan plot (0 = raw)
# SMOOTH_SIGMA_PLOT = 0.6

# # =========================================================
# # 4) MODE LP0m STEP-INDEX (rod in external medium)
# #    U*J1(U)/J0(U) + W*K1(W)/K0(W) = 0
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

#     # jika tidak ada kontras indeks, tidak ada guided mode ideal
#     if n_core <= n_ext:
#         r_vec = np.linspace(0, a * 8.0, 2000)
#         return np.array([]), np.array([]), r_vec

#     V = k0 * a * np.sqrt(n_core**2 - n_ext**2)

#     betas = []
#     profiles = []
#     r_vec = np.linspace(0, a * 2.0, 600)

#     # bracketing akar pakai zeros J0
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

#             # profil medan
#             F = np.zeros_like(r_vec)
#             core_mask = r_vec <= a
#             F[core_mask] = jv(0, U * r_vec[core_mask] / a)
#             F[~core_mask] = (jv(0, U) / kn(0, W)) * kn(0, W * r_vec[~core_mask] / a)

#             # normalisasi daya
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
# # 5) PROFIL SMF (Gaussian radial)
# # =========================================================
# def profil_gaussian_smf(r, w):
#     return (1 / (np.sqrt(np.pi) * w)) * np.exp(-0.5 * (r / w)**2)

# # =========================================================
# # 6) MODEL RE-COUPLING (MPA-style)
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
# # 7) NORMALISASI
# # =========================================================
# def normalisasi_ke_maksimum(y):
#     y = np.asarray(y, dtype=float)
#     return y - np.nanmax(y)

# # =========================================================
# # 8) LOAD CSV EKSPERIMEN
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
# # 9) SIMULASI (SWEEP DIAMETER x LENGTH)
# # =========================================================
# sim_all = {}  # sim_all[D_um][L_mm] = spectrum

# for D_um in CORE_DIAM_LIST_UM:
#     a_core = (D_um * 1e-6) / 2.0  # radius (m)
#     sim_all[D_um] = {}

#     for L_mm, L_m in zip(L_LIST_MM, L_LIST_M):
#         label = (
#             f"SIM Etched-MMF (D={D_um:.1f} µm, L={L_mm:.2f} mm, "
#             f"n_ext={N_EXT:.4f}, n_core={N_CORE:.4f}, modes={NUM_MODES})"
#         )
#         y = hitung_spektrum(
#             L_m, WAVELENGTHS_M, N_CORE, N_EXT, a_core,
#             SMF_W_IN, SMF_W_OUT, NUM_MODES, label
#         )
#         y_smooth = gaussian_filter1d(y, sigma=SMOOTH_SIGMA_PLOT)
#         sim_all[D_um][L_mm] = y_smooth

# # =========================================================
# # 10) LOAD EKSPERIMEN
# # =========================================================
# exp_path = os.path.join(BASE_DIR, "eksperimen.csv")  # ganti ke "0_cl.csv" bila mau coreless
# if not os.path.exists(exp_path):
#     raise FileNotFoundError(f"File eksperimen tidak ditemukan: {exp_path}")

# exp_wl, exp_y = load_csv_eksperimen(exp_path)
# exp_y_smooth = gaussian_filter1d(exp_y, sigma=SMOOTH_SIGMA_PLOT)

# # =========================================================
# # 11) PLOT: SIM vs EKSPERIMEN
# #    - warna = diameter
# #    - linestyle = panjang (supaya legend tidak meledak)
# # =========================================================
# fig, ax = plt.subplots(figsize=(14, 6), constrained_layout=True)

# # eksperimen (solid tebal)
# ax.plot(
#     exp_wl,
#     normalisasi_ke_maksimum(exp_y_smooth),
#     linewidth=2.6,
#     linestyle="-",
#     label="Eksperimen SMS Step Indeks tanpa Cladding"
# )

# # buat mapping linestyle utk L (cycle sederhana)
# ls_cycle = ["--", "-.", ":", (0, (5, 2))]
# ls_map = {L_mm: ls_cycle[i % len(ls_cycle)] for i, L_mm in enumerate(L_LIST_MM)}

# # plot simulasi
# for D_um in CORE_DIAM_LIST_UM:
#     for L_mm in L_LIST_MM:
#         ax.plot(
#             WL_NM,
#             normalisasi_ke_maksimum(sim_all[D_um][L_mm]),
#             linewidth=1.2,
#             linestyle=ls_map[L_mm],
#             label=f"Sim D={D_um:.2f} µm, L={L_mm:.2f} mm"
#         )

# ax.set_title(
#     "Simulasi Variasi Panjang (n_ext=1.3330) vs Eksperimen SMS Step Unclad"
# )
# ax.set_xlabel("Panjang Gelombang (nm)")
# ax.set_ylabel("Transmisi Ternormalisasi (dB)", labelpad=12)
# ax.set_xlim(WL_MIN, WL_MAX)
# ax.grid(True)

# # legend: karena banyak kurva, pakai fontsize kecil dan kolom banyak
# ax.legend(fontsize=7.5, frameon=True, ncols=3)

# outname = (
#     f"VALIDASI_SIM_vs_EKS_sweepD_{int(CORE_DIAM_LIST_UM.min())}to{int(CORE_DIAM_LIST_UM.max())}um_"
#     f"sweepL_{len(L_LIST_MM)}_next{N_EXT:.4f}_wl{int(WL_MIN)}to{int(WL_MAX)}.png"
# )
# fig.savefig(outname, dpi=400, bbox_inches="tight")
# plt.show()

# print(f"Plot disimpan: {outname}")

# =========================================================
# MODEL SMS - STEP UNCLAD (CLADDING MMF DIKUPAS)
# FIXED PARAMETER:
# - L_koreksi = 13 mm
# - D_koreksi = 104.7 µm
#
# Dibandingkan dengan eksperimen:
# - 0 M    -> eksperimen.csv (n_ext = 1.3330)
# - 0.05 M -> 0.05step.csv   (n_ext = 1.3350)
# - 0.1  M -> 0.1step.csv    (n_ext = 1.3360)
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
# 2) PARAMETER FIXED
# =========================================================
N_CORE = 1.4446

D_CORE_UM = 104.7
A_CORE = (D_CORE_UM * 1e-6) / 2.0

L_MM = 13.0
L_M  = L_MM * 1e-3

SMF_W_IN  = 4.1e-6
SMF_W_OUT = 4.1e-6
NUM_MODES = 15

# Rentang WL
WL_MIN, WL_MAX = 1450.0, 1650.0
WL_NM = np.arange(WL_MIN, WL_MAX + 0.1, 0.1)
WAVELENGTHS_M = WL_NM * 1e-9

SMOOTH_SIGMA_PLOT = 0.6

# =========================================================
# 3) EKSPERIMEN & n_ext
# =========================================================
EXP_FILES_STEP = {
    "0 M":    "eksperimen.csv",
    "0.05 M": "0.05step.csv",
    "0.1 M":  "0.1step.csv",
}

N_EXT_MAP = {
    "0 M":    1.3330,
    "0.05 M": 1.3350,
    "0.1 M":  1.3360,
}

COLORS = {
    "0 M":    "black",
    "0.05 M": "tab:blue",
    "0.1 M":  "tab:red",
}

LS_SIM = {
    "0 M":    ":",
    "0.05 M": "--",
    "0.1 M":  "-.",
}

# =========================================================
# 4) MODE LP0m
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
# 5) PROFIL SMF
# =========================================================
def profil_gaussian_smf(r, w):
    return (1 / (np.sqrt(np.pi) * w)) * np.exp(-0.5 * (r / w)**2)

# =========================================================
# 6) MODEL RE-COUPLING
# =========================================================
def titik_spektrum_recouple(L, betas, profiles, r_vec, w_in, w_out):
    Es_in = profil_gaussian_smf(r_vec, w_in)
    Es_out = profil_gaussian_smf(r_vec, w_out)

    c = np.array([2 * np.pi * simpson(Es_in * F * r_vec, r_vec) for F in profiles], dtype=float)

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
# 7) NORMALISASI
# =========================================================
def normalisasi_ke_maksimum(y):
    y = np.asarray(y, dtype=float)
    return y - np.nanmax(y)

# =========================================================
# 8) LOAD CSV EKSPERIMEN (robust: buang baris unit)
# =========================================================
def load_csv_eksperimen(path_csv):
    df = pd.read_csv(path_csv)
    df = df.apply(pd.to_numeric, errors="coerce")  # buang baris "nm,dBm" / "nm,M"

    x = df.iloc[:, 0].to_numpy(dtype=float)
    y = df.iloc[:, 1].to_numpy(dtype=float)

    mask = np.isfinite(x) & np.isfinite(y)
    x = x[mask]
    y = y[mask]

    if x.size == 0:
        raise ValueError(f"Tidak ada data numerik valid di file: {path_csv}")

    if np.nanmedian(x) < 1e-3:
        x_nm = x * 1e9
    else:
        x_nm = x

    m2 = (x_nm >= WL_MIN) & (x_nm <= WL_MAX)
    return x_nm[m2], y[m2]

# =========================================================
# 9) SIMULASI per konsentrasi (n_ext berbeda)
# =========================================================
sim_all = {}

for conc_label, n_ext in N_EXT_MAP.items():
    label = (
        f"SIM Step-Unclad (conc={conc_label}, D={D_CORE_UM:.1f} µm, L={L_MM:.2f} mm, "
        f"n_ext={n_ext:.4f}, n_core={N_CORE:.4f}, modes={NUM_MODES})"
    )
    y = hitung_spektrum(
        L_M, WAVELENGTHS_M, N_CORE, n_ext, A_CORE,
        SMF_W_IN, SMF_W_OUT, NUM_MODES, label
    )
    sim_all[conc_label] = gaussian_filter1d(y, sigma=SMOOTH_SIGMA_PLOT)

# =========================================================
# 10) LOAD EKSPERIMEN + PLOT
# =========================================================
fig, ax = plt.subplots(figsize=(14, 6), constrained_layout=True)

for conc_label, fname in EXP_FILES_STEP.items():
    exp_path = os.path.join(BASE_DIR, fname)
    if not os.path.exists(exp_path):
        raise FileNotFoundError(f"File eksperimen tidak ditemukan: {exp_path}")

    exp_wl, exp_y = load_csv_eksperimen(exp_path)
    exp_y_smooth = gaussian_filter1d(exp_y, sigma=SMOOTH_SIGMA_PLOT)

    # Eksperimen (solid tebal)
    ax.plot(
        exp_wl,
        normalisasi_ke_maksimum(exp_y_smooth),
        linewidth=2.6,
        linestyle="-",
        color=COLORS[conc_label],
        label=f"Eksperimen {conc_label}"
    )

    # Simulasi (putus-putus)
    ax.plot(
        WL_NM,
        normalisasi_ke_maksimum(sim_all[conc_label]),
        linewidth=1.8,
        linestyle=LS_SIM[conc_label],
        color=COLORS[conc_label],
        label=f"Simulasi {conc_label} (n_ext={N_EXT_MAP[conc_label]:.4f})"
    )

ax.set_title("Simulasi vs Eksperimen SMS Step-Unclad (L=13 mm, D=104.7 µm)")
ax.set_xlabel("Panjang Gelombang (nm)")
ax.set_ylabel("Transmisi Ternormalisasi (dB)", labelpad=12)
ax.set_xlim(WL_MIN, WL_MAX)
ax.grid(True)
ax.legend(fontsize=9, frameon=True, ncols=2, loc="best")

outname = f"STEP_SIM_vs_EKS_L{L_MM:.0f}mm_D{D_CORE_UM:.1f}um_0_005_01.png"
fig.savefig(outname, dpi=400, bbox_inches="tight")
plt.show()

print(f"Plot disimpan: {outname}")
