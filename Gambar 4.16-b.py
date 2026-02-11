# # =========================================================
# # MODEL SMS - CORELESS
# #
# # Target revisi:
# # - diameter MMF 125 +1/-2 µm ---> rentang toleransi di 123-126 µm --> berdasarkan datasheet
# # - indeks bias :
# #   1) glass rod mmf 1.444 di panjang gelombang 1550 berdasarkan datasheet
# #   2) core mmf step indeks 1.4446 berdasarkan paper Freier, et.al, (2025)
# # - wavelength 1500 - 1600 nm
# # - n_ext (sample) = 1.3330 --> air (0M)
# # - bandingkan dengan data eksperimen: 
# # 1) "0_cl.csv" --> data SMS Coreless saat konsentrasi 0M
# # 2) "eksperimen.csv"--> data SMS step unclad saat konsentrasi 0M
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
# #    Core = silika (n_core), "cladding" = medium luar (n_ext)
# # =========================================================
# N_CORE = 1.4440       # indeks biar rod coreless 1.4440, core silika mmf step indeks= 1.4446
# N_EXT  = 1.3330       # sample air

# CORE_DIAM_UM = 124.5    # dalam mikro (124.5 untuk coreless, untuk MMF step indeks)
# A_CORE = (CORE_DIAM_UM * 1e-6) / 2.0   # radius (m)

# # SMF input/output (tetap)
# SMF_W_IN  = 4.1e-6
# SMF_W_OUT = 4.1e-6

# NUM_MODES = 15

# # =========================================================
# # 2b) PANJANG MMF yang disimulasikan
# # =========================================================
# L_LIST_MM = np.array([9.95, 10.00, 10.05])   # ganti kalau perlu (mm)
# L_LIST_M  = L_LIST_MM * 1e-3    # m

# # =========================================================
# # 3) GRID PANJANG GELOMBANG (sesuai permintaan)
# # =========================================================
# WL_MIN, WL_MAX = 1500.0, 1600.0
# WL_NM = np.arange(WL_MIN, WL_MAX + 0.1, 0.1)   # step 0.1 nm
# WAVELENGTHS_M = WL_NM * 1e-9

# # smoothing hanya untuk tampilan plot (0 = raw)
# SMOOTH_SIGMA_PLOT = 0.6

# # =========================================================
# # 4) MODE LP0m STEP-INDEX (rod in external medium)
# #    Persamaan karakteristik:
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
# # 8) LOAD CSV EKSPERIMEN: 0_cl.csv
# #    - auto-detect kolom numerik pertama = wavelength, kedua = power
# #    - auto unit: kalau median x < 1e-3 -> meter, else diasumsikan nm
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

#     # unit check
#     if np.nanmedian(x) < 1e-3:
#         x_nm = x * 1e9
#     else:
#         x_nm = x

#     m2 = (x_nm >= WL_MIN) & (x_nm <= WL_MAX)
#     return x_nm[m2], y[m2]

# # =========================================================
# # 9) SIMULASI
# # =========================================================
# sim_all = {}

# for L_mm, L_m in zip(L_LIST_MM, L_LIST_M):
#     label = (
#         f"SIM Etched-MMF (D={CORE_DIAM_UM:.0f} µm, L={L_mm:.2f} mm, "
#         f"n_ext={N_EXT:.4f}, n_core={N_CORE:.4f}, modes={NUM_MODES})"
#     )
#     y = hitung_spektrum(
#         L_m, WAVELENGTHS_M, N_CORE, N_EXT, A_CORE,
#         SMF_W_IN, SMF_W_OUT, NUM_MODES, label
#     )
#     y_smooth = gaussian_filter1d(y, sigma=SMOOTH_SIGMA_PLOT)
#     sim_all[L_mm] = y_smooth

# # =========================================================
# # 10) LOAD EKSPERIMEN
# # =========================================================
# exp_path = os.path.join(BASE_DIR, "0_cl.csv") #"0_cl.csv" -> u/ coreless; "eksperimen.csv" -> untuk step unclad
# if not os.path.exists(exp_path):
#     raise FileNotFoundError(f"File eksperimen tidak ditemukan: {exp_path}")

# exp_wl, exp_y = load_csv_eksperimen(exp_path)

# # (opsional) smoothing eksperimen untuk tampilan (samakan sigma)
# exp_y_smooth = gaussian_filter1d(exp_y, sigma=SMOOTH_SIGMA_PLOT)

# # =========================================================
# # 11) PLOT: SIM vs EKSPERIMEN
# # =========================================================
# fig, ax = plt.subplots(figsize=(14, 6), constrained_layout=True)

# # eksperimen (solid tebal)
# ax.plot(
#     exp_wl,
#     normalisasi_ke_maksimum(exp_y_smooth),
#     linewidth=2.4,
#     linestyle="-",
#     label="Eksperimen SMS Coreless"
# )

# # simulasi (putus-putus)
# for L_mm in L_LIST_MM:
#     ax.plot(
#         WL_NM,
#         normalisasi_ke_maksimum(sim_all[L_mm]),
#         linewidth=1.6,
#         linestyle="--",
#         label=f"Simulasi L={L_mm:.2f} mm"
#     )

# ax.set_title("Validasi: Simulasi Etched-MMF (D=124.5 µm, n_ext=1.3330) vs Eksperimen SMS Coreless")
# ax.set_xlabel("Panjang Gelombang (nm)")
# ax.set_ylabel("Transmisi Ternormalisasi (dB)", labelpad=12)
# ax.set_xlim(WL_MIN, WL_MAX)
# ax.grid(True)
# ax.legend(fontsize=9, frameon=True, ncols=2)

# outname = (
#     f"VALIDASI_SIM_vs_EKS_D{int(CORE_DIAM_UM)}um_"
#     f"L{len(L_LIST_MM)}_next{N_EXT:.4f}_wl{int(WL_MIN)}to{int(WL_MAX)}.png"
# )
# fig.savefig(outname, dpi=400, bbox_inches="tight")
# plt.show()

# print(f"Plot disimpan: {outname}")

# =========================================================
# MODEL SMS - CORELESS (SIM vs EKSPERIMEN)
# L tetap = 10 mm
# Diameter koreksi = 124.5 µm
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
# 1) PARAMETER GLOBAL
# =========================================================
N_CORE = 1.4440
CORE_DIAM_UM = 124.5
A_CORE = (CORE_DIAM_UM * 1e-6) / 2
L_MM = 10.0
L_M  = L_MM * 1e-3

SMF_W_IN = 4.1e-6
SMF_W_OUT = 4.1e-6
NUM_MODES = 15

WL_MIN, WL_MAX = 1500.0, 1600.0
WL_NM = np.arange(WL_MIN, WL_MAX + 0.1, 0.1)
WAVELENGTHS_M = WL_NM * 1e-9

SMOOTH_SIGMA_PLOT = 0.6

# =========================================================
# 2) DATA EKSPERIMEN & RI
# =========================================================
EXP_FILES = {
    "0 M":    "0_cl.csv",
    "0.05 M": "0.05cl.csv",
    "0.1 M":  "0.1cl.csv",
}

N_EXT_MAP = {
    "0 M":    1.3330,
    "0.05 M": 1.3350,
    "0.1 M":  1.3360,
}

COLORS = {
    "0 M": "black",
    "0.05 M": "tab:blue",
    "0.1 M": "tab:red",
}

# =========================================================
# 3) FUNGSI MODE LP0m
# =========================================================
def persamaan_karakteristik_lp0m(U, V):
    if U <= 1e-12 or U >= V:
        return np.inf
    W = np.sqrt(V**2 - U**2)
    return (U * jv(1, U) / jv(0, U)) + (W * kn(1, W) / kn(0, W))

def hitung_mode(n_core, n_ext, a, lambda_val, jumlah_mode):
    k0 = 2 * np.pi / lambda_val
    if n_core <= n_ext:
        return np.array([]), np.array([]), np.linspace(0, a*8, 2000)

    V = k0 * a * np.sqrt(n_core**2 - n_ext**2)
    r_vec = np.linspace(0, a*2, 600)

    betas, profiles = [], []
    zJ0 = jn_zeros(0, jumlah_mode + 10)

    intervals = [(1e-8, zJ0[0]-1e-8)]
    for i in range(1, len(zJ0)):
        intervals.append((zJ0[i-1]+1e-8, zJ0[i]-1e-8))

    for lo, hi in intervals:
        if hi >= V: break
        try:
            sol = root_scalar(persamaan_karakteristik_lp0m, args=(V,), bracket=[lo,hi])
            U = sol.root
            W = np.sqrt(V**2 - U**2)
            beta = np.sqrt((k0*n_core)**2 - (U/a)**2)

            F = np.zeros_like(r_vec)
            mask = r_vec <= a
            F[mask] = jv(0, U*r_vec[mask]/a)
            F[~mask] = (jv(0,U)/kn(0,W))*kn(0, W*r_vec[~mask]/a)

            norm = np.sqrt(2*np.pi*simpson(F**2*r_vec, r_vec))
            profiles.append(F/(norm+1e-30))
            betas.append(beta)

            if len(betas) >= jumlah_mode:
                break
        except:
            continue

    return np.array(betas), np.array(profiles), r_vec

# =========================================================
# 4) MODEL RECOUPLING
# =========================================================
def profil_gaussian(r,w):
    return (1/(np.sqrt(np.pi)*w))*np.exp(-0.5*(r/w)**2)

def spektrum(L, wavelengths_m, n_ext):
    out=[]
    for wl in wavelengths_m:
        betas, profiles, r = hitung_mode(N_CORE, n_ext, A_CORE, wl, NUM_MODES)
        if len(betas)==0:
            out.append(-90)
            continue
        Ein = profil_gaussian(r, SMF_W_IN)
        Eout = profil_gaussian(r, SMF_W_OUT)

        c = np.array([2*np.pi*simpson(Ein*F*r,r) for F in profiles])
        E = np.sum((c*np.exp(1j*betas*L))[:,None]*profiles,axis=0)
        A = 2*np.pi*simpson(Eout*E*r,r)
        P = np.abs(A)**2
        out.append(10*np.log10(P) if P>1e-14 else -90)
    return gaussian_filter1d(np.array(out), SMOOTH_SIGMA_PLOT)

def norm(y): return y - np.nanmax(y)

# =========================================================
# 5) LOAD EKSPERIMEN
# =========================================================
def load_exp(path):
    df = pd.read_csv(path)
    x,y = df.iloc[:,0].values, df.iloc[:,1].values
    if np.nanmedian(x)<1e-3: x*=1e9
    m=(x>=WL_MIN)&(x<=WL_MAX)
    return x[m], gaussian_filter1d(y[m], SMOOTH_SIGMA_PLOT)

# =========================================================
# 6) SIMULASI & PLOT
# =========================================================
fig, ax = plt.subplots(figsize=(14,6))

for conc, fname in EXP_FILES.items():
    wl_exp, y_exp = load_exp(os.path.join(BASE_DIR,fname))
    y_sim = spektrum(L_M, WAVELENGTHS_M, N_EXT_MAP[conc])

    ax.plot(wl_exp, norm(y_exp), color=COLORS[conc], lw=2.5,
            label=f"Exp {conc}")
    ax.plot(WL_NM, norm(y_sim), color=COLORS[conc], ls="--", lw=1.8,
            label=f"Sim {conc} (n={N_EXT_MAP[conc]:.4f})")

ax.set_title("Simulasi vs Eksperimen SMS Coreless (L=10 mm, D=124.5 µm)")
ax.set_xlabel("Panjang Gelombang (nm)")
ax.set_ylabel("Transmisi Ternormalisasi (dB)")
ax.set_xlim(WL_MIN, WL_MAX)
ax.grid(True)
ax.legend(ncol=2, fontsize=9)
plt.tight_layout()
plt.show()
