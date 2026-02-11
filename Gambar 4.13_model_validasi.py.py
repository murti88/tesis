# =========================================================
# VALIDASI MODEL SMS - MMF DIKUPAS (ETCHED MMF CORE)
#
# Tujuan:
# Bandingkan:
#   1) Simulasi (model analitik modal LP0m berbasis MPA)
#   2) Dataset paper: MPA_sim.csv
#   3) Dataset paper: 3D_Comsol.csv
#
# Catatan:
# - Rentang panjang gelombang mengikuti paper Wu et al.(2011) (sekitar 1480–1620 nm).
# - Struktur: SMF–(MMF core terbuka)–SMF
#   Cladding dihilangkan, sehingga medium luar (cairan) menjadi "cladding optik", seperti di paper Wu.,et.al(2011)
# - Script ini memvariasikan beberapa nilai L tertentu.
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
# 0) PATH FOLDER (folder tempat script berada)
# =========================================================
BASE_DIR = os.path.dirname(os.path.abspath(__file__))


# =========================================================
# 1) SETTING PLOT
# =========================================================
plt.style.use("seaborn-v0_8-whitegrid")
plt.rcParams["font.family"] = "serif"
plt.rcParams["figure.dpi"] = 150


# =========================================================
# 2) PARAMETER FISIK: ETCHED-MMF CORE (step-index)
#    Core = silika (n_core), Cladding = medium luar (n_ext)
# =========================================================
N_CORE = 1.4446       # indeks silika core (paper)
N_EXT  = 1.4300       # indeks medium luar/cairan (di paper)

CORE_DIAM_UM = 50.25  # diameter core terbuka (µm) --> hasil tuning di paper 50 mikrometer
A_CORE = (CORE_DIAM_UM * 1e-6) / 2.0   # radius (m)

# SMF input/output
SMF_W_IN  = 4.1e-6    # waist Gaussian SMF input (m)
SMF_W_OUT = 4.1e-6    # waist Gaussian SMF output (m)

NUM_MODES = 30        # jumlah mode LP0m yang dihitung (tetap)

# =========================================================
# 2b) DAFTAR PANJANG L TERTENTU (mm) -> konversi ke meter (m)
# =========================================================
L_LIST_MM = np.array([10.00])  # mm
L_LIST_M  = L_LIST_MM * 1e-3  # m

# =========================================================
# 3) GRID PANJANG GELOMBANG
# =========================================================
WL_MIN, WL_MAX = 1520.0, 1625.0
WL_NM = np.arange(WL_MIN, WL_MAX + 0.1, 0.1)     # step 0.02 nm
WAVELENGTHS_M = WL_NM * 1e-9                     # konversi ke meter

# smoothing hanya untuk tampilan plot (set 0 jika ingin raw)
SMOOTH_SIGMA_PLOT = 0.6


# =========================================================
# 4) MODE LP0m STEP-INDEX
#    Persamaan karakteristik:
#    U*J1(U)/J0(U) + W*K1(W)/K0(W) = 0
# =========================================================
def persamaan_karakteristik_lp0m(U, V):
    """Mengembalikan nilai persamaan karakteristik untuk mode LP0m step-index."""
    if U <= 1e-12 or U >= V:
        return np.inf

    W = np.sqrt(V**2 - U**2)

    J0 = jv(0, U)
    K0 = kn(0, W)

    if np.abs(J0) < 1e-12 or np.abs(K0) < 1e-300:
        return np.inf

    return (U * jv(1, U) / J0) + (W * kn(1, W) / K0)


def hitung_mode_etched_mmf(n_core, n_ext, a, lambda_val, jumlah_mode):
    """
    Menghitung konstanta perambatan beta dan profil medan mode LP0m
    untuk etched-MMF core (step-index) dengan cladding = medium luar.

    Output:
      betas    : array (M,)
      profiles : array (M, Nr)
      r_vec    : array (Nr,)
    """
    k0 = 2 * np.pi / lambda_val

    # Jika n_core <= n_ext, tidak ada guided mode (secara ideal)
    if n_core <= n_ext:
        r_vec = np.linspace(0, a * 8.0, 2000)
        return np.array([]), np.array([]), r_vec

    V = k0 * a * np.sqrt(n_core**2 - n_ext**2)

    betas = []
    profiles = []
    r_vec = np.linspace(0, a * 2.0, 600)  # sampling radial

    # interval bracketing menggunakan akar fungsi J0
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

            # beta = sqrt((k0*n_core)^2 - (U/a)^2)
            beta = np.sqrt((k0 * n_core)**2 - (U / a)**2)

            # Profil medan LP0m (radial):
            #   r<=a  : J0(U r/a)
            #   r>a   : (J0(U)/K0(W)) K0(W r/a)
            F = np.zeros_like(r_vec)
            core_mask = r_vec <= a
            F[core_mask] = jv(0, U * r_vec[core_mask] / a)
            F[~core_mask] = (jv(0, U) / kn(0, W)) * kn(0, W * r_vec[~core_mask] / a)

            # Normalisasi daya: ∫|F|^2 r dr dphi = 1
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
# 5) PROFIL SMF (Gaussian radial)
# =========================================================
def profil_gaussian_smf(r, w):
    """Profil medan SMF (diasumsikan Gaussian radial)."""
    return (1 / (np.sqrt(np.pi) * w)) * np.exp(-0.5 * (r / w)**2)


# =========================================================
# 6) MODEL RE-COUPLING
# =========================================================
def titik_spektrum_recouple(L, betas, profiles, r_vec, w_in, w_out):
    Es_in = profil_gaussian_smf(r_vec, w_in)
    Es_out = profil_gaussian_smf(r_vec, w_out)

    # c_m = <Es_in, F_m>
    c = np.array(
        [2 * np.pi * simpson(Es_in * F * r_vec, r_vec) for F in profiles],
        dtype=float
    )

    # E_out_MMF(r) = Σ c_m F_m(r) exp(jβ_m L)
    phases = np.exp(1j * betas * L)
    E_out_mmf = np.sum((c * phases)[:, None] * profiles, axis=0)

    # A = <Es_out, E_out_MMF>
    A = 2 * np.pi * simpson(Es_out * E_out_mmf * r_vec, r_vec)
    P = np.abs(A)**2

    return 10 * np.log10(P) if P > 1e-14 else -90.0

def hitung_spektrum(L, wavelengths_m, n_core, n_ext, a, w_in, w_out, jumlah_mode, label):
    """Menghitung spektrum transmisi (dB) untuk satu nilai L."""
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
# 7) NORMALISASI (agar maksimum jadi 0 dB)
# =========================================================
def normalisasi_ke_maksimum(y):
    y = np.asarray(y, dtype=float)
    return y - np.nanmax(y)

# =========================================================
# 8) LOAD CSV GENERIC (dataset paper MPA/COMSOL)
# =========================================================
def load_csv_generic(path_csv, sep=None):
    """Load CSV dengan deteksi otomatis kolom numerik dan konversi unit (m -> nm)."""
    df = pd.read_csv(path_csv) if sep is None else pd.read_csv(path_csv, sep=sep)

    num_cols = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
    if len(num_cols) >= 2:
        x = df[num_cols[0]].to_numpy()
        y = df[num_cols[1]].to_numpy()
    else:
        x = pd.to_numeric(df.iloc[:, 0], errors="coerce").to_numpy()
        y = pd.to_numeric(df.iloc[:, 1], errors="coerce").to_numpy()

    mask = np.isfinite(x) & np.isfinite(y)
    x = x[mask]
    y = y[mask]

    # auto unit: jika median x < 1e-3 maka diasumsikan meter -> ubah ke nm
    if np.nanmedian(x) < 1e-3:
        x_nm = x * 1e9
    else:
        x_nm = x

    # filter sesuai rentang plot
    m2 = (x_nm >= WL_MIN) & (x_nm <= WL_MAX)
    return x_nm[m2], y[m2]


def cari_csv_otomatis(dir_path, keywords):
    """Mencari file CSV di folder script berdasarkan keyword pada nama file."""
    csvs = [f for f in os.listdir(dir_path) if f.lower().endswith(".csv")]
    for f in csvs:
        low = f.lower()
        if any(k.lower() in low for k in keywords):
            return os.path.join(dir_path, f)
    return None


# =========================================================
# 9) SIMULASI: HITUNG UNTUK SETIAP L DALAM DAFTAR
# =========================================================
sim_all = {}  # key: L_mm, value: spektrum (smooth)

for L_mm, L_m in zip(L_LIST_MM, L_LIST_M):
    label = (
        f"SIM Etched-MMF (D={CORE_DIAM_UM:.0f} µm, L={L_mm:.2f} mm, "
        f"n_ext={N_EXT:.4f}, modes={NUM_MODES})"
    )
    y = hitung_spektrum(
        L_m, WAVELENGTHS_M, N_CORE, N_EXT, A_CORE,
        SMF_W_IN, SMF_W_OUT, NUM_MODES, label
    )
    y_smooth = gaussian_filter1d(y, sigma=SMOOTH_SIGMA_PLOT)
    sim_all[L_mm] = y_smooth


# =========================================================
# 10) LOAD DATASET PAPER (MPA dan COMSOL) DARI FOLDER YANG SAMA
# =========================================================
path_mpa = cari_csv_otomatis(BASE_DIR, keywords=["mpa"])
path_comsol = cari_csv_otomatis(BASE_DIR, keywords=["comsol", "3d"])

if path_mpa is None or path_comsol is None:
    csvs = [f for f in os.listdir(BASE_DIR) if f.lower().endswith(".csv")]
    print("\n[ERROR] CSV paper (MPA/COMSOL) tidak ditemukan di folder script:", BASE_DIR)
    print("CSV yang terdeteksi:")
    for f in csvs:
        print(" -", f)
    raise FileNotFoundError("MPA/COMSOL CSV tidak ditemukan di BASE_DIR.")

print("[OK] MPA CSV    :", path_mpa)
print("[OK] COMSOL CSV :", path_comsol)

mpa_wl, mpa_y = load_csv_generic(path_mpa)
comsol_wl, comsol_y = load_csv_generic(path_comsol)


# =========================================================
# 11) PLOT: SIM (berbagai L) vs MPA vs COMSOL
# =========================================================
fig, ax = plt.subplots(figsize=(14, 6), constrained_layout=True)

# Plot semua kurva simulasi untuk tiap L
for L_mm in L_LIST_MM:
    ax.plot(
        WL_NM,
        normalisasi_ke_maksimum(sim_all[L_mm]),
        linewidth=1.4,
        linestyle="--",
        label=f"SIM L={L_mm:.2f} mm, diameter 50.25 um"
    )

# Plot dataset paper (garis solid)
ax.plot(
    mpa_wl,
    normalisasi_ke_maksimum(mpa_y),
    linewidth=2.2,
    linestyle="-",
    label="MPA (Wu et.al, (2011))"
)

ax.plot(
    comsol_wl,
    normalisasi_ke_maksimum(comsol_y),
    linewidth=2.2,
    linestyle="-",
    label="3D COMSOL (Freir et.al,(2026))"
)

ax.set_title("Validasi Model: SMS Tanpa Cladding vs Dataset Paper (MPA & 3D COMSOL)")
ax.set_xlabel("Panjang Gelombang (nm)")
ax.set_ylabel("Transmisi Ternormalisasi (dB)", labelpad=12)  # labelpad
ax.set_xlim(WL_MIN, WL_MAX)
ax.grid(True)
ax.legend(fontsize=8, frameon=True, ncols=2)

outname = (
    f"SIM_recouple_vs_MPA_COMSOL_D{int(CORE_DIAM_UM)}um_"
    f"Lpilihan_{len(L_LIST_MM)}titik_next{N_EXT:.4f}.png"
)

# bbox_inches="tight" memastikan label tidak terpotong saat disimpan
fig.savefig(outname, dpi=400, bbox_inches="tight")
plt.show()

print(f"Plot disimpan: {outname}")


# =========================================================
# 12) CETAK PARAMETER RUN
# =========================================================
print("\n=== PARAMETER RUN ===")
print("N_CORE        :", N_CORE)
print("N_EXT         :", N_EXT)
print("CORE_DIAM_UM  :", CORE_DIAM_UM, "um")
print("A_CORE        :", A_CORE, "m")
print("L_LIST_MM     :", L_LIST_MM, "mm")
print("SMF_W_IN      :", SMF_W_IN, "m")
print("SMF_W_OUT     :", SMF_W_OUT, "m")
print("NUM_MODES     :", NUM_MODES)
print("WL range      :", WL_MIN, "-", WL_MAX, "nm")
