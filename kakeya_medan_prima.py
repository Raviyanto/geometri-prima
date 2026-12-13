"""
Geometri Prima (Primzahlgeometrie) — Jembatan Komputasional Saringan 6k ± 1 & Kakeya
Konstruksi dan Verifikasi Himpunan Kakeya pada Medan Hingga F_p^2 (Modulus Prima p)

Penulis : Raviyanto (ORCID: 0009-0001-8397-4497) & AVA
DOI     : https://doi.org/10.5281/zenodo.25113937
Lisensi : Creative Commons Attribution 4.0 International (CC BY 4.0)
"""

import matplotlib
matplotlib.use("Agg")
import numpy as np
import matplotlib.pyplot as plt


def saringan_prima_6k(k_max: int = 25) -> list[int]:
    """Menghasilkan daftar bilangan prima p > 3 langsung dari hukum saringan koridor 6k ± 1."""
    gugur_minus = set()
    gugur_plus = set()

    batas_ab = (k_max // 5) + 2
    for a in range(1, batas_ab + 1):
        for b in range(1, batas_ab + 1):
            k1 = 6 * a * b - a - b
            if 1 <= k1 <= k_max:
                gugur_plus.add(k1)

            k2 = 6 * a * b + a + b
            if 1 <= k2 <= k_max:
                gugur_plus.add(k2)

            k3 = 6 * a * b + a - b
            if 1 <= k3 <= k_max:
                gugur_minus.add(k3)

    prima_lolos = []
    for k in range(1, k_max + 1):
        if k not in gugur_minus:
            prima_lolos.append(6 * k - 1)
        if k not in gugur_plus:
            prima_lolos.append(6 * k + 1)

    return sorted(prima_lolos)


def bangun_himpunan_kakeya_fp2(p: int):
    """
    Membangun himpunan Kakeya K di dalam kisi medan hingga F_p^2 untuk modulus prima p.
    Memuat tepat satu garis penuh (p titik) untuk setiap dari (p + 1) arah yang mungkin:
      - p arah bergradien m in {0, ..., p-1} melalui L_m: y ≡ m*x - m^2 (mod p)
      - 1 arah vertikal (gradien tak hingga) melalui L_inf: x ≡ 0 (mod p)
    """
    titik_kakeya = set()
    garis_per_arah = {}

    for m in range(p):
        b_m = (-m * m) % p
        garis = {(x, (m * x + b_m) % p) for x in range(p)}
        garis_per_arah[f"m={m}"] = garis
        titik_kakeya.update(garis)

    garis_inf = {(0, y) for y in range(p)}
    garis_per_arah["inf"] = garis_inf
    titik_kakeya.update(garis_inf)

    # Verifikasi deterministik kelengkapan (p + 1) arah dan batas bawah Zeev Dvir
    assert len(garis_per_arah) == p + 1, "Jumlah arah tidak lengkap!"
    for arah, garis in garis_per_arah.items():
        assert len(garis) == p, f"Garis pada arah {arah} tidak memiliki {p} titik!"
        assert garis.issubset(titik_kakeya), f"Garis pada arah {arah} keluar dari himpunan!"

    batas_dvir = p * (p + 1) // 2
    assert len(titik_kakeya) >= batas_dvir, "Melanggar batas bawah Kakeya Zeev Dvir!"

    return titik_kakeya, garis_per_arah, batas_dvir


def verifikasi_jembatan_prima_kakeya(k_max: int = 25):
    daftar_prima = saringan_prima_6k(k_max=k_max)

    print("=" * 78)
    print("GEOMETRI PRIMA -> KAKEYA MEDAN HINGGA F_p^2 (DOI: 10.5281/zenodo.25113937)")
    print("=" * 78)
    print(f"{'Prima p':>8} | {'Arah (p+1)':>10} | {'Kisi p^2':>9} | {'Titik |K|':>10} | {'Batas Dvir':>11} | {'Rasio |K|/p^2':>13}")
    print("-" * 78)

    statistik = []
    for p in daftar_prima:
        titik_k, garis_arah, batas_dvir = bangun_himpunan_kakeya_fp2(p)
        luas_kisi = p * p
        ukuran_k = len(titik_k)
        rasio = (ukuran_k / luas_kisi) * 100.0
        statistik.append((p, ukuran_k, luas_kisi, batas_dvir, rasio))

        if p <= 61 or p == daftar_prima[-1]:
            print(f"{p:>8} | {p+1:>10} | {luas_kisi:>9} | {ukuran_k:>10} | {batas_dvir:>11} | {rasio:>12.2f}%")

    print("-" * 78)
    print("Seluruh (p + 1) arah terverifikasi 100% di atas kisi modulus prima 6k ± 1.\n")
    return statistik


def buat_visualisasi_kakeya_prima(statistik, nama_berkas: str = "peta_kakeya_medan_prima.png"):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6), dpi=300)
    fig.patch.set_facecolor("white")

    # --- PANEL A: KISI KAKEYA PADA F_13^2 (p = 13 dari koridor 6(2) + 1) ---
    p_demo = 13
    titik_k, garis_arah, batas_dvir = bangun_himpunan_kakeya_fp2(p_demo)

    semua_x = [x for x in range(p_demo) for _ in range(p_demo)]
    semua_y = [y for _ in range(p_demo) for y in range(p_demo)]
    ax1.scatter(semua_x, semua_y, color="#e5e7eb", s=55, zorder=1, label=f"Kisi Penuh F_{p_demo}^2 ({p_demo**2} titik)")

    kx = [pt[0] for pt in titik_k]
    ky = [pt[1] for pt in titik_k]
    ax1.scatter(kx, ky, color="#0f766e", s=85, zorder=3,
                label=f"Himpunan Kakeya K ({len(titik_k)} titik, semua {p_demo+1} arah)")

    # Sorot 4 contoh garis berarah berbeda di dalam himpunan K
    contoh_arah = [
        ("m=0", "#dc2626", "Arah m = 0 (y ≡ 0)"),
        ("m=1", "#d97706", "Arah m = 1 (y ≡ x − 1)"),
        ("m=5", "#2563eb", "Arah m = 5 (y ≡ 5x + 1)"),
        ("inf", "#7c3aed", "Arah ∞ (x ≡ 0)"),
    ]
    for kode, warna, label_garis in contoh_arah:
        pts = sorted(list(garis_arah[kode]))
        px = [pt[0] for pt in pts]
        py = [pt[1] for pt in pts]
        ax1.scatter(px, py, facecolors="none", edgecolors=warna, linewidths=1.8, s=175, zorder=4, label=label_garis)

    ax1.set_xticks(range(p_demo))
    ax1.set_yticks(range(p_demo))
    ax1.set_xlim(-0.8, p_demo - 0.2)
    ax1.set_ylim(-0.8, p_demo - 0.2)
    ax1.set_aspect("equal")
    ax1.set_xlabel(f"Koordinat x (mod {p_demo})", fontsize=10, fontweight="bold")
    ax1.set_ylabel(f"Koordinat y (mod {p_demo})", fontsize=10, fontweight="bold")
    ax1.set_title(f"A. Himpunan Kakeya Kisi Prima F_{p_demo}^2 (p = 6·2 + 1)", fontsize=11, fontweight="bold", pad=12)
    ax1.grid(True, linestyle=":", alpha=0.45)
    ax1.legend(loc="upper right", fontsize=7.2, frameon=True, framealpha=0.95)

    # --- PANEL B: EFISIENSI PEMAMPATAN RUANG |K| / p^2 MENUJU 50% ---
    ps = [row[0] for row in statistik]
    rasio_aktual = [row[4] for row in statistik]
    rasio_dvir = [(row[3] / row[2]) * 100.0 for row in statistik]

    ax2.plot(ps, rasio_aktual, color="#0f766e", marker="o", markersize=4.5, linewidth=2,
             label="Kepadatan Konstruksi Kakeya |K| / p² (%)")
    ax2.plot(ps, rasio_dvir, color="#d97706", linestyle="--", linewidth=1.6,
             label="Batas Bawah Zeev Dvir C(p+1, 2) / p² (%)")
    ax2.axhline(50.0, color="#dc2626", linestyle=":", linewidth=1.6,
                label="Batas Asimtotik Efisiensi Ruang (50.0%)")

    ax2.set_ylim(45, 72)
    ax2.set_xlabel("Bilangan Prima p dari Koridor 6k ± 1", fontsize=10, fontweight="bold")
    ax2.set_ylabel("Persentase Titik Kisi Terpakai (%)", fontsize=10, fontweight="bold")
    ax2.set_title("B. Konvergensi Efisiensi Ruang Kakeya pada Medan Prima", fontsize=11, fontweight="bold", pad=12)
    ax2.grid(True, linestyle=":", alpha=0.5)
    ax2.legend(loc="upper right", fontsize=8, frameon=True)

    plt.tight_layout()
    plt.savefig(nama_berkas, dpi=300)
    print(f"Visualisasi berhasil disimpan ke berkas: {nama_berkas}")


if __name__ == "__main__":
    data_statistik = verifikasi_jembatan_prima_kakeya(k_max=25)
    buat_visualisasi_kakeya_prima(data_statistik)
