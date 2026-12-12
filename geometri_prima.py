"""
Geometri Prima (Primzahlgeometrie)
Verifikasi Komputasional Saringan Koridor 6k ± 1 dan Efisiensi Kurva Kakeya

Penulis : Raviyanto (ORCID: 0009-0001-8397-4497) & AVA
DOI     : https://doi.org/10.5281/zenodo.25113937
Lisensi : Creative Commons Attribution 4.0 International (CC BY 4.0)
"""

import math
import matplotlib
matplotlib.use("Agg")
import numpy as np
import matplotlib.pyplot as plt


def is_prime_deterministic(n: int) -> bool:
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0:
            return False
        i += 6
    return True


def verifikasi_gnomon_dan_saringan(k_max: int = 15):
    gnomon_lhs = 2**2 - 1**2
    gnomon_rhs = 3**1
    assert gnomon_lhs == gnomon_rhs == 3, "Identitas gnomon gagal!"

    print("=" * 68)
    print("GEOMETRI PRIMA: VERIFIKASI KOMPUTASIONAL (DOI: 10.5281/zenodo.25113937)")
    print("=" * 68)
    print(f"[1] Identitas Gnomon Terverifikasi : 2^2 - 1^2 = {gnomon_lhs} = 3^1")
    print(f"[2] Poros Simetri Induk            : 2 * 3 = 6 -> Koridor 6k ± 1\n")

    gugur_minus = {}
    gugur_plus = {}

    batas_ab = (k_max // 5) + 2
    for a in range(1, batas_ab + 1):
        for b in range(1, batas_ab + 1):
            k1 = 6 * a * b - a - b
            if 1 <= k1 <= k_max and k1 not in gugur_plus:
                gugur_plus[k1] = (a, b, 6 * a - 1, 6 * b - 1)

            k2 = 6 * a * b + a + b
            if 1 <= k2 <= k_max and k2 not in gugur_plus:
                gugur_plus[k2] = (a, b, 6 * a + 1, 6 * b + 1)

            k3 = 6 * a * b + a - b
            if 1 <= k3 <= k_max and k3 not in gugur_minus:
                gugur_minus[k3] = (a, b, 6 * a - 1, 6 * b + 1)

    print(f"{'k':>3} | {'6k-1':>5} | {'Status (6k-1)':<20} | {'6k+1':>5} | {'Status (6k+1)':<20}")
    print("-" * 68)

    hasil_plot = []
    total_cocok = 0
    total_kandidat = 2 * k_max

    for k in range(1, k_max + 1):
        p_min = 6 * k - 1
        p_pls = 6 * k + 1

        lolos_min = k not in gugur_minus
        lolos_pls = k not in gugur_plus

        assert lolos_min == is_prime_deterministic(p_min)
        assert lolos_pls == is_prime_deterministic(p_pls)
        total_cocok += 2

        stat_min = "LOLOS (Prima)" if lolos_min else f"GUGUR ({gugur_minus[k][2]}x{gugur_minus[k][3]})"
        stat_pls = "LOLOS (Prima)" if lolos_pls else f"GUGUR ({gugur_plus[k][2]}x{gugur_plus[k][3]})"

        print(f"{k:>3} | {p_min:>5} | {stat_min:<20} | {p_pls:>5} | {stat_pls:<20}")
        hasil_plot.append((k, p_min, lolos_min, p_pls, lolos_pls))

    print("-" * 68)
    print(f"Akurasi Saringan Geometri Prima: {total_cocok}/{total_kandidat} (100% Terverifikasi)\n")
    return hasil_plot


def buat_visualisasi_geometri_prima(hasil_plot, nama_berkas: str = "peta_geometri_prima.png"):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6), dpi=300)
    fig.patch.set_facecolor("white")

    ks = [row[0] for row in hasil_plot]
    ax1.axhline(0, color="#1f2937", linewidth=1.8, linestyle="-", label="Poros Simetri 6k (Garis Batas)")

    for k, p_min, lolos_min, p_pls, lolos_pls in hasil_plot:
        c_pls = "#0f766e" if lolos_pls else "#dc2626"
        m_pls = "o" if lolos_pls else "x"
        ax1.scatter(k, 1, color=c_pls, marker=m_pls, s=75, zorder=4)
        ax1.text(k, 1.18, str(p_pls), ha="center", va="bottom", fontsize=7.5,
                 color=c_pls, fontweight="bold" if lolos_pls else "normal")

        c_min = "#0f766e" if lolos_min else "#dc2626"
        m_min = "o" if lolos_min else "x"
        ax1.scatter(k, -1, color=c_min, marker=m_min, s=75, zorder=4)
        ax1.text(k, -1.22, str(p_min), ha="center", va="top", fontsize=7.5,
                 color=c_min, fontweight="bold" if lolos_min else "normal")

    ax1.scatter([], [], color="#0f766e", marker="o", s=70, label="Lolos Saringan (Bilangan Prima)")
    ax1.scatter([], [], color="#dc2626", marker="x", s=70, label="Gugur (Komposit 6ab ± a ± b)")
    ax1.set_ylim(-1.8, 1.8)
    ax1.set_xlim(0, len(ks) + 1)
    ax1.set_yticks([-1, 0, 1])
    ax1.set_yticklabels(["6k − 1\n(Cermin Kiri)", "Poros 6k\n(Batas)", "6k + 1\n(Cermin Kanan)"])
    ax1.set_xlabel("Indeks Generator k", fontsize=10, fontweight="bold")
    ax1.set_title("A. Peta Saringan Koridor Prima (6k ± 1)", fontsize=11, fontweight="bold", pad=12)
    ax1.grid(axis="x", linestyle=":", alpha=0.5)
    ax1.legend(loc="upper right", fontsize=8, frameon=True)

    r = 0.25
    t = np.linspace(0, 2 * np.pi, 1000)
    x_deltoid = 2 * r * np.cos(t) + r * np.cos(2 * t)
    y_deltoid = 2 * r * np.sin(t) - r * np.sin(2 * t)

    x_circle = 0.5 * np.cos(t) + 0.25
    y_circle = 0.5 * np.sin(t)

    ax2.plot(x_circle, y_circle, color="#9ca3af", linestyle="--", linewidth=1.2,
             label=f"Lingkaran Klasik (Luas = π/4 ≈ {np.pi/4:.4f})")
    ax2.fill(x_deltoid, y_deltoid, color="#ccfbf1", alpha=0.55)
    ax2.plot(x_deltoid, y_deltoid, color="#0f766e", linewidth=2.2,
             label=f"Deltoid 3-Titik Kakeya (Luas = π/8 ≈ {np.pi/8:.4f})")

    angles = np.linspace(0, np.pi, 9, endpoint=False)
    for idx, theta in enumerate(angles):
        xc = r * np.cos(2 * theta)
        yc = -r * np.sin(2 * theta)
        x1 = xc - 0.5 * np.cos(theta)
        y1 = yc - 0.5 * np.sin(theta)
        x2 = xc + 0.5 * np.cos(theta)
        y2 = yc + 0.5 * np.sin(theta)
        lbl = "Lintasan Jarum Satuan (L = 1)" if idx == 0 else None
        ax2.plot([x1, x2], [y1, y2], color="#b45309", alpha=0.55, linewidth=1.1, label=lbl)

    cusp_t = np.array([0, 2 * np.pi / 3, 4 * np.pi / 3])
    ax2.scatter(2 * r * np.cos(cusp_t) + r * np.cos(2 * cusp_t),
                2 * r * np.sin(cusp_t) - r * np.sin(2 * cusp_t),
                color="#dc2626", s=65, zorder=5, label="3 Titik Pengunci Simetri (3 Cusps)")

    ax2.set_aspect("equal")
    ax2.set_xlim(-0.45, 0.90)
    ax2.set_ylim(-0.65, 0.65)
    ax2.set_xlabel("Sumbu X (Satuan Panjang Jarum)", fontsize=10, fontweight="bold")
    ax2.set_ylabel("Sumbu Y", fontsize=10, fontweight="bold")
    ax2.set_title("B. Efisiensi Gerak Jarum Kakeya (Simetri 3-Titik)", fontsize=11, fontweight="bold", pad=12)
    ax2.grid(True, linestyle=":", alpha=0.5)
    ax2.legend(loc="lower right", fontsize=7.5, frameon=True)

    plt.tight_layout()
    plt.savefig(nama_berkas, dpi=300)
    print(f"Visualisasi berhasil disimpan ke berkas: {nama_berkas}")


if __name__ == "__main__":
    data_saringan = verifikasi_gnomon_dan_saringan(k_max=15)
    buat_visualisasi_geometri_prima(data_saringan)
