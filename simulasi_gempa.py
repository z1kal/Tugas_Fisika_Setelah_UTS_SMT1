"""
TUGAS FISIKA 1A - SIMULASI GERAK OSILASI
Topik 1: Gerak Harmonik Sederhana (GHS) pada pegas horizontal
Penerapan: respons bangunan satu lantai terhadap gempa

Cara menjalankan:
    pip install numpy matplotlib
    python simulasi_gempa_ghs.py          -> simulasi interaktif
    python simulasi_gempa_ghs.py --uji    -> tabel hasil pengujian

Model: lantai bangunan = massa m, kolom = pegas horizontal berkekakuan k.
"""
import sys

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from matplotlib.patches import Rectangle
from matplotlib.widgets import Button, RadioButtons, Slider

DT = 0.002          # langkah waktu (s)
T_ISOLATOR = 2.5    # periode bangunan dengan peredam dasar (s)
ZETA_ISOLATOR = 0.15  # rasio redaman peredam dasar


# ---------------------------------------------------------------- FISIKA
def besaran_ghs(m, k, A):
    """Besaran teoritis GHS. m (kg), k (N/m), A (m)."""
    omega = np.sqrt(k / m)
    return {
        "omega": omega,                 # rad/s
        "T": 2 * np.pi / omega,         # s
        "f": omega / (2 * np.pi),       # Hz
        "vmax": omega * A,              # m/s
        "amax": omega ** 2 * A,         # m/s^2
        "E": 0.5 * k * A ** 2,          # J
    }


def ghs_analitik(t, m, k, A, phi):
    """x(t) = A cos(wt + phi), beserta turunannya."""
    w = np.sqrt(k / m)
    x = A * np.cos(w * t + phi)
    v = -A * w * np.sin(w * t + phi)
    a = -w ** 2 * x
    return x, v, a


def ghs_numerik(t, m, k, A, phi):
    """Solusi numerik m a = -k x dengan metode Velocity Verlet."""
    w = np.sqrt(k / m)
    dt = t[1] - t[0]
    x, v, a = (np.zeros_like(t) for _ in range(3))
    x[0] = A * np.cos(phi)
    v[0] = -A * w * np.sin(phi)
    a[0] = -(k / m) * x[0]
    for i in range(len(t) - 1):
        x[i + 1] = x[i] + v[i] * dt + 0.5 * a[i] * dt ** 2
        a[i + 1] = -(k / m) * x[i + 1]
        v[i + 1] = v[i] + 0.5 * (a[i] + a[i + 1]) * dt
    return x, v, a


def periode_simulasi(t, x):
    """Periode diukur dari waktu x memotong nol ke arah naik."""
    i = np.where((x[:-1] < 0) & (x[1:] >= 0))[0]
    if len(i) < 2:
        return np.nan
    tz = t[i] - x[i] * (t[i + 1] - t[i]) / (x[i + 1] - x[i])
    return np.mean(np.diff(tz))


def respons_gempa(t, Tn, zeta, Ag, Tg):
    """
    Bangunan di atas tanah yang bergetar x_g = Ag sin(wg t).
    Persamaan gerak relatif:  u'' + 2 zeta wn u' + wn^2 u = -x_g''
    Diselesaikan dengan Runge-Kutta orde 4.
    Keluaran: u (simpangan relatif), v, percepatan total lantai, x_g.
    """
    wn, wg = 2 * np.pi / Tn, 2 * np.pi / Tg

    def turunan(ti, y):
        u, v = y
        ag = -Ag * wg ** 2 * np.sin(wg * ti)
        return np.array([v, -ag - 2 * zeta * wn * v - wn ** 2 * u])

    dt = t[1] - t[0]
    y = np.zeros((len(t), 2))
    for i in range(len(t) - 1):
        k1 = turunan(t[i], y[i])
        k2 = turunan(t[i] + dt / 2, y[i] + dt / 2 * k1)
        k3 = turunan(t[i] + dt / 2, y[i] + dt / 2 * k2)
        k4 = turunan(t[i] + dt, y[i] + dt * k3)
        y[i + 1] = y[i] + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    u, v = y[:, 0], y[:, 1]
    a_total = -2 * zeta * wn * v - wn ** 2 * u
    return u, v, a_total, Ag * np.sin(wg * t)


def teori_gempa(Tn, zeta, Ag, Tg):
    """Amplitudo keadaan tunak: simpangan relatif dan percepatan total."""
    r = Tn / Tg     # sama dengan w_gempa / w_alami
    penyebut = np.sqrt((1 - r ** 2) ** 2 + (2 * zeta * r) ** 2)
    U = Ag * r ** 2 / penyebut
    a = Ag * (2 * np.pi / Tg) ** 2 * np.sqrt(1 + (2 * zeta * r) ** 2) / penyebut
    return U, a


# ---------------------------------------------------------------- PENGUJIAN
def uji_ghs():
    """Tiga variasi untuk m, k, A, dan phi."""
    dasar = dict(m=100.0, k=10.0, A=5.0, phi=0.0)   # ton, MN/m, cm, derajat
    variasi = {"m": [50, 100, 200], "k": [5, 10, 20],
               "A": [2, 5, 10], "phi": [0, 45, 90]}
    t = np.arange(0, 10, DT)
    hasil = []
    for nama, nilai in variasi.items():
        for val in nilai:
            p = dict(dasar, **{nama: val})
            m, k, A = p["m"] * 1e3, p["k"] * 1e6, p["A"] / 100
            phi = np.radians(p["phi"])
            teori = besaran_ghs(m, k, A)
            x, v, a = ghs_numerik(t, m, k, A, phi)
            Ts = periode_simulasi(t, x)
            E = 0.5 * m * v ** 2 + 0.5 * k * x ** 2
            hasil.append(dict(
                diubah=nama, nilai=val, T_teori=teori["T"], T_sim=Ts,
                galat_T=abs(Ts - teori["T"]) / teori["T"] * 100,
                f=teori["f"], A_sim=np.max(np.abs(x)) * 100,
                vmax=np.max(np.abs(v)), amax=np.max(np.abs(a)),
                E=np.mean(E) / 1000, x0=x[0] * 100))
    return hasil


def uji_gempa():
    """Variasi periode, redaman, dan amplitudo gempa."""
    t = np.arange(0, 60, 0.005)
    Tn = besaran_ghs(100e3, 10e6, 1)["T"]
    hasil = []
    kasus = [(Tg, 0.05, 5) for Tg in (0.3, Tn, 1.2, 2.5)]
    kasus += [(Tn, z, 5) for z in (0.02, 0.10, 0.20)]
    kasus += [(Tn, 0.05, Ag) for Ag in (2, 10)]
    for Tg, zeta, Ag_cm in kasus:
        Ag = Ag_cm / 100
        for jenis, T, z in (("biasa", Tn, zeta),
                            ("isolator", T_ISOLATOR, ZETA_ISOLATOR)):
            u, _, a, _ = respons_gempa(t, T, z, Ag, Tg)
            ekor = t > 45       # bagian keadaan tunak
            U_t, a_t = teori_gempa(T, z, Ag, Tg)
            hasil.append(dict(
                Tg=Tg, zeta=zeta, Ag=Ag_cm, jenis=jenis,
                U_teori=U_t * 100, U_sim=np.max(np.abs(u[ekor])) * 100,
                a_teori=a_t, a_sim=np.max(np.abs(a[ekor]))))
    return hasil


def cetak_uji():
    print("PENGUJIAN GHS (dasar: m=100 ton, k=10 MN/m, A=5 cm, phi=0)")
    print("ubah nilai  T_teori  T_sim  galat%   f(Hz) vmax(m/s) amax(m/s2) E(kJ) x0(cm)")
    for h in uji_ghs():
        print(f"{h['diubah']:4} {h['nilai']:5} {h['T_teori']:8.4f} {h['T_sim']:7.4f} "
              f"{h['galat_T']:6.4f} {h['f']:7.3f} {h['vmax']:8.3f} {h['amax']:9.3f} "
              f"{h['E']:7.2f} {h['x0']:6.2f}")
    print("\nPENGUJIAN GEMPA")
    print("Tg(s)  zeta  Ag(cm) jenis     U_teori U_sim(cm)  a_teori a_sim(m/s2)")
    for h in uji_gempa():
        print(f"{h['Tg']:5.3f} {h['zeta']:5.2f} {h['Ag']:6} {h['jenis']:9} {h['U_teori']:7.2f} "
              f"{h['U_sim']:7.2f} {h['a_teori']:9.2f} {h['a_sim']:7.2f}")


# ---------------------------------------------------------------- TAMPILAN
class Simulasi:
    LAMA = 12.0      # durasi yang dihitung dan ditampilkan (s)
    FPS = 30

    def __init__(self):
        self.mode = "GHS"
        self.frame = 0
        self.jalan = True
        self.fig = plt.figure(figsize=(14, 8.5))
        self.ax_anim = self.fig.add_axes([0.04, 0.40, 0.43, 0.54])
        self.ax_g = [self.fig.add_axes([0.55, y, 0.42, 0.155])
                     for y in (0.79, 0.59, 0.39, 0.19)]
        self.info = self.fig.text(0.04, 0.37, "", va="top",
                                  family="monospace", fontsize=9)
        self.buat_kontrol()
        self.hitung()
        self.anim = FuncAnimation(self.fig, self.perbarui,
                                  interval=1000 / self.FPS,
                                  cache_frame_data=False)

    def slider(self, x, y, label, lo, hi, awal, step):
        s = Slider(self.fig.add_axes([x, y, 0.15, 0.025]), label, lo, hi,
                   valinit=awal, valstep=step)
        s.on_changed(lambda _: self.hitung())
        return s

    def buat_kontrol(self):
        self.s_m = self.slider(0.09, 0.11, "m (ton)", 20, 300, 100, 10)
        self.s_k = self.slider(0.09, 0.07, "k (MN/m)", 2, 40, 10, 1)
        self.s_A = self.slider(0.09, 0.03, "A (cm)", 1, 15, 5, 1)
        self.s_phi = self.slider(0.34, 0.11, "fase (°)", 0, 360, 0, 15)
        self.s_z = self.slider(0.34, 0.07, "redaman", 0.01, 0.30, 0.05, 0.01)
        self.s_Tg = self.slider(0.34, 0.03, "T gempa (s)", 0.2, 3.0, 0.63, 0.01)
        self.s_Ag = self.slider(0.60, 0.07, "A tanah (cm)", 1, 10, 5, 1)

        self.radio = RadioButtons(self.fig.add_axes([0.80, 0.02, 0.09, 0.10]),
                                  ("GHS", "Gempa"))
        self.radio.on_clicked(self.ganti_mode)
        self.b_jeda = Button(self.fig.add_axes([0.90, 0.07, 0.07, 0.04]), "Jeda")
        self.b_jeda.on_clicked(self.jeda)
        self.b_ulang = Button(self.fig.add_axes([0.90, 0.02, 0.07, 0.04]), "Ulang")
        self.b_ulang.on_clicked(lambda _: setattr(self, "frame", 0))

    def ganti_mode(self, label):
        self.mode = label
        self.hitung()

    def jeda(self, _):
        self.jalan = not self.jalan
        self.b_jeda.label.set_text("Jeda" if self.jalan else "Lanjut")

    def hitung(self):
        """Hitung ulang seluruh data setiap parameter berubah."""
        self.frame = 0
        self.t = np.arange(0, self.LAMA, DT)
        m, k = self.s_m.val * 1e3, self.s_k.val * 1e6
        A = self.s_A.val / 100
        b = besaran_ghs(m, k, A)
        if self.mode == "GHS":
            x, v, a = ghs_numerik(self.t, m, k, A, np.radians(self.s_phi.val))
            self.x = x
            Ts = periode_simulasi(self.t, x)
            Ek, Ep = 0.5 * m * v ** 2, 0.5 * k * x ** 2
            data = [("Simpangan (cm)", [(x * 100, "tab:blue", None)]),
                    ("Kecepatan (m/s)", [(v, "tab:green", None)]),
                    ("Percepatan (m/s²)", [(a, "tab:red", None)]),
                    ("Energi (kJ)", [(Ek / 1e3, "tab:orange", "Ek"),
                                     (Ep / 1e3, "tab:purple", "Ep"),
                                     ((Ek + Ep) / 1e3, "black", "Em")])]
            self.info.set_text(
                f"ω = {b['omega']:.3f} rad/s   f = {b['f']:.3f} Hz   A = {A*100:.0f} cm\n"
                f"T teori = {b['T']:.4f} s   T simulasi = {Ts:.4f} s   "
                f"galat = {abs(Ts-b['T'])/b['T']*100:.4f} %\n"
                f"v maks = {b['vmax']:.3f} m/s   a maks = {b['amax']:.2f} m/s²   "
                f"E = {b['E']/1e3:.2f} kJ")
        else:
            z, Ag, Tg = self.s_z.val, self.s_Ag.val / 100, self.s_Tg.val
            u1, _, a1, xg = respons_gempa(self.t, b["T"], z, Ag, Tg)
            u2, _, a2, _ = respons_gempa(self.t, T_ISOLATOR, ZETA_ISOLATOR, Ag, Tg)
            self.u1, self.u2, self.xg = u1, u2, xg
            data = [("Tanah (cm)", [(xg * 100, "saddlebrown", None)]),
                    ("Simp. relatif (cm)", [(u1 * 100, "tab:red", "biasa"),
                                            (u2 * 100, "tab:blue", "isolator")]),
                    ("Percepatan (m/s²)", [(a1, "tab:red", "biasa"),
                                           (a2, "tab:blue", "isolator")]),
                    ("Energi pegas (kJ)", [(0.5 * k * u1 ** 2 / 1e3, "tab:red", "biasa"),
                                           (0.5 * m * (2 * np.pi / T_ISOLATOR) ** 2
                                            * u2 ** 2 / 1e3, "tab:blue", "isolator")])]
            U1, A1 = teori_gempa(b["T"], z, Ag, Tg)
            U2, A2 = teori_gempa(T_ISOLATOR, ZETA_ISOLATOR, Ag, Tg)
            status = ("AWAS: mendekati RESONANSI" if 0.8 < b["T"] / Tg < 1.25
                      else "jauh dari resonansi")
            self.info.set_text(
                f"T bangunan = {b['T']:.3f} s   T gempa = {Tg:.2f} s   {status}\n"
                f"Teori keadaan tunak   simpangan(cm)   percepatan(m/s²)\n"
                f"  bangunan biasa      {U1*100:10.2f}   {A1:12.2f}\n"
                f"  dengan isolator     {U2*100:10.2f}   {A2:12.2f}")

        self.garis = []
        for ax, (judul, kurva) in zip(self.ax_g, data):
            ax.clear()
            ax.set_ylabel(judul, fontsize=8)
            ax.tick_params(labelsize=8)
            ax.grid(alpha=0.3)
            ax.set_xlim(0, self.LAMA)
            for y, warna, label in kurva:
                ax.plot(self.t[::5], y[::5], color=warna, lw=1.2, label=label)
            if kurva[0][2]:
                ax.legend(fontsize=7, loc="upper right", ncol=3)
            self.garis.append(ax.axvline(0, color="gray", lw=1))
        self.ax_g[-1].set_xlabel("waktu (s)", fontsize=8)
        self.siapkan_animasi()

    @staticmethod
    def pegas(x0, x1, y, n=12, tinggi=0.25):
        xs = np.linspace(x0, x1, 2 * n + 3)
        ys = np.full_like(xs, y)
        ys[2:-2:2] += tinggi
        ys[3:-2:2] -= tinggi
        return xs, ys

    def gedung(self, x, warna):
        """Satu gedung: pondasi, dua kolom, dan atap (massa)."""
        dasar = Rectangle((x - 1, 0.5), 2, 0.25, color="gray")
        atap = Rectangle((x - 1, 2.8), 2, 0.6, color=warna)
        self.ax_anim.add_patch(dasar)
        self.ax_anim.add_patch(atap)
        kolom = [self.ax_anim.plot([], [], color="black", lw=3)[0] for _ in range(2)]
        return dasar, atap, kolom

    @staticmethod
    def geser_gedung(g, x_bawah, x_atas):
        dasar, atap, kolom = g
        dasar.set_x(x_bawah - 1)
        atap.set_x(x_atas - 1)
        for garis, s in zip(kolom, (-0.8, 0.8)):
            garis.set_data([x_bawah + s, x_atas + s], [0.75, 2.8])

    def siapkan_animasi(self):
        ax = self.ax_anim
        ax.clear()
        ax.set_xlim(-5, 5)
        ax.set_ylim(0, 6.3)
        ax.set_xticks([])
        ax.set_yticks([])
        if self.mode == "GHS":
            ax.set_title("Model pegas horizontal = lantai bangunan (simpangan diperbesar)")
            ax.add_patch(Rectangle((-4.6, 4.2), 0.3, 1.6, color="gray"))
            ax.plot([-4.3, 4.5], [4.4, 4.4], color="black", lw=1)
            ax.axvline(0, color="gray", ls="--", lw=0.8)
            self.l_pegas = ax.plot([], [], color="tab:blue", lw=1.8)[0]
            self.massa = Rectangle((-0.6, 4.4), 1.2, 1.0, color="tab:orange")
            ax.add_patch(self.massa)
            self.g1 = self.gedung(0, "tab:orange")
        else:
            ax.set_title("Uji gempa (simpangan diperbesar)")
            self.g1 = self.gedung(-2.3, "tab:red")
            self.g2 = self.gedung(2.3, "tab:blue")
            self.iso = [ax.plot([], [], color="tab:green", lw=6)[0] for _ in range(2)]
            self.tanah = [ax.plot([], [], color="saddlebrown", lw=5)[0] for _ in range(2)]
            ax.text(-2.3, 4.2, "Bangunan biasa", ha="center")
            ax.text(2.3, 4.2, "Dengan base isolator", ha="center")
            puncak = max(np.abs(self.u1).max(), np.abs(self.u2).max(),
                         np.abs(self.xg).max())
            self.skala = 0.9 / puncak

    def perbarui(self, _):
        i = int(self.frame / self.FPS / DT) % len(self.t)
        if self.mode == "GHS":
            x = self.x[i] * 100 * (2.0 / 15)     # 15 cm = 2 satuan gambar
            self.massa.set_x(x - 0.6)
            self.l_pegas.set_data(*self.pegas(-4.3, x - 0.6, 4.9))
            self.geser_gedung(self.g1, 0, x)
        else:
            s = self.skala
            xg = self.xg[i] * s
            # bangunan biasa: pondasi ikut tanah
            self.geser_gedung(self.g1, -2.3 + xg, -2.3 + xg + self.u1[i] * s)
            # isolator: deformasi terjadi di bantalan, gedung bergerak utuh
            atas = 2.3 + xg + self.u2[i] * s
            self.geser_gedung(self.g2, atas, atas)
            self.g2[0].set_y(0.75)
            for garis in self.g2[2]:
                garis.set_ydata([1.0, 2.8])
            for garis, d in zip(self.iso, (-0.7, 0.7)):
                garis.set_data([2.3 + xg + d, atas + d], [0.45, 0.75])
            for garis, pusat in zip(self.tanah, (-2.3, 2.3)):
                garis.set_data([pusat + xg - 1.4, pusat + xg + 1.4], [0.4, 0.4])
        for g in self.garis:
            g.set_xdata([self.t[i]] * 2)
        if self.jalan:
            self.frame += 1
        return []


if __name__ == "__main__":
    if "--uji" in sys.argv:
        cetak_uji()
    else:
        sim = Simulasi()
        plt.show()
