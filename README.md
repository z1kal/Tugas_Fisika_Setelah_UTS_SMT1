# Tugas_Fisika_Setelah_UTS_SMT1
# Simulasi Gerak Harmonik Sederhana pada Pegas Horizontal: Penerapan pada Bangunan saat Gempa

Tugas Fisika 1A (Simulasi Gerak Osilasi). Program simulasi interaktif dengan Python (NumPy dan Matplotlib).

Lantai bangunan dimodelkan sebagai **massa** dan kolomnya sebagai **pegas horizontal**. Program ini mensimulasikan gerak harmonik sederhana (GHS), lalu memakainya untuk melihat **resonansi** dan manfaat **base isolator** (peredam dasar) saat gempa.

## Fitur

- Animasi pegas horizontal dan bangunan (simpangan diperbesar agar terlihat).
- Slider interaktif: massa (m), konstanta pegas (k), amplitudo (A), fase awal, redaman, periode gempa, dan amplitudo tanah.
- Grafik terhadap waktu: simpangan, kecepatan, percepatan, dan energi (Ek, Ep, Em).
- Perhitungan otomatis: ω, periode, frekuensi, kecepatan dan percepatan maksimum, energi.
- Perbandingan hasil simulasi dengan hasil teori (galat periode ditampilkan langsung).
- Mode **Gempa**: bangunan biasa dibandingkan dengan bangunan berisolator.
- Mode pengujian otomatis (`--uji`) yang mencetak tabel variasi parameter.

## Dasar Teori

| Besaran | Persamaan |
|---|---|
| Simpangan | x(t) = A cos(ωt + φ) |
| Kecepatan | v(t) = −Aω sin(ωt + φ) |
| Percepatan | a(t) = −ω²x(t) |
| Frekuensi sudut | ω = √(k/m) |
| Periode | T = 2π√(m/k) |
| Energi mekanik | E = ½kA² |

Untuk gempa, getaran tanah dimodelkan sebagai x_g = A_g sin(ω_g t). Simpangan lantai relatif terhadap tanah (u) memenuhi:

```
u'' + 2ζω_n u' + ω_n² u = −x_g''
```

Resonansi terjadi ketika periode gempa mendekati periode alami bangunan.

## Cara Menjalankan

Syarat: Python 3 dan library NumPy dan Matplotlib.

```bash
pip install numpy matplotlib
python simulasi_gempa_ghs.py
```

Di Windows, bila `pip` tidak dikenali, gunakan:

```bash
python -m pip install numpy matplotlib
```

Untuk menampilkan tabel hasil pengujian di terminal:

```bash
python simulasi_gempa_ghs.py --uji
```

Jalankan di VS Code, PyCharm, Spyder, atau terminal. Hindari Google Colab dan Jupyter, karena slider dan animasi tidak berjalan interaktif di sana.

## Cara Menggunakan

1. Pilih mode **GHS** atau **Gempa** di kanan bawah.
2. Geser slider untuk mengubah parameter, lalu lepas. Grafik dan perhitungan diperbarui otomatis.
3. Tombol **Jeda** dan **Ulang** mengatur animasi.

## Contoh Hasil

Nilai dasar: m = 100 ton, k = 10 MN/m, A = 5 cm, sehingga ω = 10 rad/s dan T = 0,628 s.

| Parameter diubah | Hasil |
|---|---|
| m: 50 → 200 ton | T: 0,444 → 0,889 s |
| k: 5 → 20 MN/m | T: 0,889 → 0,444 s |
| A: 2 → 10 cm | T tetap, energi 2 → 50 kJ |
| φ: 0° → 90° | T dan energi tetap, hanya posisi awal berubah |

Uji gempa (tanah bergetar 5 cm, redaman bangunan 0,05):

| Periode gempa | Simpangan bangunan biasa | Dengan base isolator |
|---|---|---|
| 0,63 s (resonansi) | 50 cm | 5,3 cm |
| 2,5 s | 0,34 cm | 16,7 cm |

Galat periode simulasi terhadap teori di bawah 0,004%. Hasil mode gempa sesuai teori keadaan tunak.

## Keterbatasan

Model memakai bangunan satu lantai, pegas linear, dan gempa sinusoidal. Gempa nyata mengandung banyak frekuensi, dan bangunan dengan simpangan besar sudah tidak linear. Hasil di sini menunjukkan kecenderungan fisika, bukan dasar desain struktur.

## Struktur Repositori

```
simulasi_gempa_ghs.py          # source code program
Laporan Simulasi GHS Gempa.pdf # laporan lengkap
README.md
```

## Anggota Kelompok

- Nama 1 (NIM)
- Nama 2 (NIM)
- Nama 3 (NIM)

Video demonstrasi: (isi tautan video)
