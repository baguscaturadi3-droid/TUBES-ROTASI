"""Menyiapkan data untuk Gnuplot dari flywheel.csv dan ringkasan.csv
Jalankan SETELAH flywheel_sim.py. Hasil: folder gp/ berisi file .dat tanpa judul kolom
(baris yang diawali # diabaikan Gnuplot)."""
import csv, os

os.makedirs("gp", exist_ok=True)
data = {}
with open("flywheel.csv") as f:
    for r in csv.DictReader(f):
        data.setdefault((r["geometri"], int(r["V"])), []).append(
            (float(r["t"]), float(r["omega_num"]), float(r["omega_ana"]), float(r["rpm"]), float(r["Ek"])))
for (g, V), rows in data.items():
    with open(f"gp/{g}_{V}.dat", "w") as o:
        o.write("# t(s)  omega_num(rad/s)  omega_ana(rad/s)  rpm  Ek(J)\n")
        for r in rows: o.write("%.4f %.6f %.6f %.4f %.6f\n" % r)

ring = list(csv.DictReader(open("ringkasan.csv")))
geos = list(dict.fromkeys(r["geometri"] for r in ring))
with open("gp/Ek_V.dat", "w") as o:            # kolom: V, lalu Ek_ss tiap geometri
    o.write("# V  " + "  ".join(geos) + "  (Ek_ss dalam J)\n")
    for V in sorted({int(r["V"]) for r in ring}):
        vals = [next(r["Ek_ss_J"] for r in ring if r["geometri"] == g and int(r["V"]) == V) for g in geos]
        o.write(f"{V} " + " ".join("%.4f" % float(v) for v in vals) + "\n")
with open("gp/tau_I.dat", "w") as o:           # kolom: I, tau, nama geometri
    o.write("# I(kg.m2)  tau(s)  geometri\n")
    for g in geos:
        r = next(r for r in ring if r["geometri"] == g and int(r["V"]) == 12)
        o.write("%.9f %.5f %s\n" % (float(r["I_fw"]), float(r["tau_s"]), g))
print("Selesai: folder gp/ berisi", len(os.listdir("gp")), "file")
