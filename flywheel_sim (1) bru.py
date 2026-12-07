"""Simulasi flywheel + motor DC (Maxon RE 40, part 148867) - versi 2
Model orde-1 (induktansi diabaikan):
    (I_fw + I_r) dw/dt = (Kt/R)(V - Ke*w) - b*w
Solusi analitik: w(t) = w_ss (1 - exp(-t/tau)),  t90 = tau*ln(10)

Keluaran:
  flywheel.csv   : t, omega, rpm, Ek tiap kasus (4 geometri x 4 tegangan)
  ringkasan.csv  : tau, t90, w_ss, rpm_ss, Ek_ss tiap kasus
  verifikasi.txt : uji konvergensi dt, uji energi, cek konstanta waktu motor
  sensitivitas.csv : variasi R, b, I_rotor +-20%
"""
import csv, math
import numpy as np
from scipy.integrate import solve_ivp

# ---- DATA FLYWHEEL (tabel kelompok) ----
FLYWHEELS = {"Cakram": 0.001700248, "Cakram_diantara": 0.0015654224,
             "Silinder": 0.0015044095, "Silinder_diantara": 0.0017033074}
VOLTAGES = [11, 12, 13, 14]

# ---- PARAMETER MOTOR: maxon RE 40, part 148867 (datasheet maxongroup.com) ----
R   = 0.299                      # ohm        (terminal resistance)
Kt  = 0.0302                     # N.m/A      (30.2 mNm/A)
Ke  = 60 / (2 * math.pi * 317)   # V.s/rad    (speed constant 317 rpm/V)
I_r = 142e-7                     # kg.m^2     (142 g.cm^2)
I0, n0 = 0.137, 7580             # no-load current (A) dan speed (rpm) pada 24 V
b   = Kt * I0 / (n0 * 2 * math.pi / 60)   # = 5.21e-6 N.m.s/rad

T_END, DT = 6.0, 0.01
trapz = getattr(np, "trapezoid", None) or np.trapz   # kompatibel numpy lama dan baru

def konstanta(I_fw, V, R=R, b=b, I_r=I_r):
    k = Kt * Ke / R + b
    return (Kt / R) * V / k, (I_fw + I_r) / k          # w_ss, tau

def simulasi_scipy(I_fw, V, t):
    I = I_fw + I_r
    f = lambda tt, y: [((Kt / R) * (V - Ke * y[0]) - b * y[0]) / I]
    return solve_ivp(f, (0, t[-1]), [0.0], t_eval=t, rtol=1e-10, atol=1e-12).y[0]

def rk4(I_fw, V, dt, T):
    I = I_fw + I_r
    f = lambda w: ((Kt / R) * (V - Ke * w) - b * w) / I
    w = 0.0
    for _ in range(int(round(T / dt))):
        k1 = f(w); k2 = f(w + dt*k1/2); k3 = f(w + dt*k2/2); k4 = f(w + dt*k3)
        w += dt * (k1 + 2*k2 + 2*k3 + k4) / 6
    return w

# ================= 1. SIMULASI UTAMA =================
t = np.linspace(0, T_END, int(T_END / DT) + 1)
rows, ring = [], []
for nama, I_fw in FLYWHEELS.items():
    for V in VOLTAGES:
        w_num = simulasi_scipy(I_fw, V, t)
        w_ss, tau = konstanta(I_fw, V)
        w_ana = w_ss * (1 - np.exp(-t / tau))
        rpm, Ek = w_num * 60 / (2 * math.pi), 0.5 * I_fw * w_num**2
        rows += [[nama, V, a, c, d, e, f] for a, c, d, e, f in zip(t, w_num, w_ana, rpm, Ek)]
        ring.append([nama, I_fw, V, tau, tau * math.log(10), w_ss, w_ss * 60 / (2*math.pi),
                     0.5 * I_fw * w_ss**2, np.max(np.abs(w_num - w_ana))])
with open("flywheel.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["geometri", "V", "t", "omega_num", "omega_ana", "rpm", "Ek"]); w.writerows(rows)
with open("ringkasan.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["geometri", "I_fw", "V", "tau_s", "t90_s", "w_ss", "rpm_ss", "Ek_ss_J", "maxerr_rad_s"]); w.writerows(ring)

# ================= 2. VERIFIKASI =================
log = []
# (a) konstanta waktu mekanik motor vs datasheet (4.67 ms)
tm = I_r * R / (Kt * Ke)
log.append(f"(a) Konstanta waktu mekanik motor = {tm*1000:.2f} ms  (datasheet: 4.67 ms)")
# (b) konvergensi dt (RK4 vs analitik, Cakram 12 V, t = 1 s)
I_fw, V, T = FLYWHEELS["Cakram"], 12, 1.0
w_ss, tau = konstanta(I_fw, V); w_ex = w_ss * (1 - math.exp(-T / tau))
log.append("(b) Konvergensi dt (Cakram, 12 V, t = 1 s): dt, galat |w_RK4 - w_analitik|")
prev = None
for dt in (0.1, 0.05, 0.025, 0.0125):
    err = abs(rk4(I_fw, V, dt, T) - w_ex)
    rasio = f"  rasio {prev/err:.1f}" if prev else ""
    log.append(f"    dt = {dt:<7} galat = {err:.3e}{rasio}"); prev = err
log.append("    (RK4 orde-4: rasio galat mendekati 16 saat dt dibagi dua)")
# (c) kekekalan energi: energi listrik masuk = rugi tembaga + rugi gesekan + Ek total
dt = 0.0005; tt = np.arange(0, 6 + dt, dt); I = I_fw + I_r
w_ = simulasi_scipy(I_fw, V, tt); i_ = (V - Ke * w_) / R
E_in = trapz(V * i_, tt); E_cu = trapz(R * i_**2, tt)
E_fr = trapz(b * w_**2, tt); E_k = 0.5 * I * w_[-1]**2
sisa = E_in - (E_cu + E_fr + E_k)
log.append(f"(c) Energi (Cakram, 12 V, 6 s): masuk = {E_in:.3f} J; rugi tembaga = {E_cu:.3f} J; "
           f"rugi gesekan = {E_fr:.4f} J; Ek total = {E_k:.3f} J; selisih = {sisa:.2e} J ({abs(sisa)/E_in*100:.4f}%)")
# (d) induktansi dapat diabaikan?
log.append(f"(d) L/R = {0.0824e-3/R*1000:.3f} ms  vs  tau = {tau:.3f} s  -> induktansi diabaikan")
open("verifikasi.txt", "w").write("\n".join(log) + "\n")

# ================= 3. SENSITIVITAS (+-20%, Cakram 12 V) =================
sens = []
w0, t0 = konstanta(I_fw, 12)
for nama, kw in (("R", "R"), ("b", "b"), ("I_rotor", "I_r")):
    for fak in (0.8, 1.0, 1.2):
        base = {"R": R, "b": b, "I_r": I_r}; base[kw] *= fak
        ws, ta = konstanta(I_fw, 12, **base)
        sens.append([nama, fak, ws, ta, ta * math.log(10), 0.5 * I_fw * ws**2])
with open("sensitivitas.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["parameter", "faktor", "w_ss", "tau_s", "t90_s", "Ek_ss_J"]); w.writerows(sens)

# ================= CETAK =================
print(f"b = {b:.3e} N.m.s/rad   Ke = {Ke:.5f} V.s/rad")
print(f"{'geometri':18s}{'V':>3s} {'tau(s)':>7s} {'t90(s)':>7s} {'w_ss':>7s} {'RPM':>6s} {'Ek(J)':>7s}")
for r in ring:
    print(f"{r[0]:18s}{r[2]:3d} {r[3]:7.3f} {r[4]:7.3f} {r[5]:7.1f} {r[6]:6.0f} {r[7]:7.1f}")
print("\n" + "\n".join(log))
print("\nSensitivitas (Cakram 12 V):")
for s in sens: print(f"  {s[0]:8s} x{s[1]:.1f}: w_ss={s[2]:.1f}  tau={s[3]:.3f}  Ek={s[5]:.1f}")
print("\nTersimpan: flywheel.csv, ringkasan.csv, verifikasi.txt, sensitivitas.csv")
