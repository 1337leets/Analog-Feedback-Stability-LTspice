# Run tia_step.asc and tia_ac.asc in LTspice first, then: python tia_analysis.py
# Step response, transimpedance gain and the phase margin computed from the loop gain
import numpy as np, matplotlib
import os
HERE = os.path.dirname(os.path.abspath(__file__))
IMG = os.path.join(HERE, '..', 'images')
matplotlib.use('Agg'); import matplotlib.pyplot as plt

def readraw(fn):
    b = open(os.path.join(HERE, fn), 'rb').read(); key = 'Binary:\n'.encode('utf-16le'); i = b.find(key)
    h = b[:i].decode('utf-16le'); data = b[i + len(key):]
    nv = int(h.split('No. Variables:')[1].split()[0]); npnt = int(h.split('No. Points:')[1].split()[0])
    names = [l.split('\t')[2] for l in h.split('\nVariables:')[1].strip().split('\n')[:nv]]
    if 'complex' in h.split('Flags:')[1].split('\n')[0]:
        dt = np.dtype([(n, '<c16') for n in names])
    else:
        dt = np.dtype([('t', '<f8')] + [(n, '<f4') for n in names[1:]])
    return names, np.frombuffer(data, dt, count=npnt)

CF = [0.001e-12, 1e-12, 2e-12, 4e-12, 10e-12, 33e-12]
labels = ['no Cf', '1 pF', '2 pF', '4 pF (optimum)', '10 pF', '33 pF']
colors = ['#c92a2a', '#e8590c', '#f59f00', '#2b8a3e', '#1971c2', '#7048e8']

# --- loop gain and phase margin from the model ---
Rf, Cj, Rsh = 1e6, 100e-12, 100e6
def loop_gain(f, Cf):
    s = 2j * np.pi * f
    A = 1e5 / ((1 + s / (2 * np.pi * 10.0)) * (1 + s / (2 * np.pi * 2e6)))
    Zin = 1 / (1 / Rsh + s * Cj); Zf = 1 / (1 / Rf + s * Cf)
    return A * Zin / (Zin + Zf)
fh = np.logspace(2, 8, 200000)
PM = []
for Cf in CF:
    L = loop_gain(fh, Cf); k = np.argmin(abs(abs(L) - 1))
    PM.append((fh[k], 180 + np.degrees(np.angle(L[k]))))

# --- step response ---
_, d = readraw('tia_step.raw'); t = np.abs(d['t']); v = d['V(out)']
segs = np.split(np.arange(len(t)), np.where(np.diff(t) < 0)[0] + 1)
# --- AC ---
_, a = readraw('tia_ac.raw'); f = np.abs(a['frequency']); z = np.abs(a['V(out)'])
asegs = np.split(np.arange(len(f)), np.where(np.diff(f) < 0)[0] + 1)
assert len(segs) == len(asegs) == 6

print('Cf              PM(deg)  fc(kHz)  overshoot(%)  rise(us)  settle 1%(us)  peak(dB)  BW(kHz)')
meas = []
for k in range(6):
    ix = segs[k]; tt, vv = t[ix], v[ix]
    final = vv[(tt > 1.8e-3) & (tt < 2.0e-3)].mean(); base = vv[tt < 0.5e-3].mean()
    m = (tt > 0.5e-3) & (tt < 2.0e-3); tm, vm = tt[m], (vv[m] - base) / (final - base)
    overshoot = (vm.max() - 1) * 100
    t10 = tm[np.argmax(vm > 0.1)]; t90 = tm[np.argmax(vm > 0.9)]
    outside = np.where(abs(vm - 1) > 0.01)[0]; settle = tm[outside[-1]] - 0.5e-3 if len(outside) else 0
    ia = asegs[k]; zz = z[ia]; ff = f[ia]; z0 = zz[0]
    peak = 20 * np.log10(zz.max() / z0); bw = ff[np.argmax(zz < z0 / np.sqrt(2))]
    meas.append((overshoot, (t90 - t10) * 1e6, settle * 1e6, peak, bw / 1e3, base))
    print(f'{labels[k]:15s} {PM[k][1]:6.1f}   {PM[k][0]/1e3:6.1f}   {overshoot:6.1f}    {(t90-t10)*1e6:7.1f}     {settle*1e6:8.0f}     {peak:5.1f}    {bw/1e3:6.1f}')
print(f'dark current offset (output with no light): {meas[3][5]*1e3:.3f} mV  (1 nA x 1 MOhm = 1 mV)')

fig, ax = plt.subplots(1, 3, figsize=(16, 5.2), gridspec_kw={'width_ratios': [1.25, 1.25, 0.9]})
a0 = ax[0]
for k in range(6):
    ix = segs[k]; m = (t[ix] > 0.4e-3) & (t[ix] < 1.2e-3)
    a0.plot((t[ix][m] - 0.5e-3) * 1e6, v[ix][m], color=colors[k], lw=1.4 if k in (0, 3) else 1.0, label=labels[k])
a0.set_title('Step response: 1 uA of photocurrent switched on'); a0.set_xlabel('time (us)'); a0.set_ylabel('Vout (V)')
a0.set_ylim(-0.1, 2.1); a0.grid(alpha=0.25); a0.legend(fontsize=8, loc='upper right')
a1 = ax[1]
for k in range(6):
    ia = asegs[k]; a1.semilogx(f[ia], 20 * np.log10(z[ia] / 1e6), color=colors[k], lw=1.4 if k in (0, 3) else 1.0, label=labels[k])
a1.set_title('Transimpedance gain |Vout / Iph|  (0 dB = 1 MOhm)'); a1.set_xlabel('frequency (Hz)'); a1.set_ylabel('dB re 1 MOhm')
a1.set_xlim(100, 1e7); a1.set_ylim(-60, 40); a1.grid(alpha=0.25, which='both'); a1.legend(fontsize=8, loc='lower left')
a2 = ax[2]
x = np.arange(6)
a2.bar(x, [p[1] for p in PM], color=colors, width=0.6)
for i, p in enumerate(PM): a2.text(i, p[1] + 1.5, f'{p[1]:.0f} deg', ha='center', fontsize=8)
a2.set_xticks(x); a2.set_xticklabels(['none', '1p', '2p', '4p', '10p', '33p']); a2.set_xlabel('Cf')
a2.set_title('Phase margin (computed from the loop gain)'); a2.set_ylabel('degrees'); a2.set_ylim(0, 100); a2.grid(alpha=0.25, axis='y')
fig.tight_layout(); fig.savefig(os.path.join(IMG, 'tia_compensation.png'), dpi=110)
print('wrote images/tia_compensation.png')
