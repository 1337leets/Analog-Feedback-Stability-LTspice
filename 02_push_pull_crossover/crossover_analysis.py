# Run push_pull_crossover.asc in LTspice first, then: python crossover_analysis.py
# Output waveforms, transfer curve near zero, harmonics and THD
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
    dt = np.dtype([('t', '<f8')] + [(n, '<f4') for n in names[1:]])
    return np.frombuffer(data, dt, count=npnt)

d = readraw('push_pull_crossover.raw'); t = np.abs(d['t'])
tu = np.arange(2e-3, 6e-3, 1e-7)                     # 4 full periods, uniform time step
vin = np.interp(tu, t, d['V(vin)'])
names = {'o1': 'class B', 'o2': 'class AB (diodes)', 'o3': 'class B inside an op-amp loop'}
colors = {'o1': '#c92a2a', 'o2': '#1971c2', 'o3': '#2b8a3e'}
res = {}
for k in names:
    v = np.interp(tu, t, d[f'V({k})'])
    X = np.abs(np.fft.rfft(v)) / len(v) * 2; f = np.fft.rfftfreq(len(v), 1e-7)
    h = [X[np.argmin(abs(f - n * 1e3))] for n in range(1, 31)]
    thd = np.sqrt(np.sum(np.square(h[1:]))) / h[0] * 100
    res[k] = (v, thd, h[0])
    print(f'{names[k]:30s} THD = {thd:6.3f} %   fundamental = {h[0]:.3f} V peak (input 4 V)')

fig, ax = plt.subplots(1, 3, figsize=(16, 5))
m = tu < 3e-3
ax[0].plot((tu[m] - 2e-3) * 1e3, vin[m], color='0.6', ls='--', lw=1, label='input')
for k in names: ax[0].plot((tu[m] - 2e-3) * 1e3, res[k][0][m], color=colors[k], lw=1.4, label=f'{names[k]}  (THD {res[k][1]:.2f} %)')
ax[0].set_title('Output (1 kHz, 4 V peak, 100 ohm)'); ax[0].set_xlabel('time (ms)'); ax[0].set_ylabel('V')
ax[0].legend(fontsize=8, loc='lower left'); ax[0].grid(alpha=0.25)
for k in names: ax[1].plot(vin, res[k][0], color=colors[k], lw=1.4, label=names[k])
ax[1].plot([-4, 4], [-4, 4], color='0.6', ls='--', lw=1, label='ideal (output = input)')
ax[1].set_xlim(-1.5, 1.5); ax[1].set_ylim(-1.5, 1.5)
ax[1].set_title('Transfer curve near zero'); ax[1].set_xlabel('input (V)'); ax[1].set_ylabel('output (V)')
ax[1].legend(fontsize=8, loc='upper left'); ax[1].grid(alpha=0.25)
x = np.arange(2, 11); w = 0.27
for i, k in enumerate(names):
    v, thd, h1 = res[k]
    vv = np.interp(tu, t, d[f'V({k})']); X = np.abs(np.fft.rfft(vv)) / len(vv) * 2; f = np.fft.rfftfreq(len(vv), 1e-7)
    hh = np.array([X[np.argmin(abs(f - n * 1e3))] for n in x])
    ax[2].bar(x + (i - 1) * w, 20 * np.log10(np.maximum(hh / h1, 1e-7)) + 120, w, bottom=-120, color=colors[k], label=names[k])
ax[2].set_title('Harmonics relative to the fundamental (dB)'); ax[2].set_xlabel('harmonic'); ax[2].set_ylabel('dB')
ax[2].set_ylim(-120, 0); ax[2].set_xticks(x); ax[2].legend(fontsize=8); ax[2].grid(alpha=0.25, axis='y')
fig.tight_layout(); fig.savefig(os.path.join(IMG, 'push_pull_crossover.png'), dpi=110)
print('wrote images/push_pull_crossover.png')
