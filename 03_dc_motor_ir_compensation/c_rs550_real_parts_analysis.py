# Run c_rs550_real_parts.asc and c_rs550_real_parts_ac.asc in LTspice first, then: python c_rs550_real_parts_analysis.py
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
    if 'complex' in h.split('Flags:')[1].split('\n')[0]: dt = np.dtype([(n, '<c16') for n in names])
    else: dt = np.dtype([('t', '<f8')] + [(n, '<f4') for n in names[1:]])
    return np.frombuffer(data, dt, count=npnt)

Ra, La, ke, kt, Jr, B, Rs, RL = 0.1558, 150e-6, 5.822e-3, 5.845e-3, 8e-6, 4.338e-6, 0.01, 1.0
J, Bt = 2 * Jr, 2 * B
A = [0, 0.3, 0.525, 0.6, 0.656]; KK = [a * 10e3 / 37500 for a in A]
colors = ['#1971c2', '#2b8a3e', '#f59f00', '#e8590c', '#c92a2a']

def Amat(K):   # states: i1 (motor), w, i2 (generator); Vm = V0 + K*i1 (ideal power stage)
    return np.array([[(K - Ra - Rs) / La, -ke / La, 0], [kt / J, -Bt / J, -kt / J], [0, ke / La, -(Ra + RL) / La]])
def Y(s):      # i1 / Vm (K = 0)
    Am = Amat(0); Bv = np.array([1 / La, 0, 0])
    return np.array([np.linalg.solve(si * np.eye(3) - Am, Bv)[0] for si in s])
Ks = np.linspace(0, 0.3, 30001)
Kstar = next(K for K in Ks if np.linalg.eigvals(Amat(K)).real.max() > 0)

d = readraw('c_rs550_real_parts.raw'); t = np.abs(d['t'])
segs = np.split(np.arange(len(t)), np.where(np.diff(t) < 0)[0] + 1); assert len(segs) == 5
fig = plt.figure(figsize=(15, 10.5)); gs = fig.add_gridspec(2, 2)
a0 = fig.add_subplot(gs[0, 0]); a1 = fig.add_subplot(gs[0, 1])
print(f'K* (model, RL connected) = {Kstar:.4f} ohm -> pot a = {Kstar/0.26667:.3f}')
print('pot a   K      no-load rpm   loaded rpm      Ia loaded   Vm loaded  Q2 heat (W)')
for k in range(5):
    ix = segs[k]; tt = t[ix]; w = d['V(w)'][ix] * 60 / (2 * np.pi); ia = d['V(sh)'][ix] / Rs; vm = d['V(m)'][ix]
    pq = d['Ic(Q2)'][ix] * (15 - vm)
    m1 = (tt > .4) & (tt < .5); m2 = (tt > 1.3) & (tt < 1.5)
    w2 = w[m2]; s2 = f'{w2.mean():6.0f}' if w2.std() < 5 else f'{w2.min():.0f}..{w2.max():.0f}'
    print(f'{A[k]:5.3f}  {KK[k]:.3f}   {w[m1].mean():7.0f}   {s2:>12s}   {ia[m2].mean():5.2f} A   {vm[m2].mean():5.2f} V   {pq[m2].mean():5.1f}')
    a0.plot(tt, w, color=colors[k], lw=1.5 if k in (2, 4) else 1.0, label=f'pot {A[k]}  K = {KK[k]:.3f} ohm')
    a1.plot(tt, ia, color=colors[k], lw=1.5 if k in (2, 4) else 1.0)
for a in (a0, a1): a.axvline(0.5, color='0.5', ls=':', lw=1); a.grid(alpha=0.25); a.set_xlim(0.3, 1.5); a.set_xlabel('time (s)')
a0.set_title('RS-550 speed: generator load (1 ohm) connected at t = 0.5 s'); a0.set_ylabel('rpm'); a0.legend(fontsize=8, loc='lower left')
a1.set_title('Motor current (through the shunt Rs)'); a1.set_ylabel('A')

a2 = fig.add_subplot(gs[1, 0])
roots = np.array([np.sort_complex(np.linalg.eigvals(Amat(K))) for K in Ks])
for i in range(3): a2.plot(roots[:, i].real, roots[:, i].imag, color='0.35', lw=1)
for k, K in enumerate(KK):
    r = np.linalg.eigvals(Amat(K)); a2.plot(r.real, r.imag, 'o', color=colors[k], ms=7, label=f'K = {K:.3f}')
a2.axvline(0, color='k', lw=0.8); a2.axvspan(0, 200, color='#c92a2a', alpha=0.06)
a2.set_xlim(-1300, 150); a2.set_ylim(-200, 200)
a2.set_title(f'Root locus for K = 0 ... 0.3 ohm, limit K* = {Kstar:.4f} ohm\n(third pole at -14400, off the plot: generator circuit)', fontsize=10)
a2.set_xlabel('real part (1/s)'); a2.set_ylabel('imaginary part (rad/s)'); a2.legend(fontsize=8, loc='lower left'); a2.grid(alpha=0.25)

ac = readraw('c_rs550_real_parts_ac.raw'); f = np.abs(ac['frequency'])
Ysim = (ac['V(sh)'] / Rs) / ac['V(m)']
fh = np.logspace(0, 3, 1500); Yh = Y(2j * np.pi * fh)
a3 = fig.add_subplot(gs[1, 1]); a4 = a3.twinx()
a3.semilogx(fh, 20 * np.log10(abs(Yh) * Kstar), color='k', lw=1.5, label=f'|K* x Y|  (model)')
a3.semilogx(f[::10], 20 * np.log10(abs(Ysim[::10]) * Kstar), 'k.', ms=3, label='LTspice AC (real power stage)')
a4.semilogx(fh, np.degrees(np.angle(Yh)), color='#e8590c', lw=1.2, label='phase (right axis)')
a3.axhline(0, color='k', lw=0.6); a4.axhline(0, color='#e8590c', lw=0.6, ls='--')
a3.set_ylim(-30, 5); a4.set_ylim(-100, 100)
a3.set_title('Loop gain K* x Y(jw): 0 dB and 0 degrees at the same frequency'); a3.set_xlabel('frequency (Hz)'); a3.set_ylabel('dB'); a4.set_ylabel('degrees', color='#e8590c')
h1, l1 = a3.get_legend_handles_labels(); h2, l2 = a4.get_legend_handles_labels(); a3.legend(h1 + h2, l1 + l2, fontsize=8, loc='lower left'); a3.grid(alpha=0.25, which='both')
k = np.argmax(abs(Yh)); print(f'|Y| peak {abs(Yh[k]):.3f} S at {fh[k]:.1f} Hz, phase {np.degrees(np.angle(Yh[k])):+.1f}; 1/(Ra+Rs) = {1/(Ra+Rs):.3f} S')
ks = np.argmax(abs(Ysim)); print(f'LTspice AC peak {abs(Ysim[ks]):.3f} S at {f[ks]:.1f} Hz, phase {np.degrees(np.angle(Ysim[ks])):+.1f}')
fig.tight_layout(); fig.savefig(os.path.join(IMG, 'motor_rs550.png'), dpi=110); print('wrote images/motor_rs550.png')
