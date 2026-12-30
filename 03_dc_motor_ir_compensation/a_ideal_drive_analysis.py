# Run a_ideal_drive.asc in LTspice first, then: python a_ideal_drive_analysis.py
# Speed, current and drive voltage for five values of K; damping ratio and poles from the model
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

KL = [0, 0.5, 0.9, 1.0, 1.05]
R, La, ke, J, B, Rs = 1.01, 2e-3, 0.05, 100e-6, 10e-6, 0.01
colors = ['#1971c2', '#2b8a3e', '#f59f00', '#e8590c', '#c92a2a']
d = readraw('a_ideal_drive.raw'); t = np.abs(d['t'])
segs = np.split(np.arange(len(t)), np.where(np.diff(t) < 0)[0] + 1); assert len(segs) == 5

print('  K    zeta   poles (1/s)               speed before  speed after  change   Ia after')
for k, K in enumerate(KL):
    roots = np.roots([La * J, (R - K) * J + La * B, (R - K) * B + ke * ke])
    zeta = ((R - K) * J + La * B) / (2 * np.sqrt(La * J * ((R - K) * B + ke * ke)))
    ix = segs[k]; tt = t[ix]; w = d['V(w)'][ix]; ia = d['V(sh)'][ix] / Rs
    w1 = w[(tt > 0.9) & (tt < 1.0)].mean(); w2 = w[(tt > 2.3) & (tt < 2.5)]; i2 = ia[(tt > 2.3) & (tt < 2.5)]
    s2 = f'{w2.mean():7.1f}' if w2.std() < 1 else f'{w2.min():.0f}..{w2.max():.0f}'
    print(f'{K:4.2f}  {zeta:+.3f}  {roots[0]:.1f}   {w1:7.1f}   {s2:>10s}   {(w2.mean()-w1)/w1*100:+5.1f}%   {i2.mean():5.2f} A (std {i2.std():.2f})')

fig, ax = plt.subplots(3, 1, figsize=(12, 10), sharex=True)
for k, K in enumerate(KL):
    ix = segs[k]; tt = t[ix]
    lw = 1.6 if K in (0.9, 1.05) else 1.1
    ax[0].plot(tt, d['V(w)'][ix] * 60 / (2 * np.pi), color=colors[k], lw=lw, label=f'K = {K}')
    ax[1].plot(tt, d['V(sh)'][ix] / Rs, color=colors[k], lw=lw)
    ax[2].plot(tt, d['V(drv)'][ix], color=colors[k], lw=lw)
ax[0].set_ylabel('speed (rpm)'); ax[0].set_ylim(3000, 6500); ax[0].legend(ncol=5, fontsize=9, loc='upper left')
ax[0].set_title('DC motor with IR compensation: 0.2 N.m load applied at t = 1 s (R = Ra + Rs = 1.01 ohm, limit K = 1.0102)')
ax[1].set_ylabel('armature current (A)'); ax[1].set_ylim(-30, 35)
ax[2].set_ylabel('drive voltage (V)'); ax[2].set_xlabel('time (s)'); ax[2].set_ylim(-2, 50)
for a in ax: a.grid(alpha=0.25); a.axvline(1.0, color='0.5', ls=':', lw=1)
ax[0].text(1.01, 3100, 'load applied', fontsize=8, color='0.4')
fig.tight_layout(); fig.savefig(os.path.join(IMG, 'motor_ideal_drive.png'), dpi=110)
print('wrote images/motor_ideal_drive.png')
