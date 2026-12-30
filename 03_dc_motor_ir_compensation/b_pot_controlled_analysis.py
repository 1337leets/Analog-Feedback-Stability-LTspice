# Run b_pot_controlled.asc and b_pot_controlled_ac.asc in LTspice first, then: python b_pot_controlled_analysis.py
# 1) speed for five pot settings  2) root locus for K = 0 ... 1.3  3) Bode plot of L(jw) = K*Y(jw)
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

R, La, ke, J, B, Rs = 1.01, 2e-3, 0.05, 100e-6, 10e-6, 0.01
A = [0, 0.41, 0.738, 0.82, 0.861]; KK = [10 * Rs * 10e3 * a / 820 for a in A]
colors = ['#1971c2', '#2b8a3e', '#f59f00', '#e8590c', '#c92a2a']
Klimit = R + La * B / J
def Y(s): return (J * s + B) / ((La * s + R) * (J * s + B) + ke * ke)      # Ia / Vdrv

fig = plt.figure(figsize=(15, 10)); gs = fig.add_gridspec(2, 2)
# --- 1) time domain ---
d = readraw('b_pot_controlled.raw'); t = np.abs(d['t'])
segs = np.split(np.arange(len(t)), np.where(np.diff(t) < 0)[0] + 1); assert len(segs) == 5
a0 = fig.add_subplot(gs[0, 0])
print('pot a   K (ohm)   speed before  speed after')
for k in range(5):
    ix = segs[k]; tt = t[ix]; w = d['V(w)'][ix] * 60 / (2 * np.pi)
    a0.plot(tt, w, color=colors[k], lw=1.5 if k in (2, 4) else 1.0, label=f'a = {A[k]}  (K = {KK[k]:.2f} ohm)')
    w1 = w[(tt > .9) & (tt < 1)].mean(); w2 = w[(tt > 2.3) & (tt < 2.5)]
    print(f'{A[k]:5.3f}  {KK[k]:6.3f}   {w1:7.0f}   {w2.mean():7.0f} (min {w2.min():.0f} max {w2.max():.0f})')
a0.axvline(1, color='0.5', ls=':', lw=1)
a0.set_title('Speed for each pot setting (0.2 N.m load at t = 1 s)'); a0.set_xlabel('time (s)'); a0.set_ylabel('rpm')
a0.set_xlim(0.8, 2.5); a0.set_ylim(3000, 6500); a0.legend(fontsize=8, loc='upper left', ncol=2); a0.grid(alpha=0.25)

# --- 2) root locus ---
a1 = fig.add_subplot(gs[0, 1])
Ks = np.linspace(0, 1.3, 2601)
roots = np.array([np.sort_complex(np.roots([La * J, (R - K) * J + La * B, (R - K) * B + ke * ke])) for K in Ks])
for i in range(2): a1.plot(roots[:, i].real, roots[:, i].imag, color='0.35', lw=1.2)
a1.plot(roots[:, 0].real, -roots[:, 0].imag, color='0.35', lw=1.2)
for k, K in enumerate(KK):
    r = np.roots([La * J, (R - K) * J + La * B, (R - K) * B + ke * ke])
    a1.plot(r.real, r.imag, 'o', color=colors[k], ms=7, label=f'K = {K:.2f}')
a1.plot(roots[0].real, roots[0].imag, 'x', color='k', ms=9, mew=2, label='K = 0 (open-loop poles)')
rs = np.roots([La * J, (R - Klimit) * J + La * B, (R - Klimit) * B + ke * ke])
a1.axvline(0, color='k', lw=0.8); a1.axvspan(0, 120, color='#c92a2a', alpha=0.06)
a1.annotate(f'crosses the imaginary axis\nK = {Klimit:.4f}, w = {abs(rs[0].imag):.0f} rad/s', (0, abs(rs[0].imag)), (-420, 60), fontsize=8, arrowprops=dict(arrowstyle='->', color='0.4'))
a1.text(10, -140, 'unstable\nregion', color='#c92a2a', fontsize=9)
a1.set_xlim(-1100, 120); a1.set_ylim(-160, 160)
a1.set_title('Root locus for K = 0 ... 1.3 ohm (positive feedback: 0 degree locus)'); a1.set_xlabel('real part (1/s)'); a1.set_ylabel('imaginary part (rad/s)')
a1.legend(fontsize=8, loc='lower left'); a1.grid(alpha=0.25)

# --- 3) Bode ---
ac = readraw('b_pot_controlled_ac.raw'); f = np.abs(ac['frequency'])
Ysim = (ac['V(sh)'] / Rs) / ac['V(drv)']
fh = np.logspace(0, 3, 2000); Yh = Y(2j * np.pi * fh)
a2 = fig.add_subplot(gs[1, 0]); a3 = fig.add_subplot(gs[1, 1])
for k, K in enumerate(KK[1:], 1):
    a2.semilogx(fh, 20 * np.log10(K * abs(Yh)), color=colors[k], lw=1.4, label=f'K = {K:.2f}')
a2.semilogx(f[::12], 20 * np.log10(KK[4] * abs(Ysim[::12])), 'k.', ms=3, label='LTspice AC (K = 1.05)')
a2.axhline(0, color='k', lw=0.8)
fn = np.sqrt(ke * ke / (La * J)) / (2 * np.pi)
a2.axvline(fn, color='0.5', ls=':', lw=1); a2.text(fn * 1.05, -42, f'{fn:.1f} Hz', fontsize=8, color='0.4')
a2.set_title('Loop gain |L(jw)| = K x |Ia / Vdrv|'); a2.set_ylabel('dB'); a2.set_xlabel('frequency (Hz)')
a2.set_ylim(-45, 5); a2.legend(fontsize=8, loc='lower right'); a2.grid(alpha=0.25, which='both')
a3.semilogx(fh, np.degrees(np.angle(Yh)), color='k', lw=1.4, label='model')
a3.semilogx(f[::12], np.degrees(np.angle(Ysim[::12])), 'r.', ms=3, label='LTspice AC')
a3.axhline(0, color='#c92a2a', lw=0.8); a3.axvline(fn, color='0.5', ls=':', lw=1)
a3.set_title('Phase (K adds none): with positive feedback the critical point is at 0 degrees'); a3.set_ylabel('degrees'); a3.set_xlabel('frequency (Hz)')
a3.set_ylim(-100, 100); a3.legend(fontsize=8); a3.grid(alpha=0.25, which='both')
fig.tight_layout(); fig.savefig(os.path.join(IMG, 'motor_pot_root_locus_bode.png'), dpi=110)
k = np.argmax(abs(Yh)); print(f'|Y| peak = {abs(Yh[k]):.4f} S  (1/R = {1/R:.4f} S) at {fh[k]:.2f} Hz, phase {np.degrees(np.angle(Yh[k])):+.2f} degrees')
print(f'largest difference between LTspice AC and the model: {np.max(abs(abs(Ysim) - abs(Y(2j*np.pi*f))) / abs(Y(2j*np.pi*f))) * 100:.2f} %')
print('wrote images/motor_pot_root_locus_bode.png')
