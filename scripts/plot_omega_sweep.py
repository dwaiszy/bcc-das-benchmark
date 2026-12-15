# Appendix figure: effect of arc size omega at k=4096. Values from Table (tab:whir-omega).
# Usage: python3 scripts/plot_omega_sweep.py <out.pdf>
import sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

out = sys.argv[1]
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'Times', 'STIXGeneral'],
                     'mathtext.fontset': 'stix', 'font.size': 7, 'axes.linewidth': 0.5,
                     'xtick.major.width': 0.5, 'ytick.major.width': 0.5})
RED, ORANGE = '#c62828', '#14407a'   # BCC red, FRIDA dark blue
om = [8, 16, 32]
per_lc = [287.1, 232.8, 214.0]; frida_lc = 66.42
rep_kib = [0.375, 0.75, 1.50]; frida_rep = 64.0

fig, axes = plt.subplots(1, 2, figsize=(3.4, 1.45))
def style(ax, title, ysc, yt, ylim, ylab):
    ax.set_xscale('log', base=2); ax.set_yscale(ysc)
    ax.xaxis.set_major_locator(FixedLocator(om)); ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{int(round(v))}'))
    ax.xaxis.set_minor_locator(NullLocator()); ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_locator(FixedLocator(yt)); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    ax.set_ylim(*ylim); ax.set_xlim(6.5, 39)
    ax.set_title(title, fontsize=7, pad=3); ax.set_xlabel(r'arc size $\omega$', labelpad=1)
    ax.tick_params(labelsize=6.3, pad=1.5, length=2)
    ax.grid(True, axis='y', lw=0.3, color='0.88')
    for s in ('top', 'right'): ax.spines[s].set_visible(False)

a, b = axes
a.plot(om, per_lc, color=RED, marker='o', ms=3, lw=1.2)
a.plot(om, [frida_lc]*3, color=ORANGE, marker='^', ms=3.6, lw=1.2, mfc='white')
a.text(38, frida_lc + 8, 'FRIDA', color=ORANGE, fontsize=6.3, ha='right')
style(a, '(a) Download per LC (KiB)', 'linear', [0, 100, 200, 300], (0, 320), '')
b.plot(om, rep_kib, color=RED, marker='o', ms=3, lw=1.2)
b.plot(om, [frida_rep]*3, color=ORANGE, marker='^', ms=3.6, lw=1.2, mfc='white')
b.text(38, frida_rep * 1.35, 'FRIDA', color=ORANGE, fontsize=6.3, ha='right')
style(b, '(b) Repair download (KiB)', 'log', [0.5, 2, 8, 32], (0.25, 150), '')
fig.subplots_adjust(left=0.1, right=0.99, bottom=0.25, top=0.86, wspace=0.32)
fig.savefig(out)
