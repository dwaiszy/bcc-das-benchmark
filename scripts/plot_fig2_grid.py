# Fig. 2 (one row, five panels): BCC+WHIR-JB (omega=16) vs FRIDA as k grows.
# Input: results/fixed_omega16_vs_frida_tuned.csv
# Usage: python3 scripts/plot_fig2_grid.py <csv> <out.pdf>
import csv, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

src, out = sys.argv[1], sys.argv[2]
rows = list(csv.DictReader(open(src)))
bcc = sorted([r for r in rows if r['omega'] == '16'], key=lambda r: int(r['k']))
fri = sorted([r for r in rows if r['series'] == 'FRIDA'], key=lambda r: int(r['k']))

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'Times', 'STIXGeneral'],
                     'mathtext.fontset': 'stix', 'font.size': 7, 'axes.linewidth': 0.5,
                     'xtick.major.width': 0.5, 'ytick.major.width': 0.5})
BLUE, ORANGE = '#0b6fa4', '#b8590f'
panels = [  # column, title, scale factor, y scale, y ticks
    ('prover_ms', 'Prover (ms)', 1, 'log', [1, 10, 100, 1000]),
    ('verify_ms', 'LC verification (ms)', 1, 'log', [0.1, 1, 10]),
    ('repair_ms', 'Local repair (ms)', 1, 'log', [1, 10, 100]),
    ('proof_bytes', 'Proof per sample (KiB)', 1 / 1024, 'linear', [0, 0.5, 1, 1.5, 2]),
    ('per_client_kib', 'Download per LC (KiB)', 1, 'log', [4, 16, 64, 256]),
]
ks = [64, 256, 1024, 4096]
fig, axes = plt.subplots(1, 5, figsize=(7.16, 1.55))
for ax, (col, title, f, ysc, yt) in zip(axes.flat, panels):
    ax.plot(ks, [float(r[col]) * f for r in bcc], color=BLUE, marker='o', ms=3.2, lw=1.2,
            label=r'BCC+WHIR-JB ($\omega=16$)')
    ax.plot(ks, [float(r[col]) * f for r in fri], color=ORANGE, marker='s', ms=3.2, lw=1.2, ls='--',
            mfc='white', label='FRIDA (global RS for decoding)')
    ax.set_xscale('log', base=2); ax.set_yscale(ysc)
    ax.xaxis.set_major_locator(FixedLocator(ks))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: {64: '64', 256: '256', 1024: '1K', 4096: '4K'}.get(int(round(v)), '')))
    ax.xaxis.set_minor_locator(NullLocator()); ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_locator(FixedLocator(yt)); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    if ysc == 'linear': ax.set_ylim(0, 2.0)
    if col in ('repair_ms', 'reconstruct_one_node_ms'): ax.set_ylim(1, 300)
    ax.set_title(title, fontsize=7.5, pad=3); ax.set_xlabel('$k$', labelpad=1)
    ax.tick_params(labelsize=6.5, pad=1.5, length=2)
    ax.grid(True, axis='y', lw=0.3, color='0.88')
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=2, frameon=False, fontsize=7, bbox_to_anchor=(0.5, 0.0), columnspacing=3)
fig.tight_layout(pad=0.2, w_pad=1.0, rect=(0, 0.13, 1, 1))
fig.savefig(out, bbox_inches='tight', pad_inches=0.02)
