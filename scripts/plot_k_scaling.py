# Figure: BCC+WHIR-JB (fixed arc size omega, default 8; set OMEGA=16 for the paper) vs FRIDA as k grows.
# Input: fixed_omega_vs_frida*.csv or fixed_omega16_vs_frida_tuned.csv
import csv, sys, os
OMEGA = os.environ.get('OMEGA', '8')
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter
src, out = sys.argv[1], sys.argv[2]
rows = list(csv.DictReader(open(src)))
bcc = sorted([r for r in rows if r['omega'] == OMEGA], key=lambda r: int(r['k']))
fri = sorted([r for r in rows if r['series'] == 'FRIDA'], key=lambda r: int(r['k']))
plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'Times', 'STIXGeneral'],
                     'mathtext.fontset': 'stix', 'font.size': 7, 'axes.linewidth': 0.5,
                     'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4})
# Repair bandwidth = data a node downloads to repair one lost arc (BCC: 3*omega symbols; FRIDA: k), 16 B per
# Goldilocks^2 symbol, as in benchmarks/reconstruction.rs. The per-client
# download is reported in the tables; set PLOT_DOWNLOAD=1 to plot it instead of the repair bandwidth.
bw = ('per_client_kib', 'Per-client download (KiB)') if os.environ.get('PLOT_DOWNLOAD') == '1' else ('repair_symbols', 'Repair bandwidth (KiB)')
panels = [('proof_bytes', 'Proof per sample (KiB)'), bw, ('repair_ms', 'Local repair (ms)'),
          ('reconstruct_one_node_ms', r'Reconstruct $2\rho$, one node (ms)'),
          ('prover_ms', 'Prover (ms)'), ('verify_ms', 'LC verification (ms)')]
ks = [64, 256, 1024, 4096]
fig, axes = plt.subplots(1, 6, figsize=(7.16, 1.45))
def fmt(v, _):
    if v >= 1: return f'{v:g}'
    return f'{v:g}'
for ax, (col, title) in zip(axes, panels):
    for data, lab, c, m in ((bcc, 'BCC+WHIR-JB ($\\omega=' + OMEGA + '$)', '#2c6db5', 'o'), (fri, 'FRIDA', '#d0761f', 's')):
        ax.plot([int(r['k']) for r in data], [float(r[col]) * {'proof_bytes': 1 / 1024, 'repair_symbols': 16 / 1024}.get(col, 1) for r in data], color=c, marker=m, ms=3, lw=1.2, label=lab)
    ax.set_xscale('log', base=2)
    if col != 'proof_bytes': ax.set_yscale('log')
    ax.xaxis.set_major_locator(FixedLocator(ks)); ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: {64:'64',256:'256',1024:'1K',4096:'4K'}.get(int(v), '')))
    ax.xaxis.set_minor_formatter(NullFormatter())
    if col != 'proof_bytes':
        ax.yaxis.set_major_locator(LogLocator(base=10)); ax.yaxis.set_major_formatter(FuncFormatter(fmt)); ax.yaxis.set_minor_formatter(NullFormatter())
    else:
        ax.set_ylim(0, 2.0); ax.yaxis.set_major_locator(FixedLocator([0, 0.5, 1.0, 1.5, 2.0]))
    ax.set_title(title, fontsize=7, pad=3); ax.set_xlabel('$k$', labelpad=1)
    ax.tick_params(labelsize=6.5, pad=1.5, length=2)
    ax.grid(True, which='major', lw=0.3, color='0.85')
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=2, frameon=False, fontsize=7, bbox_to_anchor=(0.5, 0.0))
fig.tight_layout(pad=0.2, w_pad=0.6, rect=(0, 0.1, 1, 1))
fig.savefig(out, bbox_inches='tight', pad_inches=0.02)
