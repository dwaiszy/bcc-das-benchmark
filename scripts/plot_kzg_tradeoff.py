# Figure: light-client cost vs repair granularity for BCC+KZG (mu = 4, 8, 16, 64), 2D-RS+KZG and
# 1D-RS+KZG at k=4096, n=16384 (rate 1/4). Input: results/kzg_all/table_values.json (make_kzg_tables.py).
# x: per-client download (KiB). y: bandwidth to repair one lost symbol = local dimension x (32 + 48) B,
# i.e. k0 symbols with their KZG proofs (BCC: 2*omega; 2D-RS: one row, sqrt(k); 1D-RS: k).
# Usage: python3 scripts/plot_kzg_tradeoff.py results/kzg_all/table_values.json out.pdf
import json, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullFormatter

src, out = sys.argv[1], sys.argv[2]
v = json.load(open(src))
SYM_KIB = (32 + 48) / 1024
# Categorical slots 1-3 of the validated reference palette (all-pairs CVD-safe on white).
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'
INK, INK2 = '#191919', '#666666'

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'Times', 'STIXGeneral'],
                     'mathtext.fontset': 'stix', 'font.size': 7, 'axes.linewidth': 0.5,
                     'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'xtick.minor.width': 0.4,
                     'ytick.minor.width': 0.4})
fig, ax = plt.subplots(figsize=(3.4, 1.65))

mus = (4, 8, 16, 64)
bx = [v[f'BCC_{m}']['dl_kib'] for m in mus]
by = [v[f'BCC_{m}']['local_k'] * SYM_KIB for m in mus]
ax.plot(bx, by, color=BLUE, lw=1.0, marker='o', ms=4, mec='white', mew=0.6, label='BCC+KZG', zorder=3)
for m, x, y in zip(mus, bx, by):
    ax.annotate(f'$\\mu={m}$', (x, y), textcoords='offset points', xytext=(5, 2), fontsize=6.5, color=INK)

d2, d1 = v['2D-RS'], v['1D-RS']
ax.plot([d2['dl_kib']], [d2['local_k'] * SYM_KIB], ls='none', marker='s', ms=4.5, color=ORANGE, mec='white',
        mew=0.6, label='2D-RS+KZG (Danksharding)', zorder=3)
ax.plot([d1['dl_kib']], [d1['local_k'] * SYM_KIB], ls='none', marker='D', ms=4, color=AQUA, mec='white',
        mew=0.6, label='1D-RS+KZG (PeerDAS)', zorder=3)
ax.annotate('2D-RS', (d2['dl_kib'], d2['local_k'] * SYM_KIB), textcoords='offset points', xytext=(5, -2),
            fontsize=6.5, color=INK)
ax.annotate('1D-RS', (d1['dl_kib'], d1['local_k'] * SYM_KIB), textcoords='offset points', xytext=(5, -2),
            fontsize=6.5, color=INK)
ax.annotate('better', xy=(0.05, 0.06), xycoords='axes fraction', xytext=(0.2, 0.22),
            arrowprops=dict(arrowstyle='->', lw=0.5, color=INK2), fontsize=6.5, color=INK2)

ax.set_xscale('log', base=2)
ax.set_yscale('log', base=2)
fmt = FuncFormatter(lambda x, _: f'{x:g}')
for axis in (ax.xaxis, ax.yaxis):
    axis.set_major_formatter(fmt)
    axis.set_minor_formatter(NullFormatter())
ax.set_xlim(0.4, 64)
ax.set_ylim(2.5, 640)
ax.set_xlabel('Per-client download (KiB)', labelpad=1)
ax.set_ylabel('Repair one symbol (KiB)', labelpad=1)
ax.tick_params(labelsize=6.5, pad=1.5, length=2)
ax.grid(True, which='major', lw=0.3, color='0.88')
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
ax.legend(loc='upper right', frameon=False, fontsize=6.5, handletextpad=0.4, borderaxespad=0.2)
fig.tight_layout(pad=0.2)
fig.savefig(out, bbox_inches='tight', pad_inches=0.02)
