# Fig. 2, one row: (a)-(c) repair (benefit), (d)-(f) light-client / proposer cost.
# Usage: python3 scripts/plot_fig2_merged.py <fixed_omega16_vs_frida_tuned.csv> <selective_repair summary.csv> <out.pdf>
import csv, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

kcsv, rcsv, out = sys.argv[1], sys.argv[2], sys.argv[3]
rows = list(csv.DictReader(open(kcsv)))
bcc = sorted([r for r in rows if r['omega'] == '16'], key=lambda r: int(r['k']))
fri = sorted([r for r in rows if r['series'] == 'FRIDA'], key=lambda r: int(r['k']))
rep = list(csv.DictReader(open(rcsv)))

def pat(workload):
    rs = sorted((r for r in rep if r['workload'] == workload and r['scheme'] == 'BCC'), key=lambda r: int(r['m']))
    return [int(r['m']) for r in rs], [int(r['payload_bytes']) / 1024 for r in rs], [float(r['median_decode_ms']) for r in rs]
sep, chain, cons = pat('stored-blocks'), pat('neighbouring-chain'), pat('consecutive-stored-blocks')
g = {}
for r in rep:
    if r['scheme'] == 'global-RS':
        g.setdefault(int(r['m']), []).append((int(r['payload_bytes']) / 1024, float(r['median_decode_ms'])))
gm = sorted(g); g_kib = [sum(v[0] for v in g[m]) / len(g[m]) for m in gm]; g_ms = [sum(v[1] for v in g[m]) / len(g[m]) for m in gm]

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'Times', 'STIXGeneral'],
                     'mathtext.fontset': 'stix', 'font.size': 7, 'axes.linewidth': 0.5,
                     'xtick.major.width': 0.5, 'ytick.major.width': 0.5})
RED, ORANGE = '#c62828', '#14407a'   # BCC red, FRIDA dark blue
SB = dict(color=RED, marker='o', ms=3, lw=1.2)
SF = dict(color=ORANGE, marker='^', ms=3.6, lw=1.2, mfc='white')
SC = dict(color=RED, marker='^', ms=3.2, lw=1.0, ls=(0, (1, 1.2)), mfc='white')
ks = [64, 256, 1024, 4096]
def style(ax, title, xs, xlab, ysc, yt, ylim=None, kfmt=True):
    ax.set_xscale('log', base=2); ax.set_yscale(ysc)
    ax.xaxis.set_major_locator(FixedLocator(xs))
    if kfmt:
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: {64: '64', 256: '256', 1024: '1K', 4096: '4K'}.get(int(round(v)), '')))
    else:
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{int(round(v))}'))
    ax.xaxis.set_minor_locator(NullLocator()); ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_locator(FixedLocator(yt)); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    if ylim: ax.set_ylim(*ylim)
    ax.set_title(title, fontsize=7, pad=3); ax.set_xlabel(xlab, labelpad=1)
    ax.tick_params(labelsize=6.3, pad=1.5, length=2)
    ax.grid(True, axis='y', lw=0.3, color='0.88')
    for s in ('top', 'right'): ax.spines[s].set_visible(False)

def kplot(ax, col, f=1):
    ax.plot(ks, [float(r[col]) * f for r in bcc], **SB)
    ax.plot(ks, [float(r[col]) * f for r in fri], **SF)

fig, axes = plt.subplots(1, 6, figsize=(7.16, 1.6))
kplot(axes[0], 'repair_symbols', 16 / 1024); style(axes[0], '(a) Repair download (KiB)', ks, '$k$', 'log', [0.5, 2, 8, 32], (0.4, 100))
kplot(axes[1], 'repair_ms'); style(axes[1], '(b) Repair time (ms)', ks, '$k$', 'log', [1, 10, 100], (1, 300))
axes[2].plot(sep[0], sep[2], **SB); axes[2].plot(gm, g_ms, **SF)
style(axes[2], '(c) Repair time, $k$=4K (ms)', [1, 2, 4, 8], r'$\mu_{\mathrm{lost}}$ (non-adjacent arcs)', 'log', [1, 4, 16, 64, 256], (1, 400), kfmt=False)
axes[2].set_xlim(0.8, 10)
kplot(axes[3], 'per_client_kib'); style(axes[3], '(d) Download per LC (KiB)', ks, '$k$', 'log', [4, 16, 64, 256])
kplot(axes[4], 'prover_ms'); style(axes[4], '(e) Prover (ms)', ks, '$k$', 'log', [1, 10, 100, 1000])
kplot(axes[5], 'verify_ms'); style(axes[5], '(f) LC verification (ms)', ks, '$k$', 'log', [0.1, 1, 10])

handles = [Line2D([], [], **SB), Line2D([], [], **SF)]
labels = [r'BCC+WHIR-JB ($\omega=16$)', 'FRIDA (global RS for repair)']
fig.legend(handles, labels, loc='lower center', ncol=2, frameon=False, fontsize=6.6, bbox_to_anchor=(0.5, 0.0),
           columnspacing=2.5, handlelength=2.4)
fig.tight_layout(pad=0.2, w_pad=0.8, rect=(0, 0.12, 1, 1))
fig.savefig(out, bbox_inches='tight', pad_inches=0.02)
