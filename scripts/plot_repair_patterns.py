# Fig. 3: repair at k=4096, omega=16 by erasure pattern (BCC+WHIR-JB vs global RS used for FRIDA).
# Input: results/selective_repair_section53/summary.csv (scripts/run_selective_repair_benchmark.sh)
# Usage: python3 scripts/plot_repair_patterns.py <summary.csv> <out.pdf>
import csv, sys
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

src, out = sys.argv[1], sys.argv[2]
rows = list(csv.DictReader(open(src)))

def series(workload, scheme):
    rs = sorted((r for r in rows if r['workload'] == workload and r['scheme'] == scheme), key=lambda r: int(r['m']))
    return ([int(r['m']) for r in rs], [int(r['payload_bytes']) / 1024 for r in rs],
            [float(r['median_decode_ms']) for r in rs], [r['complete'] == 'true' for r in rs])

sep = series('stored-blocks', 'BCC')
chain = series('neighbouring-chain', 'BCC')
cons = series('consecutive-stored-blocks', 'BCC')
# Global RS repairs every pattern from k symbols; pool all its runs per m.
grs = {}
for r in rows:
    if r['scheme'] == 'global-RS':
        grs.setdefault(int(r['m']), []).append((int(r['payload_bytes']) / 1024, float(r['median_decode_ms'])))
gm = sorted(grs)
g_kib = [sum(v[0] for v in grs[m]) / len(grs[m]) for m in gm]
g_ms = [sum(v[1] for v in grs[m]) / len(grs[m]) for m in gm]
assert all(sep[3]) and all(chain[3]) and not any(cons[3])

plt.rcParams.update({'font.family': 'serif', 'font.serif': ['Times New Roman', 'Times', 'STIXGeneral'],
                     'mathtext.fontset': 'stix', 'font.size': 7, 'axes.linewidth': 0.5,
                     'xtick.major.width': 0.5, 'ytick.major.width': 0.5,
                     'xtick.minor.width': 0.4, 'ytick.minor.width': 0.4})
BLUE, ORANGE = '#0b6fa4', '#b8590f'   # same hues as Fig. 2
fig, axes = plt.subplots(1, 2, figsize=(3.45, 1.55))
panels = [(1, 'Repair download (KiB)', (0.4, 400), [0.5, 2, 8, 32, 128]),
          (2, 'Repair time (ms)', (1, 400), [1, 4, 16, 64, 256])]
for ax, (idx, title, ylim, yt) in zip(axes, panels):
    ax.plot(sep[0], sep[idx], color=BLUE, marker='o', ms=3, lw=1.2, label='BCC, separated lost blocks')
    ax.plot(chain[0], chain[idx], color=BLUE, marker='^', ms=3.2, lw=1.0, ls=(0, (1, 1.2)),
            mfc='white', label='BCC, chain of partially erased arcs')
    ax.plot(gm, g_kib if idx == 1 else g_ms, color=ORANGE, marker='s', ms=3, lw=1.2, ls='--',
            mfc='white', label='Global RS (FRIDA), any pattern')
    if idx == 1:  # consecutive lost blocks: BCC downloads everything else and still fails
        ax.plot(cons[0], cons[1], ls='none', marker='x', ms=4.5, mew=1.1, color=BLUE,
                label='BCC, 2 consecutive lost blocks (not recoverable)')
    ax.set_xscale('log', base=2); ax.set_yscale('log')
    ax.set_xlim(0.8, 10); ax.set_ylim(*ylim)
    ax.xaxis.set_major_locator(FixedLocator([1, 2, 4, 8]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{int(v)}'))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_locator(FixedLocator(yt)); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_title(title, fontsize=7, pad=3); ax.set_xlabel('$m$', labelpad=1)
    ax.tick_params(labelsize=6.5, pad=1.5, length=2)
    ax.grid(True, which='major', lw=0.3, color='0.85')
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc='lower center', ncol=2, frameon=False, fontsize=6.3,
           bbox_to_anchor=(0.5, 0.0), handlelength=2.2, columnspacing=1.0)
fig.tight_layout(pad=0.2, w_pad=1.0, rect=(0, 0.2, 1, 1))
fig.savefig(out, bbox_inches='tight', pad_inches=0.02)
