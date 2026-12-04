"""Publication figure set: mouse, human, and the cross-species comparison.

Three figures, three panels each, the same structure in each species so the
comparison is read off directly. Nothing in the figures but what the axes
need; all interpretation lives in the accompanying text.
"""
import glob, json, os
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator

H01 = '/tmp/claude-0/-home-user-laravel/b27e7329-1d04-5587-b49d-00c5a0208523/scratchpad/h01'
MIC = '/home/user/laravel/microns_vc_astrocytes/results'
OUT = H01

INK, MUT, GRID = '#1a1a1a', '#666666', '#d5d5d5'
# Palette taken from the supplied figures: the box fills there are the base
# colour at 50% alpha on white, so the bases recover exactly.
PURPLE = '#8840D0'     # vessel-coupled
BLUE   = '#1060C0'     # canonical / non-vc / non-neuronal
CRIMSON = '#C01858'    # contact component, second vc series
ORANGE = '#E86830'     # neurons / human
MOUSE, HUMAN = BLUE, ORANGE
VC, NONVC, CHANCE = PURPLE, BLUE, '#BFBFBF'

# Arial is not installed in this environment. Liberation Sans is the
# metric-compatible substitute (identical advance widths), and Arial is listed
# first so the figures pick it up automatically wherever it is available.
plt.rcParams.update({
    'font.size': 9, 'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Liberation Sans', 'Helvetica', 'DejaVu Sans'],
    'pdf.fonttype': 42, 'ps.fonttype': 42,
    'axes.edgecolor': INK, 'axes.linewidth': 0.8, 'axes.labelsize': 9,
    'axes.labelcolor': INK, 'text.color': INK,
    'xtick.color': INK, 'ytick.color': INK, 'xtick.labelsize': 8.5,
    'ytick.labelsize': 8.5, 'xtick.major.width': 0.8, 'ytick.major.width': 0.8,
    'axes.spines.top': False, 'axes.spines.right': False,
    'legend.fontsize': 8, 'legend.frameon': False,
    'figure.facecolor': 'white', 'savefig.facecolor': 'white',
})
LBL = dict(fontsize=11, fontweight='bold', va='top', ha='left')


def panel_letter(ax, s):
    ax.text(-0.19, 1.10, s, transform=ax.transAxes, **LBL)


# ----------------------------------------------------------------- mouse data
gc = json.load(open(f'{MIC}/gapcurves.json'))
men = pd.read_csv(f'{MIC}/gap_enrichment.csv').set_index('group')
mref = pd.read_csv(f'{MIC}/refined/refined_astro_summary.csv')
M_ORDER = [('microglia', 'microglia'), ('OPC', 'OPC'), ('astrocyte', 'astrocyte'),
           ('oligo', 'oligodendrocyte'), ('23P', 'pyramidal'), ('BC', 'interneuron')]

# ----------------------------------------------------------------- human data
hobs = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f'{H01}/pass1b_gaps*.csv'))])
hobs = hobs.dropna(subset=['soma_id'])
hobs = hobs[hobs.gap_lumen_nm.notna()].copy()
hobs['L'] = hobs.gap_lumen_nm / 1000.0
hnul = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f'{H01}/pass2_null_w*.csv'))])
hnul = hnul.dropna(subset=['soma_id'])
h3 = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f'{H01}/pass3_contacts*.csv'))]) \
    if glob.glob(f'{H01}/pass3_contacts*.csv') else pd.DataFrame()
if len(h3):
    h3 = h3.drop_duplicates('soma_id')          # the sweep ran in several shards
H_ORDER = [('MG_OPC', 'microglia / OPC'), ('OLIGO', 'oligodendrocyte'),
           ('ASTROCYTE', 'astrocyte'), ('PYRAMIDAL', 'pyramidal'),
           ('INTERNEURON', 'interneuron')]
rng = np.random.default_rng(0)


def h_enrich(ct, thr=1):
    g = hnul[hnul.celltype == ct]
    o = float((g.obs_gap_nm < thr * 1000).mean())
    e = float(g[f'null_lt{thr}'].mean())
    rs = []
    for _ in range(4000):
        i = rng.integers(0, len(g), len(g))
        oo = float((g.obs_gap_nm.values[i] < thr * 1000).mean())
        ee = float(g[f'null_lt{thr}'].values[i].mean())
        if ee > 0:
            rs.append(oo / ee)
    return dict(n=len(g), obs=100 * o, exp=100 * e, enr=o / e,
                lo=np.percentile(rs, 2.5), hi=np.percentile(rs, 97.5))


HE = {c: h_enrich(c) for c, _ in H_ORDER}
MA, HA = men.loc['astrocyte'], HE['ASTROCYTE']


def dist_panel(ax, vals, colour, xmax=24, contact=2.0, binw=1.0):
    bins = np.arange(0, xmax + binw, binw)
    h, _ = np.histogram(vals, bins=bins)
    h = 100 * h / len(vals)
    ax.bar(bins[:-1], h, width=binw, align='edge',
           color=[colour if e < contact else GRID for e in bins[:-1]],
           edgecolor='white', linewidth=0.4)
    ax.set_xlim(0, xmax)
    ax.set_ylabel('astrocytes (%)')
    ax.xaxis.set_major_locator(MultipleLocator(5))


def enrich_panel(ax, rows, colour):
    """rows: list of (label, obs%, chance%, enr)"""
    y = np.arange(len(rows))[::-1]
    ax.barh(y + 0.20, [r[1] for r in rows], 0.40, color=colour, label='observed')
    ax.barh(y - 0.20, [r[2] for r in rows], 0.40, color=CHANCE, label='chance')
    for i, r in enumerate(rows):
        ax.text(max(r[1], r[2]) + 0.6, y[i], f'{r[3]:.1f}×', va='center',
                fontsize=8.5, fontweight='bold')
    ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows])
    ax.set_xlabel('cell bodies within 1 µm of lumen (%)')
    ax.set_xlim(0, max(max(r[1], r[2]) for r in rows) * 1.22)
    ax.legend(loc='lower right')


def box_pair(ax, a, b, labels, colours, ylabel, logy=False):
    data = [np.asarray(a, float), np.asarray(b, float)]
    bp = ax.boxplot(data, widths=0.5, patch_artist=True, showfliers=False,
                    medianprops=dict(color=INK, lw=1.6),
                    whiskerprops=dict(color=INK, lw=0.9),
                    capprops=dict(color=INK, lw=0.9),
                    boxprops=dict(lw=0.9, edgecolor=INK))
    for patch, c in zip(bp['boxes'], colours):
        patch.set_facecolor(c); patch.set_alpha(0.55)
    for i, (d, c) in enumerate(zip(data, colours), start=1):
        x = i + rng.normal(0, 0.055, len(d))
        ax.scatter(x, np.clip(d, 1e-3, None) if logy else d, s=5, color=c,
                   alpha=0.45, linewidths=0)
    if logy:
        ax.set_yscale('symlog', linthresh=1.0)
    ax.set_xticks([1, 2]); ax.set_xticklabels(labels)
    ax.set_ylabel(ylabel)


# ================================================================== FIGURE 1
fig, ax = plt.subplots(1, 3, figsize=(10.6, 3.1))
cur = gc['curves']['astrocyte']
edges = np.array(gc['edges'])
obs = np.array(cur['obs']) * 100
nul = np.array(cur['null']) * 100
w = edges[1] - edges[0]
ax[0].bar(edges[:len(obs)], obs, width=w, align='edge',
          color=[MOUSE if e < 1.0 else GRID for e in edges[:len(obs)]],
          edgecolor='white', linewidth=0.4)
ax[0].step(np.append(edges[:len(nul)], edges[len(nul)]), np.append(nul, nul[-1]),
           where='post', color=INK, lw=1.3, ls='--', label='chance')
ax[0].set_xlim(0, 12); ax[0].set_xlabel('nucleus surface to lumen (µm)')
ax[0].set_ylabel('astrocytes (%)'); ax[0].legend(loc='upper right')
panel_letter(ax[0], 'a')

rows = [(lab, 100 * men.loc[k, 'obs1.0'], 100 * men.loc[k, 'exp1.0'],
         men.loc[k, 'enr1.0']) for k, lab in M_ORDER]
enrich_panel(ax[1], rows, MOUSE)
panel_letter(ax[1], 'b')

vc_, nv_ = mref[mref.cls == 'vc'], mref[mref.cls == 'nonvc']
box_pair(ax[2], vc_.soma_peri, nv_.soma_peri, ['vc', 'non-vc'], [VC, NONVC],
         'soma–vessel contact (µm²)', logy=True)
panel_letter(ax[2], 'c')
fig.tight_layout(w_pad=2.4)
fig.savefig(f'{OUT}/FigM_mouse.png', dpi=400, bbox_inches='tight')
fig.savefig(f'{OUT}/FigM_mouse.pdf', bbox_inches='tight')
print('wrote FigM_mouse')

# ================================================================== FIGURE 2
fig, ax = plt.subplots(1, 3, figsize=(10.6, 3.1))
ha = hobs[hobs.celltype == 'ASTROCYTE'].L.values
dist_panel(ax[0], ha, HUMAN, xmax=24, contact=2.0, binw=1.0)
ax[0].set_xlabel('cell body surface to lumen (µm)')
panel_letter(ax[0], 'a')

rows = [(lab, HE[k]['obs'], HE[k]['exp'], HE[k]['enr']) for k, lab in H_ORDER]
enrich_panel(ax[1], rows, HUMAN)
panel_letter(ax[1], 'b')

if len(h3):
    v, c = h3[h3.grp == 'vc'], h3[h3.grp == 'canonical']
    box_pair(ax[2], v.soma_contact_um2, c.soma_contact_um2, ['vc', 'canonical'],
             [VC, NONVC], 'soma–vessel contact (µm²)', logy=True)
    ax[2].text(0.5, 1.03, f'n = {len(v)} / {len(c)}', transform=ax[2].transAxes,
               ha='center', fontsize=8, color=MUT)
panel_letter(ax[2], 'c')
fig.tight_layout(w_pad=2.4)
fig.savefig(f'{OUT}/FigH_human.png', dpi=400, bbox_inches='tight')
fig.savefig(f'{OUT}/FigH_human.pdf', bbox_inches='tight')
print('wrote FigH_human')

# ================================================================== FIGURE 3
fig, ax = plt.subplots(1, 3, figsize=(10.6, 3.1))
x = np.arange(2)
o = [100 * MA['obs1.0'], HA['obs']]
e = [100 * MA['exp1.0'], HA['exp']]
ax[0].bar(x - 0.20, o, 0.40, color=[MOUSE, HUMAN], label='observed')
ax[0].bar(x + 0.20, e, 0.40, color=CHANCE, label='chance')
for i, (enr, lo, hi) in enumerate([(MA['enr1.0'], MA['lo1.0'], MA['hi1.0']),
                                   (HA['enr'], HA['lo'], HA['hi'])]):
    ax[0].text(i, max(o[i], e[i]) + 0.28, f'{enr:.1f}×', ha='center',
               fontsize=9, fontweight='bold')
ax[0].set_xticks(x); ax[0].set_xticklabels(['mouse', 'human'])
ax[0].set_ylabel('astrocytes on a vessel (%)')
ax[0].set_ylim(0, max(o) * 1.38); ax[0].legend(loc='upper right')
panel_letter(ax[0], 'a')

PAIR = [('microglia', 'MG_OPC', 'microglia / OPC'),
        ('oligo', 'OLIGO', 'oligodendrocyte'),
        ('astrocyte', 'ASTROCYTE', 'astrocyte'),
        ('23P', 'PYRAMIDAL', 'pyramidal'),
        ('BC', 'INTERNEURON', 'interneuron')]
y = np.arange(len(PAIR))[::-1]
for i, (mk, hk, lab) in enumerate(PAIR):
    mv, hv = men.loc[mk, 'enr1.0'], HE[hk]['enr']
    ax[1].plot([mv, hv], [y[i], y[i]], color=GRID, lw=1.6, zorder=1)
    ax[1].scatter(mv, y[i], s=34, color=MOUSE, zorder=3,
                  label='mouse' if i == 0 else None)
    ax[1].scatter(hv, y[i], s=34, color=HUMAN, marker='s', zorder=3,
                  label='human' if i == 0 else None)
ax[1].axvline(1, color=INK, ls=':', lw=1)
ax[1].set_xscale('log')
ax[1].set_xticks([0.2, 1, 5, 20]); ax[1].set_xticklabels(['0.2', '1', '5', '20'])
ax[1].set_yticks(y); ax[1].set_yticklabels([p[2] for p in PAIR])
ax[1].set_xlabel('enrichment over chance')
ax[1].legend(loc='lower right')
panel_letter(ax[1], 'b')

groups, cols, vals = [], [], []
groups += ['mouse\nvc', 'mouse\nnon-vc']
vals += [vc_.soma_peri.values, nv_.soma_peri.values]
cols += [PURPLE, BLUE]
if len(h3):
    groups += ['human\nvc', 'human\ncanonical']
    vals += [h3[h3.grp == 'vc'].soma_contact_um2.values,
             h3[h3.grp == 'canonical'].soma_contact_um2.values]
    cols += [PURPLE, BLUE]
bp = ax[2].boxplot(vals, widths=0.55, patch_artist=True, showfliers=False,
                   medianprops=dict(color=INK, lw=1.5),
                   whiskerprops=dict(color=INK, lw=0.9),
                   capprops=dict(color=INK, lw=0.9),
                   boxprops=dict(lw=0.9, edgecolor=INK))
for patch, c in zip(bp['boxes'], cols):
    patch.set_facecolor(c); patch.set_alpha(0.55)
ax[2].set_yscale('symlog', linthresh=1.0)
ax[2].set_xticks(np.arange(1, len(groups) + 1)); ax[2].set_xticklabels(groups)
ax[2].set_ylabel('soma–vessel contact (µm²)')
panel_letter(ax[2], 'c')
fig.tight_layout(w_pad=2.4)
fig.savefig(f'{OUT}/FigC_compare.png', dpi=400, bbox_inches='tight')
fig.savefig(f'{OUT}/FigC_compare.pdf', bbox_inches='tight')
print('wrote FigC_compare')

# ------------------------------------------------------------------ numbers
print('\n--- numbers for the text')
print(f'mouse astrocyte  obs {100*MA["obs1.0"]:.2f}%  chance {100*MA["exp1.0"]:.2f}%  '
      f'{MA["enr1.0"]:.2f}x ({MA["lo1.0"]:.2f}-{MA["hi1.0"]:.2f})  n=7390')
print(f'human astrocyte  obs {HA["obs"]:.2f}%  chance {HA["exp"]:.2f}%  '
      f'{HA["enr"]:.2f}x ({HA["lo"]:.2f}-{HA["hi"]:.2f})  n={HA["n"]}')
for k, lab in H_ORDER:
    print(f'  human {lab:18s} {HE[k]["obs"]:5.2f}% / {HE[k]["exp"]:5.2f}% = '
          f'{HE[k]["enr"]:5.2f}x')
print(f'mouse soma contact  vc {vc_.soma_peri.median():.1f}  non-vc {nv_.soma_peri.median():.1f} um2')
print(f'mouse total membrane vc {vc_.area_total.median():.0f}  non-vc {nv_.area_total.median():.0f} um2')
if len(h3):
    v, c = h3[h3.grp == 'vc'], h3[h3.grp == 'canonical']
    print(f'human soma contact  vc {v.soma_contact_um2.median():.1f}  '
          f'canonical {c.soma_contact_um2.median():.1f} um2  (n={len(v)}/{len(c)})')
    print(f'human endfoot area  vc {v.endfoot_contact_um2.median():.1f}  '
          f'canonical {c.endfoot_contact_um2.median():.1f} um2')
    print(f'human cleft coverage vc {v.frac_syn.median():.3f}  '
          f'canonical {c.frac_syn.median():.3f}')
    from scipy import stats as _st
    hh = h3[h3.area_total_um2 > 0].copy()
    hh['peri_pct'] = 100 * (hh.soma_contact_um2 + hh.endfoot_contact_um2) / hh.area_total_um2
    vv, cc = hh[hh.grp == 'vc'], hh[hh.grp == 'canonical']
    print(f'human perivascular %% of membrane  vc {vv.peri_pct.median():.2f}  '
          f'canonical {cc.peri_pct.median():.2f}  '
          f'p={_st.mannwhitneyu(vv.peri_pct, cc.peri_pct).pvalue:.1e}')
    print(f'human total membrane  vc {vv.area_total_um2.median():.0f}  '
          f'canonical {cc.area_total_um2.median():.0f} um2')
    print(f'human n endfeet  vc {vv.n_endfeet.median():.0f}  canonical {cc.n_endfeet.median():.0f}')
    print(f'human soma contact p={_st.mannwhitneyu(vv.soma_contact_um2, cc.soma_contact_um2).pvalue:.1e}')
