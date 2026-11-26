"""Human (H01) vs mouse (MICrONS): is the vessel-coupled astrocyte conserved?

Mouse numbers come from microns_vc_astrocytes/results/gap_enrichment.csv,
measured as nucleus-surface-to-lumen with a shape-preserving null.
Human numbers are measured here as soma-surface-to-lumen with the same style
of null.  The nucleus sits inside the soma, so the mouse criterion is the
STRICTER of the two -- a like-for-like human rate would be lower still.
"""
import glob
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

INK, MUT = '#15181c', '#5c6572'
MOUSE, HUMAN, NUL = '#2a78d6', '#eb6834', '#9aa3ad'
plt.rcParams.update({'font.size': 11, 'axes.edgecolor': '#b9c0c7',
                     'axes.labelcolor': INK, 'text.color': INK,
                     'xtick.color': MUT, 'ytick.color': MUT,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'figure.facecolor': 'white'})

MIC = '/home/user/laravel/microns_vc_astrocytes/results/gap_enrichment.csv'
m = pd.read_csv(MIC).set_index('group')
# mouse groups -> comparable human classes
MOUSE_MAP = {'astrocyte': 'astrocyte', 'microglia': 'microglia', 'OPC': 'OPC',
             'oligo': 'oligodendrocyte', '23P': 'pyramidal (L2/3)',
             'BC': 'interneuron (basket)'}

nul = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('pass2_null_w*.csv'))])
nul = nul.dropna(subset=['soma_id'])
obs = pd.concat([pd.read_csv(f) for f in sorted(glob.glob('pass1b_gaps*.csv'))])
obs = obs.dropna(subset=['soma_id'])
obs = obs[obs.gap_lumen_nm.notna()]
print(f'human null: {len(nul)} cells over {nul.tile.nunique()} tiles; '
      f'human observed: {len(obs)} cells')

def human(ct, thr=1):
    g = nul[nul.celltype == ct]
    if len(g) < 40:
        return None
    o = float((g.obs_gap_nm < thr * 1000).mean())
    e = float(g[f'null_lt{thr}'].mean())
    # bootstrap CI on the ratio over cells
    rng = np.random.default_rng(0)
    rs = []
    for _ in range(2000):
        i = rng.integers(0, len(g), len(g))
        oo = float((g.obs_gap_nm.values[i] < thr * 1000).mean())
        ee = float(g[f'null_lt{thr}'].values[i].mean())
        if ee > 0:
            rs.append(oo / ee)
    return dict(n=len(g), obs=o, exp=e, enr=o / e if e else np.nan,
                lo=float(np.percentile(rs, 2.5)), hi=float(np.percentile(rs, 97.5)))

H = {k: human(v) for k, v in
     [('astrocyte', 'ASTROCYTE'), ('microglia / OPC', 'MG_OPC'),
      ('oligodendrocyte', 'OLIGO'), ('pyramidal', 'PYRAMIDAL'),
      ('interneuron', 'INTERNEURON')]}
H = {k: v for k, v in H.items() if v}
print('\nhuman enrichment at 1 um:')
for k, v in H.items():
    print(f'  {k:18s} n={v["n"]:4d} obs {100*v["obs"]:5.2f}%  chance {100*v["exp"]:5.2f}%'
          f'  {v["enr"]:.2f}x ({v["lo"]:.2f}-{v["hi"]:.2f})')

fig, ax = plt.subplots(1, 3, figsize=(16.2, 5.4))

# ---- a: the astrocyte headline, side by side -------------------------------
ma = m.loc['astrocyte']
ha = H['astrocyte']
groups = ['mouse\nMICrONS', 'human\nH01']
o = [100 * ma['obs1.0'], 100 * ha['obs']]
e = [100 * ma['exp1.0'], 100 * ha['exp']]
x = np.arange(2)
ax[0].bar(x - .19, o, .36, color=[MOUSE, HUMAN], label='observed')
ax[0].bar(x + .19, e, .36, color=NUL, label='chance')
enr = [ma['enr1.0'], ha['enr']]
ci = [(ma['lo1.0'], ma['hi1.0']), (ha['lo'], ha['hi'])]
for i in range(2):
    ax[0].text(i, max(o[i], e[i]) + .25,
               f'{enr[i]:.2f}×\n({ci[i][0]:.2f}–{ci[i][1]:.2f})',
               ha='center', fontsize=11.5, fontweight='bold')
ax[0].set_xticks(x); ax[0].set_xticklabels(groups)
ax[0].set_ylabel('% of astrocyte somata within 1 µm of lumen')
ax[0].set_ylim(0, max(o) * 1.55)
ax[0].legend(frameon=False, fontsize=9.5, loc='upper right')
ax[0].set_title('a   Same share of astrocytes,\n     further above chance in human',
                loc='left', fontweight='bold')

# ---- b: enrichment across cell types ---------------------------------------
pairs = [('astrocyte', 'astrocyte'), ('microglia', 'microglia / OPC'),
         ('oligo', 'oligodendrocyte'), ('23P', 'pyramidal'),
         ('BC', 'interneuron')]
lab, mv, hv, hlo, hhi, mlo, mhi = [], [], [], [], [], [], []
for mk, hk in pairs:
    if hk not in H:
        continue
    lab.append(MOUSE_MAP.get(mk, mk))
    mv.append(m.loc[mk, 'enr1.0']); mlo.append(m.loc[mk, 'lo1.0']); mhi.append(m.loc[mk, 'hi1.0'])
    hv.append(H[hk]['enr']); hlo.append(H[hk]['lo']); hhi.append(H[hk]['hi'])
y = np.arange(len(lab))[::-1]
ax[1].errorbar(mv, y + .16, xerr=[np.array(mv) - mlo, np.array(mhi) - mv], fmt='o',
               color=MOUSE, ms=7, lw=1.8, capsize=3, label='mouse (MICrONS)')
ax[1].errorbar(hv, y - .16, xerr=[np.array(hv) - hlo, np.array(hhi) - hv], fmt='s',
               color=HUMAN, ms=7, lw=1.8, capsize=3, label='human (H01)')
ax[1].axvline(1, color=MUT, ls='--', lw=1)
ax[1].set_xscale('log')
ax[1].set_xticks([0.2, 0.5, 1, 2, 5, 10, 25])
ax[1].set_xticklabels(['0.2', '0.5', '1', '2', '5', '10', '25'])
ax[1].set_yticks(y); ax[1].set_yticklabels(lab)
ax[1].set_xlabel('enrichment over chance (log scale)')
ax[1].legend(frameon=False, fontsize=9.5, loc='lower right')
ax[1].set_title('b   Glia rank above neurons in both species', loc='left',
                fontweight='bold')

# ---- c: how astrocyte-specific is the effect? -----------------------------
pairs_n = [('23P', 'pyramidal'), ('BC', 'interneuron')]
ms_a, hs_a = m.loc['astrocyte', 'enr1.0'], H['astrocyte']['enr']
names, mr, hr = [], [], []
for mk, hk in pairs_n:
    if hk not in H:
        continue
    names.append(f'astrocyte ÷\n{MOUSE_MAP.get(mk, mk)}')
    mr.append(ms_a / m.loc[mk, 'enr1.0'])
    hr.append(hs_a / H[hk]['enr'])
y3 = np.arange(len(names))[::-1]
ax[2].barh(y3 + .18, mr, .34, left=0.7, color=MOUSE, label='mouse (MICrONS)')
ax[2].barh(y3 - .18, hr, .34, left=0.7, color=HUMAN, label='human (H01)')
for i in range(len(names)):
    ax[2].text(mr[i] * 1.09, y3[i] + .18, f'{mr[i]:.1f}×', va='center', fontsize=10)
    ax[2].text(hr[i] * 1.09, y3[i] - .18, f'{hr[i]:.1f}×', va='center', fontsize=10)
ax[2].axvline(1, color=MUT, ls='--', lw=1)
ax[2].set_yticks(y3); ax[2].set_yticklabels(names, fontsize=10)
ax[2].set_xlabel('ratio of enrichments')
ax[2].set_xscale('log')
ax[2].set_xlim(0.7, max(mr + hr) * 2.6)
ax[2].set_xticks([1, 2, 5, 10, 20])
ax[2].set_xticklabels(['1', '2', '5', '10', '20'])
ax[2].legend(frameon=False, fontsize=9.5, loc='lower right')
ax[2].set_title('c   But it is less astrocyte-specific\n     in human', loc='left',
                fontweight='bold')

fig.suptitle('Vessel-coupled astrocytes: human (H01) vs mouse (MICrONS)',
             x=0.006, y=0.995, ha='left', fontsize=15.5, fontweight='bold')
fig.text(0.006, 0.030,
         f'Mouse: nucleus-surface-to-lumen, n=7,390 astrocytes. Human: soma-surface-to-lumen, '
         f'n={H["astrocyte"]["n"]} astrocytes in the null ({len(obs):,} measured overall). The nucleus '
         f'sits inside the soma, so the mouse criterion is the stricter one and a like-for-like human '
         f'rate would be lower still.', fontsize=8.6, color=MUT)
fig.text(0.006, 0.008,
         'Chance = each real soma/nucleus shape given 10-40 um random rigid displacements in its own '
         'tissue, rejecting vessel overlap. Neither null rejects overlap with other cell bodies, which '
         'is the likely reason human neurons score above chance where mouse neurons score below it.',
         fontsize=8.6, color=MUT)
fig.tight_layout(rect=[0, 0.075, 1, 0.955])
fig.savefig('h01_vs_microns.png', dpi=150)
fig.savefig('h01_vs_microns.pdf')
pd.DataFrame([dict(species='mouse', group=k, **{f'enr': m.loc[k, 'enr1.0'],
              'obs': m.loc[k, 'obs1.0'], 'exp': m.loc[k, 'exp1.0'],
              'lo': m.loc[k, 'lo1.0'], 'hi': m.loc[k, 'hi1.0']})
              for k in dict(pairs)] +
             [dict(species='human', group=k, enr=v['enr'], obs=v['obs'],
                   exp=v['exp'], lo=v['lo'], hi=v['hi']) for k, v in H.items()]
             ).to_csv('h01_vs_microns.csv', index=False)
print('\nwrote h01_vs_microns.png / .pdf / .csv')
