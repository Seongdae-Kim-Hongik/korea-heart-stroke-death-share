"""Figure 2: maps of the district observed/expected heart-share odds ratio (O/E), A 2011-2013, B 2022-2024 (descriptive analysis outside the kit). Colour, scale bar and N arrow, panel letters of equal size.
Figure 3: odds ratio per 1 SD (95% CrI) of the 12 hypothesis variables, for the main model, the ischaemic definition (D_ihd) and ischaemic + province x year (D_ihd_sidoyear). No explanatory text inside the figure."""
import os, unicodedata, numpy as np, pandas as pd, geopandas as gpd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.colors import TwoSlopeNorm
from PIL import Image
NFC = lambda s: unicodedata.normalize('NFC', str(s))
B = os.environ['WORK_DIR']; OUT = f'{B}/figures'
plt.rcParams.update({'font.family': 'Arial', 'font.size': 16})
def save(fig, n):
    fig.savefig(f'{OUT}/Figure_{n}.png', dpi=300); fig.savefig(f'{OUT}/Figure_{n}.tiff', dpi=600, pil_kwargs={'compression': 'tiff_lzw'})
    im = Image.open(f'{OUT}/Figure_{n}.tiff'); im.convert('RGB').save(f'{OUT}/Figure_{n}.tiff', compression='tiff_lzw', dpi=(600, 600)); plt.close(fig)
def plabel(fig, axes, labs, pt):
    fig.canvas.draw()
    for l, ax in zip(labs, axes): b = ax.get_position(); fig.text(b.x0 - 0.02, b.y1 + 0.005, l, fontsize=pt, fontweight='bold', ha='left', va='bottom')

# Figure 2
M = pd.read_csv(f'{B}/descriptive/T3_district_OE_change.csv', dtype={'sigungu_cd': str})
K = pd.read_csv(os.environ['CODE_TABLE'], dtype=str); K['fbd_region'] = K.fbd_region.map(NFC)
G = gpd.read_file(os.environ['SHP']); G['region'] = G.region.map(NFC)
xs = np.abs(np.log(pd.concat([M.oe_2011_13, M.oe_2022_24]))).max()
norm = TwoSlopeNorm(vmin=np.exp(-xs), vcenter=1, vmax=np.exp(xs))
fig, axes = plt.subplots(1, 2, figsize=(16, 8.6))
for ax, col, ti in zip(axes, ['oe_2011_13', 'oe_2022_24'], ['Observed/expected heart-share odds, 2011–2013', 'Observed/expected heart-share odds, 2022–2024']):
    r = M[['sigungu_cd', col]].rename(columns={col: 'v'}).merge(K[['sigungu_cd', 'fbd_region']], on='sigungu_cd')
    g = G.merge(r, left_on='region', right_on='fbd_region', how='left', validate='one_to_one'); assert g.v.notna().all() and len(r) == 229
    g.plot(column='v', cmap='RdBu_r', norm=norm, ax=ax, edgecolor='#9a9a9a', linewidth=.15)
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap='RdBu_r', norm=norm), ax=ax, shrink=.55, pad=.01); cb.set_label(ti, fontsize=13); cb.ax.tick_params(labelsize=12); ax.set_axis_off()
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim(); bx = x0 + (x1 - x0) * .06; by = y0 + (y1 - y0) * .05
    ax.plot([bx, bx + 100000], [by, by], color='black', lw=4, solid_capstyle='butt'); ax.text(bx + 50000, by + (y1 - y0) * .015, '100 km', ha='center', va='bottom', fontsize=16)
    ax.annotate('', xy=(.86, .36), xytext=(.86, .10), xycoords='axes fraction', arrowprops=dict(facecolor='black', width=27, headwidth=81, headlength=70))
    ax.text(.86, .40, 'N', transform=ax.transAxes, ha='center', va='bottom', fontsize=48, fontweight='bold')
plt.subplots_adjust(left=.03, right=.97, top=.92, bottom=.03, wspace=.08); plabel(fig, axes, 'AB', 44); save(fig, 2)

# Figure 3
C = pd.read_csv(f'{B}/summary/coefficients_by_model.csv')
V = [('smoking_rate', 'Current smoking'), ('high_risk_drinking', 'High-risk drinking'), ('obesity_rate', 'Obesity'), ('walking_rate', 'Walking'),
     ('screening_uptake', 'Health-screening uptake'), ('general_recipient_rate', 'Livelihood-benefit recipients'), ('university_graduate_share', 'University graduates'),
     ('general_hosp_per100k', 'General hospitals'), ('urban_population_share_xt', 'Urban population × time'), ('general_recipient_rate_xt', 'Livelihood-benefit recipients × time'),
     ('university_graduate_share_xt', 'University graduates × time'), ('pop80_share_xt', 'Population aged ≥80 years × time')]
MS = [('MAIN', 'All heart disease (main model)', '#1f77b4'), ('D_ihd', 'Ischaemic heart disease definition', '#d62728'), ('D_ihd_sidoyear', 'Ischaemic definition + province×year effects', '#ff7f0e')]
fig, ax = plt.subplots(figsize=(12, 11))
for i, (m, lab, c) in enumerate(MS):
    z = C[C.id == m].set_index('variable').loc[[v for v, _ in V]]
    y = np.arange(len(V))[::-1] + (1 - i) * .25
    ax.errorbar(np.exp(z['mean']), y, xerr=[np.exp(z['mean']) - np.exp(z.lo), np.exp(z.hi) - np.exp(z['mean'])], fmt='o', color=c, ms=7, capsize=3, lw=1.6, label=lab)
ax.axvline(1, color='grey', lw=1, ls='--'); ax.set_yticks(np.arange(len(V))[::-1]); ax.set_yticklabels([l for _, l in V])
ax.set_xlabel('Odds ratio of the heart share per 1 SD (95% credible interval)'); ax.legend(frameon=False, loc='lower left', fontsize=13, bbox_to_anchor=(0, 1.0))
ax.spines[['top', 'right']].set_visible(False); fig.tight_layout(); save(fig, 3)
print('ok')
