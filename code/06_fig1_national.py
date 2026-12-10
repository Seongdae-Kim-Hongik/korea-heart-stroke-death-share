"""Figure 1: national yearly shares (Wilson 95% CI bands) with the logit-linear slope (quasi-binomial 95% CI). Colour, panel letters A and B of equal size, integer year ticks."""
import os, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
B = os.environ['WORK_DIR']; O = f'{B}/figures'; os.makedirs(O, exist_ok=True)
T = pd.read_csv(f'{B}/descriptive/T1_national_yearly_share.csv'); S = pd.read_csv(f'{B}/descriptive/T2_logit_linear_slope.csv')
plt.rcParams.update({'font.family': 'Arial', 'font.size': 11})
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
def lab(i):
    r = S.iloc[i]; return f"{(r.or_per_year-1)*100:+.1f}%/yr (95% CI {(r.lo-1)*100:+.1f} to {(r.hi-1)*100:+.1f})"
a = ax[0]
for col, lo, hi, c, name, i in [('heart_share', 'heart_lo', 'heart_hi', '#1f77b4', 'Heart / (heart + cerebrovascular)', 0),
                                ('ihd_share', 'ihd_lo', 'ihd_hi', '#d62728', 'IHD / (IHD + cerebrovascular)', 1)]:
    a.fill_between(T.year, T[lo], T[hi], color=c, alpha=.25, lw=0); a.plot(T.year, T[col], 'o-', color=c, ms=4, label=f'{name}\n  odds {lab(i)}')
a.axvspan(2013.5, 2017.5, color='0.85', zorder=0)
a.set_ylabel('Proportion of deaths'); a.set_xlabel('Year'); a.set_ylim(0.30, 0.70); a.legend(frameon=False, fontsize=9, loc='upper left')
b = ax[1]
for col, lo, hi, c, name, i in [('otherheart_of_heart', 'oh_lo', 'oh_hi', '#2ca02c', 'Other heart disease (I26–I51) / all heart', 2),
                                ('illdefined_of_all', 'ill_lo', 'ill_hi', '#9467bd', 'Ill-defined causes (R00–R99) / all deaths', 3)]:
    b.fill_between(T.year, T[lo], T[hi], color=c, alpha=.25, lw=0); b.plot(T.year, T[col], 'o-', color=c, ms=4, label=f'{name}\n  odds {lab(i)}')
b.axvspan(2013.5, 2017.5, color='0.85', zorder=0)
b.set_ylabel('Proportion'); b.set_xlabel('Year'); b.set_ylim(0, 0.65); b.legend(frameon=False, fontsize=9, loc='center right')
for x, L in zip(ax, 'AB'):
    x.set_xticks(range(2011, 2025, 2)); x.spines[['top', 'right']].set_visible(False)
    x.text(-0.12, 1.04, L, transform=x.transAxes, fontsize=22, fontweight='bold')
fig.tight_layout(); fig.savefig(f'{O}/Figure_1.png', dpi=300); fig.savefig(f'{O}/Figure_1.tiff', dpi=300, pil_kwargs={'compression': 'tiff_lzw'})
print('ok')
