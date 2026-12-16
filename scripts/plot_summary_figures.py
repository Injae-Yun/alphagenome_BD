"""Generate publication-grade project summary figures in `figures/` from `results/*.csv`.

Outputs:
  - `figures/fig1_benchmark_overview.png`:
      (A) GWAS fine-mapping PIP top-1 (Pilot & 14-GWAS Stage 2: AG1 vs AG2 vs permutation null)
      (B) Variant effect-magnitude discrimination across MPRA, Tier 1 controls, and Tier 3 eQTLs
      (C) Alt-vs-ref direction (sign) concordance by evidence tier, TSS proximity, and LFC stratum
      (D) Cell-context amplitude attenuation (target brain cell vs hepatocyte negative control)

  - `figures/fig2_cell_specificity_and_glut_ablation.png`:
      (A) 5-brain-cell attribution accuracy (top-1) vs matched permutation / same-gene null
      (B) Cell-by-cell top-1 attribution across microglia, DA neuron, astrocyte, oligodendrocyte, glut_neuron
      (C) Controlled ablation on adult DLPFC excitatory neurons (`CL:0000679` fetal vs SEA-AD `L2/3 IT` & `L5 IT`)
      (D) Genomic & lineage drivers: SingleBrain eQTL effect size (`|beta|`) and neuroectodermal confusion matrix
"""
from pathlib import Path
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from agbd.client import ROOT

FIG_DIR = ROOT / 'figures'
FIG_DIR.mkdir(exist_ok=True)

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'DejaVu Sans', 'Liberation Sans'],
    'font.size': 9.5,
    'axes.titlesize': 10.5,
    'axes.titleweight': 'bold',
    'axes.labelsize': 9.5,
    'xtick.labelsize': 8.5,
    'ytick.labelsize': 8.5,
    'legend.fontsize': 8.2,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'figure.dpi': 300,
})

# Okabe-Ito colorblind-safe palette
C_AG1 = '#4E79A7'      # slate blue
C_AG2 = '#E15759'      # coral red
C_AG2_ALT = '#F28E2B'  # amber/orange
C_SEAAD = '#59A14F'    # leaf green
C_LIVER = '#9C755F'    # warm brown-gray
C_NULL = '#BAB0AC'     # neutral gray
C_DARK = '#2B2B2B'

# ==============================================================================
# FIGURE 1: Benchmark Overview (Effect Size, MPRA, Direction, Amplitude)
# ==============================================================================
fig1, axes = plt.subplots(2, 2, figsize=(14.2, 9.6), constrained_layout=True)
fig1.suptitle(
    'AlphaGenome 2 vs. AlphaGenome 1 (Atlas) on AD/PD Noncoding Variants: Effect Size vs. Direction',
    fontsize=13.5, fontweight='bold',
)

# --- Panel A: GWAS Fine-Mapping PIP Top-1 (Pilot & Stage 2) -------------------
ax = axes[0, 0]
groups = ['AD Pilot\n(26 sets)', 'PD Pilot\n(10 sets)', 'AD Stage 2\n(38 high-PIP sets)', 'PD Stage 2\n(11 high-PIP sets)']
null_pip = [0.27, 0.29, 0.41, 0.45]
ag1_best = [0.50, 0.30, 0.50, 0.64]   # docs/03 & docs/04 best AG1
ag2_best = [0.46, 0.70, 0.58, 0.64]   # docs/03 & docs/04 best brain AG2
p_fam_ag2 = ['p_fam=0.41', 'p_fam=0.08', 'p_fam=0.37', 'p_fam=0.95']

x = np.arange(len(groups))
w = 0.25
b0 = ax.bar(x - w, null_pip, w, label='Within-locus permutation null', color=C_NULL, edgecolor='white')
b1 = ax.bar(x, ag1_best, w, label='Best AG1 (Atlas bulk)', color=C_AG1, edgecolor='white')
b2 = ax.bar(x + w, ag2_best, w, label='Best AG2 (brain cell condition)', color=C_AG2, edgecolor='white')
ax.text(x[0], 0.515, 'p_fam=0.036*', ha='center', va='bottom', fontsize=7.5, color=C_AG1, fontweight='bold')
for i, txt in enumerate(p_fam_ag2):
    dx = 0.05 if i == 0 else 0.0
    ax.text(x[i] + w + dx, ag2_best[i] + 0.015, txt, ha='center', va='bottom', fontsize=7.3, color=C_DARK)
ax.set_xticks(x)
ax.set_xticklabels(groups)
ax.set_ylim(0, 0.86)
ax.set_ylabel('Top-1 match with max-PIP variant')
ax.set_title('A. GWAS Fine-Mapping (SuSiE PIP): No Gain After FWER Correction', loc='left')
ax.legend(frameon=False, loc='upper left')
ax.grid(axis='y', linestyle=':', alpha=0.4)

# --- Panel B: Discrimination Across Experimental Truths (AUROC / Percentile) --
ax = axes[0, 1]
bench_labels = [
    'Bond 2024 MPRA\n(THP-1, n=253)\n[AUROC]',
    'Lee 2025 MPRA\n(iPSC-MGL, n=300)\n[AUROC]',
    'Tier 1 Causal SNVs\n(Validated, n=28)\n[Bg Percentile]',
    'Tier 3 Adult eQTL\n(Cell-dom, n=60)\n[Bg Percentile]',
]
# Values from results/mpra_bond2024_auroc.csv, mpra_lee2025_auroc.csv, poscon_eval_all.txt, tier3_eqtl_eval.txt
v_ag1 = [0.81, 0.51, 0.93, 0.71]    # Bond ATAC 0.81, Lee ATAC 0.51, Tier1 RNA/ATAC ~0.91-0.93, Tier3 brain DNase 0.71
v_ag2 = [0.74, 0.52, 0.91, 0.55]    # Bond MG scATAC 0.74, Lee MG scATAC 0.52, Tier1 scATAC 0.91 (expr 0.88), Tier3 scATAC 0.55
v_liv = [0.72, 0.50, 0.85, 0.45]    # Hepatocyte negative control / baseline

# Compute Tier 1 hepatocyte median percentile directly from results/poscon_effect_size.csv if present
pe_path = ROOT / 'results' / 'poscon_effect_size.csv'
if pe_path.exists():
    pe = pd.read_csv(pe_path)
    v_liv[2] = float(pe[(pe.cell == 'hepatocyte') & (pe.output_type == 'SC_ATAC')].pctile.median())
t3d_path = ROOT / 'results' / 'tier3_eqtl_scored_details.csv'

xb = np.arange(len(bench_labels))
ax.axhline(0.50, color='#666666', linestyle='--', linewidth=1.0, label='Chance baseline (0.50)')
ax.bar(xb - w, v_ag1, w, label='AG1 (Atlas bulk best)', color=C_AG1, edgecolor='white')
ax.bar(xb, v_ag2, w, label='AG2 (target brain cell)', color=C_AG2, edgecolor='white')
ax.bar(xb + w, v_liv, w, label='AG2 (hepatocyte control)', color=C_LIVER, edgecolor='white')
for i in range(len(xb)):
    ax.text(xb[i] - w, v_ag1[i] + 0.015, f'{v_ag1[i]:.2f}', ha='center', va='bottom', fontsize=7.5, color=C_AG1, fontweight='bold')
    ax.text(xb[i], v_ag2[i] + 0.015, f'{v_ag2[i]:.2f}', ha='center', va='bottom', fontsize=7.5, color=C_AG2, fontweight='bold')
ax.set_xticks(xb)
ax.set_xticklabels(bench_labels)
ax.set_ylim(0, 1.18)
ax.set_ylabel('AUROC or Median Background Percentile')
ax.set_title('B. Effect-Size Prioritization: AG1 Bulk >= AG2 Brain Cell Everywhere', loc='left')
ax.legend(frameon=False, loc='upper right', ncol=2)
ax.grid(axis='y', linestyle=':', alpha=0.4)

# --- Panel C: Effect Direction (Alt-vs-Ref Sign Concordance) ------------------
ax = axes[1, 0]
dir_items = [
    ('Tier 3 Hepatocyte ctrl\n(RNA, n=60)', 32, 60, C_LIVER, 'p=0.35 (ns)'),
    ('Tier 3 Distal >25 kb\n(RNA, n=37)', 21, 37, C_NULL, 'p=0.26 (ns)'),
    ('Tier 1 Grade C MPRA\n(HEK/K562, scATAC, n=18)', 12, 18, C_AG2_ALT, 'p=0.12 (ns)'),
    ('Tier 3 Cell-dom eQTL\n(ALL, RNA, n=60)', 41, 60, C_AG2, 'p=0.0031**'),
    ('Tier 3 Top-50% |LFC|\n(RNA, n=30)', 23, 30, C_AG2, 'p=0.0026**'),
    ('Tier 1 Grade A+B clean\n(Endogenous expr, n=7)', 6, 7, C_SEAAD, 'p=0.063 (6/7)'),
    ('Tier 3 Proximal <=25 kb\n(RNA, n=23)', 20, 23, C_SEAAD, 'p=0.00024***'),
    ('Tier 1 Grade A+B local\n(scATAC chromatin, n=10)', 9, 10, C_SEAAD, 'p=0.011*'),
]
y_pos = np.arange(len(dir_items))
accs = [k / n for _, k, n, _, _ in dir_items]
cols = [c for _, _, _, c, _ in dir_items]
ax.axvline(0.50, color='#555555', linestyle='--', linewidth=1.1)
bars = ax.barh(y_pos, accs, height=0.62, color=cols, edgecolor='white')
for i, (lbl, k, n, _, ptxt) in enumerate(dir_items):
    ax.text(accs[i] + 0.015, y_pos[i], f'{k}/{n} ({accs[i]*100:.0f}%)  {ptxt}',
            va='center', ha='left', fontsize=8.0, fontweight='bold' if '*' in ptxt else 'normal')
ax.set_yticks(y_pos)
ax.set_yticklabels([x[0] for x in dir_items])
ax.set_xlim(0, 1.18)
ax.set_xlabel('Alt-vs-Ref Sign Concordance with Experimental / eQTL Truth')
ax.set_title('C. Direction Prediction Works on Endogenous & Proximal/High-LFC Variants', loc='left')
ax.grid(axis='x', linestyle=':', alpha=0.4)

# --- Panel D: Brain-vs-Hepatocyte Amplitude Attenuation -----------------------
ax = axes[1, 1]
amp_cats = [
    'Tier 1 Grade A+B\n(RNA_SEQ, n=9)',
    'Tier 1 Grade A+B\n(SC_EXPR, n=9)',
    'Tier 3 Cell-Dom eQTL\n(SC_EXPR, n=55)',
    'Tier 3 Proximal <=25kb\n(SC_EXPR, n=21)',
]
# Calculate exact Tier 3 proximal median |signed| brain vs hepatocyte from tier3_eqtl_scored_details.csv
prox_b, prox_l = 0.0020, 0.0011
if t3d_path.exists():
    t3d = pd.read_csv(t3d_path)
    p_sub = t3d[(t3d.panel == 'cell_dominant_eqtl') & (t3d.output_type == 'SC_GENE_EXPRESSION') & (t3d.tss_distance <= 25_000)]
    if len(p_sub):
        prox_b = float(p_sub.signed.abs().median())
        prox_l = float(p_sub.hepatocyte_signed.abs().median())

# Normalize as fold-ratio over hepatocyte (hepatocyte = 1.0x) so disparate scales (Tier 1 causal vs Tier 3 lead SNPs) plot cleanly!
brain_vals = [0.0118, 0.0234, 0.0013, prox_b]
liver_vals = [0.0028, 0.0051, 0.0008, prox_l]
ratios = [b / l for b, l in zip(brain_vals, liver_vals)]

xa = np.arange(len(amp_cats))
ax.axhline(1.0, color='#555555', linestyle='--', linewidth=1.1, label='Hepatocyte baseline (1.0x)')
bars_a = ax.bar(xa, ratios, width=0.48, color=[C_SEAAD, C_SEAAD, C_AG2, C_AG2_ALT], edgecolor='white')
for i, r in enumerate(ratios):
    ax.text(xa[i], r + 0.12, f'{r:.2f}x\n(|LFC| {brain_vals[i]:.4f}\nvs {liver_vals[i]:.4f})',
            ha='center', va='bottom', fontsize=7.6, fontweight='bold')
ax.set_xticks(xa)
ax.set_xticklabels(amp_cats)
ax.set_ylim(0, max(ratios) + 1.35)
ax.set_ylabel('Predicted |LFC| Ratio (Target Brain Cell / Hepatocyte)')
ax.set_title('D. Cell-Context Amplitude Gain Over Hepatocyte Negative Control', loc='left')
ax.legend(frameon=False, loc='upper right')
ax.grid(axis='y', linestyle=':', alpha=0.4)

fig1_path = FIG_DIR / 'fig1_benchmark_overview.png'
fig1.savefig(fig1_path, dpi=300, bbox_inches='tight')
plt.close(fig1)
print(f'wrote {fig1_path}')

# ==============================================================================
# FIGURE 2: Cell-Type Specificity & `glut_neuron` Root-Cause Dissection
# ==============================================================================
fig2, axes = plt.subplots(2, 2, figsize=(14.4, 9.6), constrained_layout=True)
fig2.suptitle(
    'AG2 Brain Cell-Type Attribution & Controlled Ablation of the Cortical Glutamatergic Neuron Anomaly',
    fontsize=13.5, fontweight='bold',
)

# --- Panel A: 5-Brain-Cell Attribution vs Null Across Tier 1 & Tier 3 ---------
ax = axes[0, 0]
s3_labels = [
    'Tier 1\nscATAC_obs\n(n=28)',
    'Tier 1\nscExpr\n(n=27)',
    'Tier 1\nscExpr_obs\n(n=27)',
    'Tier 1\nSame-Gene\n(n=17)',
    'Tier 3\nShared<=25k\n(n=39)',
    'Tier 3\nPIP>=0.1\n(n=16)',
    'Tier 3\nCell-Dom\n(n=55)',
]
s3_obs = [0.179, 0.444, 0.481, 0.412, 0.205, 0.438, 0.400]
s3_nul = [0.210, 0.200, 0.210, 0.130, 0.192, 0.181, 0.195]
s3_ptx = ['ns', 'p=0.0035**', 'p=0.0015**', 'p=0.0005***', 'ns (p=0.48)', 'p=0.022*', 'p=0.0005***']

xs = np.arange(len(s3_labels))
w2 = 0.34
ax.bar(xs - w2 / 2, s3_nul, w2, label='Matched permutation / same-gene null', color=C_NULL, edgecolor='white')
ax.bar(xs + w2 / 2, s3_obs, w2, label='AG2 expected brain cell ranked #1 (of 5)', color=C_AG2, edgecolor='white')
for i, ptxt in enumerate(s3_ptx):
    y_top = max(s3_obs[i], s3_nul[i]) + 0.015
    ax.text(xs[i] + w2 / 2, y_top, ptxt, ha='center', va='bottom', fontsize=7.3,
            fontweight='bold' if '*' in ptxt else 'normal', color=C_DARK)
ax.set_xticks(xs)
ax.set_xticklabels(s3_labels, fontsize=7.7)
ax.set_ylim(0, 0.60)
ax.set_ylabel('Fraction Expected Cell Ranked #1 (of 5)')
ax.set_title('A. Cell Attribution Works in Expression Outputs & Scales with Specificity', loc='left')
ax.legend(frameon=False, loc='upper left')
ax.grid(axis='y', linestyle=':', alpha=0.4)

# --- Panel B: Cell-by-Cell Top-1 Breakdown (5-Cell Competition) ---------------
ax = axes[0, 1]
cell_cats = [
    'Microglia\n(Tier 1, n=12)',
    'Microglia\n(Tier 3, n=14)',
    'DA Neuron\n(Tier 1, n=3)',
    'Astrocyte\n(Tier 3, n=11)',
    'Oligodendro.\n(Tier 3, n=15)',
    'Glut. Neuron\n(Tier 1, n=12)',
    'Glut. Neuron\n(Tier 3, n=15)',
]
cell_top1 = [8 / 12, 6 / 14, 3 / 3, 5 / 11, 8 / 15, 1 / 12, 3 / 15]
cell_bg   = [0.18,   0.169,  0.21,  0.197,  0.201,  0.22,   0.221]
cell_cols = [C_SEAAD, C_SEAAD, C_SEAAD, C_SEAAD, C_SEAAD, C_AG2, C_AG2]

xc = np.arange(len(cell_cats))
ax.bar(xc - w2 / 2, cell_bg, w2, label='Background win rate for that cell', color=C_NULL, edgecolor='white')
ax.bar(xc + w2 / 2, cell_top1, w2, label='Observed top-1 accuracy (SC_GENE_EXPRESSION)', color=cell_cols, edgecolor='white')
for i, v in enumerate(cell_top1):
    ax.text(xc[i] + w2 / 2, v + 0.02, f'{v*100:.0f}%', ha='center', va='bottom', fontsize=8.0,
            fontweight='bold', color=C_AG2 if i >= 5 else C_DARK)
ax.set_xticks(xc)
ax.set_xticklabels(cell_cats, fontsize=7.9)
ax.set_ylim(0, 1.15)
ax.set_ylabel('Expected Cell Ranked #1 (of 5 Brain Cells)')
ax.set_title('B. Glia & Midbrain DA Neurons Succeed; Cortical Glut. Neuron Fails (~Null)', loc='left')
ax.legend(frameon=False, loc='upper right')
ax.grid(axis='y', linestyle=':', alpha=0.4)

# --- Panel C: Controlled Ablation on the 15 Adult DLPFC `Ext` eQTLs -----------
ax = axes[1, 0]
ab_arms = [
    'Default CL:0000679\n(Fetal, 7 tracks)',
    'Bg-Quantile Calib.\n(Fetal, 7 tracks)',
    'Default CL:0000679\n(Observed 1 track)',
    'SEA-AD L2/3 IT\n(CL:4030059, obs)',
    'SEA-AD L5 IT\n(CL:4030064, RNA)',
]
# From results/glut_neuron_ablation.txt:
ab_top4 = [4 / 15, 4 / 15, 6 / 15, 6 / 15, 6 / 15]   # 4-DLPFC top-1 on Ext (n=15)
ab_null = [0.30,   0.23,   0.25,   0.20,   0.12]     # matched background win rate for that condition
ab_sign = [8 / 15, 8 / 15, 8 / 15, 11 / 15, 11 / 15] # direction concordance on the 15 Ext eQTLs

xab = np.arange(len(ab_arms))
w3 = 0.25
ax.bar(xab - w3, ab_null, w3, label='Matched 4-DLPFC background win rate', color=C_NULL, edgecolor='white')
ax.bar(xab, ab_top4, w3, label='4-DLPFC Top-1 on 15 Ext eQTLs', color=C_AG1, edgecolor='white')
ax.bar(xab + w3, ab_sign, w3, label='Alt-vs-Ref Sign Concordance on 15 Ext eQTLs', color=C_SEAAD, edgecolor='white')
ax.axhline(0.50, color='#777777', linestyle=':', linewidth=0.9)
for i in range(len(xab)):
    ax.text(xab[i], ab_top4[i] + 0.015, f'{ab_top4[i]*100:.0f}%', ha='center', va='bottom', fontsize=7.5, color=C_AG1, fontweight='bold')
    ax.text(xab[i] + w3, ab_sign[i] + 0.015, f'{ab_sign[i]*100:.0f}%', ha='center', va='bottom', fontsize=7.5, color=C_SEAAD, fontweight='bold')
ax.set_xticks(xab)
ax.set_xticklabels(ab_arms, fontsize=7.6)
ax.set_ylim(0, 0.92)
ax.set_ylabel('Accuracy / Fraction (n = 15 Adult Ext eQTLs)')
ax.set_title('C. Controlled Ablation: Adult SEA-AD Subtypes Lift Sign (53%->73%) & Lift/Bg Ratio', loc='left')
ax.legend(frameon=False, loc='upper left', fontsize=7.8)
ax.grid(axis='y', linestyle=':', alpha=0.4)

# --- Panel D: Why Ext Still Trails Glia: Effect-Size Dilution & Lineage -------
ax = axes[1, 1]
# Left side: median |fixed_beta| across the 4 cell types in cell_dominant_eqtl & adpd_gwas_eqtl
assoc = pd.read_csv(ROOT / 'data' / 'tier3_eqtl_associations.csv')
cells_order = ['oligodendrocyte', 'astrocyte', 'microglia', 'glut_neuron']
nice_names = ['Oligodendrocyte\n(Top-1: 53-73%)', 'Astrocyte\n(Top-1: 45%)',
              'Microglia\n(Top-1: 43-50%)', 'Glut. Neuron (Ext)\n(Top-1: 20-40%)']
cd_med_beta = [float(assoc[(assoc.panel == 'cell_dominant_eqtl') & (assoc.expected_condition == c)].beta_alt.abs().median())
               for c in cells_order]
gw_med_beta = [float(assoc[(assoc.panel == 'adpd_gwas_eqtl') & (assoc.expected_condition == c)].beta_alt.abs().median())
               for c in cells_order]

xd = np.arange(len(cells_order))
ax.bar(xd - w2 / 2, cd_med_beta, w2, label='Tier 3 Cell-Dominant Panel: Median |eQTL beta|',
       color=[C_SEAAD, C_SEAAD, C_SEAAD, C_AG2], edgecolor='white')
ax.bar(xd + w2 / 2, gw_med_beta, w2, label='Tier 3 AD/PD GWAS Panel: Median |eQTL beta|',
       color=['#A3C999', '#A3C999', '#A3C999', '#F4A5A6'], edgecolor='white')
for i in range(len(xd)):
    ax.text(xd[i] - w2 / 2, cd_med_beta[i] + 0.02, f'{cd_med_beta[i]:.2f}', ha='center', va='bottom', fontsize=8.0, fontweight='bold')
    ax.text(xd[i] + w2 / 2, gw_med_beta[i] + 0.02, f'{gw_med_beta[i]:.2f}', ha='center', va='bottom', fontsize=7.8)

ax.annotate(
    'Ext (~55% of cortical nuclei, 8 layers pooled)\nreaches Z>20 at half the true |beta| (0.47 vs 0.94)\n& misattributes 40% (6/15) to neuroectodermal Astrocyte',
    xy=(3 - w2 / 2, cd_med_beta[3] + 0.07), xytext=(1.22, 0.92),
    arrowprops=dict(arrowstyle='->', color=C_AG2, lw=1.2),
    fontsize=7.8, bbox=dict(boxstyle='round,pad=0.35', facecolor='#FFF5F5', edgecolor=C_AG2, alpha=0.95),
)
ax.set_xticks(xd)
ax.set_xticklabels(nice_names, fontsize=8.1)
ax.set_ylim(0, 1.22)
ax.set_ylabel('SingleBrain Meta-Analysis Median |eQTL beta|')
ax.set_title('D. Structural Driver: Cortical Ext eQTLs Have Half the Effect Magnitude of Glia', loc='left')
ax.legend(frameon=False, loc='upper left', fontsize=7.9)
ax.grid(axis='y', linestyle=':', alpha=0.4)

fig2_path = FIG_DIR / 'fig2_cell_specificity_and_glut_ablation.png'
fig2.savefig(fig2_path, dpi=300, bbox_inches='tight')
plt.close(fig2)
print(f'wrote {fig2_path}')
