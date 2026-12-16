# Figure 1: cytokine secretion by GM-CSF vs M-CSF macrophages (n = 6 per group)
# Run in Google Colab or any Python 3 setup with numpy, scipy and matplotlib.
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from scipy import stats

# ---------- 1. DATA (pg/ml, 6 replicates each) ----------
stimuli = ["Control", "Man-LAM", "ESAT-6", "hsp", "Mycolic acid"]
labels  = ["Control", "Man-LAM", "ESAT-6", "hsp", "Mycolic\nacid"]

mcsf = {
 "IL-18": [[7,7,7,7,7,7],[2515,2659,2538,3298,2874,3020],[2270,2336,2507,2990,3002,2982],
           [1749,1930,1769,1758,1870,1830],[24,35,23,43,32,35]],
 "IL-12": [[27,26,26,33,33,34],[382,388,387,404,415,406],[59,57,56,63,62,66],
           [397,423,414,389,437,313],[36,27,40,31,43,49]],
 "IL-10": [[20,10,10,50,7,10],[1390,1400,1390,1420,1380,1390],[140,160,140,60,50,50],
           [1170,1150,1160,1140,1140,1150],[630,620,640,590,580,590]],
}
gmcsf = {
 "IL-18": [[111,114,111,62,64,70],[7104,7005,6969,5285,5067,5110],[857,886,881,824,885,828],
           [9533,7639,8557,9140,8569,8627],[4705,4334,4186,3983,4106,3699]],
 "IL-12": [[5,4,6,7,7,7],[1915,1777,1696,2078,2424,2822],[2028,1855,2027,1958,2240,2898],
           [53,56,56,62,63,62],[158,159,159,152,153,170]],
 "IL-10": [[2,7,7,5,7,10],[47,45,46,45,44,44],[12,14,15,13,17,17],
           [45,50,40,56,59,62],[12,11,11,9,11,11]],
}

# ---------- 2. SETTINGS ----------
COL_GM, COL_M = "#D55E00", "#0072B2"      # colour-blind-friendly orange / blue
plt.rcParams.update({"font.size": 9, "axes.linewidth": 0.8})

def stars(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"

# ---------- 3. PLOT ----------
fig, axes = plt.subplots(1, 3, figsize=(11, 3.9), dpi=300)
rng = np.random.default_rng(1)          # fixed seed so the dot jitter is reproducible
w = 0.36                                 # bar width

for ax, cyto, letter in zip(axes, ["IL-18", "IL-12", "IL-10"], "ABC"):
    for i, name in enumerate(stimuli):
        gm = np.array(gmcsf[cyto][i], float)
        m  = np.array(mcsf[cyto][i], float)

        for offset, d, colour in ((-w/2, gm, COL_GM), (w/2, m, COL_M)):
            ax.bar(i + offset, d.mean(), w*0.95, bottom=1, color=colour, alpha=0.85,
                   edgecolor="black", linewidth=0.6, zorder=2)
            ax.errorbar(i + offset, d.mean(), yerr=d.std(ddof=1), color="black",
                        capsize=2.5, lw=0.8, capthick=0.8, zorder=4)
            ax.scatter(i + offset + rng.uniform(-0.07, 0.07, len(d)), d, s=7,
                       color="white", edgecolor="black", linewidth=0.5, zorder=5)

        # Welch's unpaired t-test (equal_var=False), uncorrected, GM-CSF vs M-CSF
        p = stats.ttest_ind(gm, m, equal_var=False)[1]
        print(f"{cyto:6s} {name:13s} p = {p:.2e}  {stars(p)}")
        top = max(gm.mean()+gm.std(ddof=1), m.mean()+m.std(ddof=1), gm.max(), m.max())
        ax.plot([i - w/2, i + w/2], [top*1.25]*2, color="black", lw=0.7)
        ax.text(i, top*1.3, stars(p), ha="center", va="bottom", fontsize=8 if p < 0.05 else 7)

    ax.set_yscale("log")
    ax.set_ylim(1, 6e4)
    ax.set_xticks(range(5))
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel(f"{cyto} (pg/ml)")
    ax.set_title(cyto, fontsize=10, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.text(-0.2, 1.05, letter, transform=ax.transAxes, fontsize=13, fontweight="bold")

fig.legend(handles=[Patch(fc=COL_GM, ec="k", label="GM-CSF macrophages"),
                    Patch(fc=COL_M,  ec="k", label="M-CSF macrophages")],
           loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.02))
plt.tight_layout(rect=(0, 0.05, 1, 1))

# ---------- 4. SAVE ----------
plt.savefig("Figure1_cytokines.png", bbox_inches="tight")
plt.savefig("Figure1_cytokines.pdf", bbox_inches="tight")
plt.show()

# In Google Colab, uncomment these two lines to download the files:
# from google.colab import files
# files.download("Figure1_cytokines.png"); files.download("Figure1_cytokines.pdf")
