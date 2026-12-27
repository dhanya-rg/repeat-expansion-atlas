import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from pathlib import Path

df = pd.read_csv("02_data/processed/repeat_stability_scores.csv")
out_dir = Path("04_figures")
out_dir.mkdir(parents=True, exist_ok=True)
sns.set_theme(style="whitegrid", font_scale=1.1)

# Figure 2: G4 Propensity Score vs Repeat Count
plt.figure(figsize=(8, 5))
sns.lineplot(data=df, x="Repeat_Count", y="Max_G4_Score", hue="Locus", marker="o", linewidth=2.2)
plt.title("Predicted G-Quadruplex Propensity Across Repeat Lengths")
plt.xlabel("Repeat Copy Number")
plt.ylabel("Max G4Hunter-Style Score (Window = 25 bp)")
plt.legend(title="Locus (Motif)", bbox_to_anchor=(1.02, 1), loc="upper left")
plt.tight_layout()
plt.savefig(out_dir / "Figure2_G4_propensity.png", dpi=300)
plt.close()

# Figure 3: GC Content (%) by Locus
gc_summary = df.groupby("Locus", as_index=False)["GC_Percent"].mean().sort_values("GC_Percent", ascending=False)
plt.figure(figsize=(7, 4.5))
sns.barplot(data=gc_summary, x="Locus", y="GC_Percent", hue="Locus", palette="muted", legend=False)
plt.title("GC Content (%) Across Repeat Expansion Motifs")
plt.xlabel("Locus (Motif)")
plt.ylabel("GC Content (%)")
plt.xticks(rotation=20, ha="right")
plt.ylim(0, 100)
plt.tight_layout()
plt.savefig(out_dir / "Figure3_GC_content.png", dpi=300)
plt.close()

print("Saved Figure2_G4_propensity.png and Figure3_GC_content.png to 04_figures/")
