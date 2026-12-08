#!/usr/bin/env python3
"""Bar chart of same-sign (and opposite-sign) misclassification rates
per model, from tmva/plots/poster/samesign_misclassification.csv."""

import pandas as pd
import matplotlib.pyplot as plt

CSV_PATH = "tmva/plots/poster/samesign_misclassification.csv"
OUT_PATH = "tmva/plots/poster/samesign_fraction.png"

df = pd.read_csv(CSV_PATH)
df["model"] = df["mode"] + "\n" + df["bin"]

fig, ax = plt.subplots(figsize=(14, 6))
x = range(len(df))
width = 0.35

ax.bar([i - width / 2 for i in x], df["fracSS_predicted_signal"] * 100,
       width=width, label="Same-sign (charge-forbidden)", color="crimson")
ax.bar([i + width / 2 for i in x], df["fracOS_predicted_signal"] * 100,
       width=width, label="Opposite-sign (combinatoric)", color="gray")

ax.set_xticks(list(x))
ax.set_xticklabels(df["model"], rotation=45, ha="right", fontsize=8)
ax.set_ylabel("Background predicted as signal [%]")
ax.set_title(f"Misclassification rate at signal efficiency = "
             f"{df['effS_target'].iloc[0]:.0%}")
ax.legend()
fig.tight_layout()
fig.savefig(OUT_PATH, dpi=150)
print(f"Wrote {OUT_PATH}")