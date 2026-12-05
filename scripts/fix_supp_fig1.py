import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# ১. aln_prot_clean.fasta থেকে এক্সাক্ট ১,৪৪৯টি সিকোয়েন্সের নাম নেওয়া
valid_tips = set()
with open("../../aln_prot_clean.fasta") as f:
    for line in f:
        if line.startswith(">"):
            header = line[1:].strip().split()[0]
            valid_tips.add(header)
            valid_tips.add(header.split("|")[0])

# ২. treetime_clock_clean ফোল্ডার থেকে rtt ফাইল লোড করা
clock_dir = "../../treetime_clock_clean"
rtt_files = [f for f in os.listdir(clock_dir) if "rtt" in f.lower() and f.endswith(".csv")]
rtt_path = os.path.join(clock_dir, rtt_files[0])

df = pd.read_csv(rtt_path, comment="#")
df.columns = [c.strip() for c in df.columns]

name_col = df.columns[0]
date_col = [c for c in df.columns if "date" in c.lower()][0]
dist_col = [c for c in df.columns if "dist" in c.lower() or "root" in c.lower()][0]

# শুধুমাত্র ১,৪৪৯টি টার্মিনাল টিপস ফিল্টার করা
df["clean_name"] = df[name_col].astype(str).str.strip()
df["short_name"] = df["clean_name"].apply(lambda x: x.split("|")[0])
df = df[df["clean_name"].isin(valid_tips) | df["short_name"].isin(valid_tips)].copy()

df[date_col] = pd.to_numeric(df[date_col], errors="coerce")
df[dist_col] = pd.to_numeric(df[dist_col], errors="coerce")
df = df.dropna(subset=[date_col, dist_col]).copy()

# ৩. ম্যানুস্ক্রিপ্টের এক্সাক্ট TreeTime মান (β = 3.25e-03, root = 2011.97)
slope = 3.25e-03
root_date = 2011.97
intercept = -slope * root_date

df["predicted"] = slope * df[date_col] + intercept
df["residual"] = df[dist_col] - df["predicted"]
res_std = df["residual"].std()
df["is_outlier"] = df["residual"].abs() > (3.0 * res_std)

inliers = df[~df["is_outlier"]]
outliers = df[df["is_outlier"]]

# ৪. ক্লিন প্লট তৈরি (300 DPI, কোনো ফন্ট ওয়ার্নিং ছাড়া)
plt.rcParams["axes.edgecolor"] = "#333333"
plt.rcParams["axes.linewidth"] = 0.8

fig, ax = plt.subplots(figsize=(8.5, 5.8), dpi=300)

ax.scatter(
    inliers[date_col], inliers[dist_col],
    color="#2b7bba", alpha=0.65, s=18, edgecolors="none",
    label=f"Retained clock tips (n = {len(inliers):,})"
)

ax.scatter(
    outliers[date_col], outliers[dist_col],
    color="#d62728", alpha=0.85, s=22, edgecolors="none",
    label=f"Clock residual outliers / vaccine-like (n = {len(outliers):,})"
)

x_vals = np.array([2014.0, 2026.2])
y_vals = slope * x_vals + intercept
ax.plot(
    x_vals, y_vals, color="black", linewidth=1.8,
    label=f"Linear fit: β = {slope:.2e} subs/site/yr\nInferred root date = {root_date:.2f}"
)

ax.set_title(
    f"Root-to-Tip Temporal Divergence of Curated A(H1N1)pdm09 NA (N = {len(df):,})",
    fontsize=12.5, fontweight="bold", pad=12
)
ax.set_xlabel("Collection Date (Year)", fontsize=11, fontweight="bold", labelpad=6)
ax.set_ylabel("Root-to-Tip Genetic Distance (subs/site)", fontsize=11, fontweight="bold", labelpad=6)

ax.set_xlim(2013.8, 2026.3)
ax.set_ylim(0.00, 0.055)
ax.grid(True, linestyle="--", alpha=0.45, color="#cccccc")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

ax.legend(
    loc="upper left", frameon=True, facecolor="white",
    edgecolor="#cccccc", fontsize=9.5
)

plt.tight_layout()
plt.savefig("Supplementary_Figure_1_fixed.png", dpi=300)
print(f"SUCCESS! Saved Supplementary_Figure_1_fixed.png | Total N = {len(df)} (Retained = {len(inliers)}, Outliers = {len(outliers)})")
