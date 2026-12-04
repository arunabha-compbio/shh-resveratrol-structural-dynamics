import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Load PCA data
pca_path = os.path.join("data", "md_xvg", "PCA.csv")
if not os.path.exists(pca_path):
    pca_path = "PCA.csv"

data = pd.read_csv(pca_path, sep=r'\s+', names=["PC1", "PC2"], engine="python")

# Create figure and axis
fig, ax = plt.subplots(figsize=(8, 6))

# Scatter plot using Matplotlib to ensure color mapping works
sc = ax.scatter(data["PC1"], data["PC2"], c=data.index, cmap="inferno", edgecolor='black')

# Add colorbar
cbar = plt.colorbar(sc, ax=ax)
cbar.set_label("Frame Index (0-10 ns)")

# Labels & Title
ax.set_xlabel("PC1")
ax.set_ylabel("PC2")
ax.set_title("Cartesian Coordinate PCA")

# Save plot
out_path = os.path.join("figures", "PCA_plot.png") if os.path.exists("figures") else "PCA_plot.png"
plt.savefig(out_path, dpi=300)
