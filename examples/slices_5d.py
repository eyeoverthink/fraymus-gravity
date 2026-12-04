"""v1 slices + 17D random-data projections (the original demo)."""
import numpy as np
import matplotlib.pyplot as plt
from fraymus import fraymus_v1

x = np.linspace(-10, 10, 100)
y = np.linspace(-10, 10, 100)
X, Y = np.meshgrid(x, y)

slices = [(0, 0, 0), (5, 0, 0), (0, 5, 0), (0, 0, 5)]
fig, axs = plt.subplots(2, 2, figsize=(12, 10))
for ax, (z, t, w) in zip(axs.flat, slices):
    cs = ax.contourf(X, Y, fraymus_v1(X, Y, z, t, w), cmap='viridis')
    fig.colorbar(cs, ax=ax)
    ax.set_title(f"Slice at z={z}, t={t}, w={w}")
    ax.set_xlabel("X Axis"); ax.set_ylabel("Y Axis")
plt.suptitle("Fraymus AI Quantum Gravity in 5D Space", fontsize=14)
plt.tight_layout()
plt.savefig("outputs/fraymus_5d_slices.png", dpi=150)

# 17D random data, 3D projections
data = np.random.randn(1000, 17)
for i, d in enumerate([(0, 1, 2), (3, 4, 5), (6, 7, 8), (9, 10, 11), (12, 13, 14)]):
    fig = plt.figure(figsize=(8, 6))
    ax = fig.add_subplot(111, projection='3d')
    ax.scatter(data[:, d[0]], data[:, d[1]], data[:, d[2]], alpha=0.5)
    ax.set(xlabel=f'Dim {d[0]}', ylabel=f'Dim {d[1]}', zlabel=f'Dim {d[2]}',
           title=f'Projection of 17D Data on {d}')
    plt.savefig(f"outputs/fraymus_17d_proj_{i}.png", dpi=150)
print("saved slices + projections")
