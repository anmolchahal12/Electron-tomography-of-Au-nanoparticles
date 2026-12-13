"""Create orthoslice and maximum-intensity projection previews from an MRC volume."""
from pathlib import Path
import matplotlib.pyplot as plt
import mrcfile
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
VOLUME = ROOT / "data" / "tomography" / "reconstruction" / "reconstruction_sirt100.mrc"
OUT = ROOT / "results" / "tomography" / "figures"
OUT.mkdir(parents=True, exist_ok=True)

with mrcfile.open(VOLUME, permissive=True) as mrc:
    volume = np.asarray(mrc.data, dtype=np.float32)
    voxel = mrc.voxel_size
    spacing = (float(voxel.x), float(voxel.y), float(voxel.z))

nz, ny, nx = volume.shape
z0, y0, x0 = nz // 2, ny // 2, nx // 2
sample = volume[::max(1, nz // 64), ::max(1, ny // 64), ::max(1, nx // 64)]
vmin, vmax = np.nanpercentile(sample, (1, 99.7))
unit = "angstrom" if all(s > 0 for s in spacing) else "voxel"

fig, axes = plt.subplots(1, 3, figsize=(12, 4), constrained_layout=True)
views = [
    (volume[z0, :, :], "XY mid-slice", "x", "y", spacing[0], spacing[1]),
    (volume[:, y0, :], "XZ mid-slice", "x", "z", spacing[0], spacing[2]),
    (volume[:, :, x0], "YZ mid-slice", "y", "z", spacing[1], spacing[2]),
]
for ax, (plane, title, xlabel, ylabel, dx, dy) in zip(axes, views):
    extent = (0, plane.shape[1] * dx, 0, plane.shape[0] * dy) if dx > 0 and dy > 0 else None
    ax.imshow(plane, cmap="gray", origin="lower", vmin=vmin, vmax=vmax, extent=extent)
    ax.set(title=title, xlabel=f"{xlabel} ({unit})", ylabel=f"{ylabel} ({unit})")
fig.suptitle("SIRT reconstruction: central orthogonal slices")
fig.savefig(OUT / "orthoslices.png", dpi=220)
plt.close(fig)

fig, axes = plt.subplots(1, 3, figsize=(12, 4), constrained_layout=True)
projections = [
    (np.nanmax(volume, axis=0), "Maximum projection along z"),
    (np.nanmax(volume, axis=1), "Maximum projection along y"),
    (np.nanmax(volume, axis=2), "Maximum projection along x"),
]
for ax, (projection, title) in zip(axes, projections):
    ax.imshow(projection, cmap="gray", origin="lower", vmin=vmin, vmax=vmax)
    ax.set(title=title, xlabel="pixel", ylabel="pixel")
fig.suptitle("SIRT reconstruction: maximum-intensity projections")
fig.savefig(OUT / "max_projections.png", dpi=220)
plt.close(fig)
print(f"Wrote figures to {OUT}")




