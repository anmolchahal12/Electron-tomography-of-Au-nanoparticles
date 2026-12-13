# STEM electron tomography of Au core-satellite nanoparticles

Project materials for STEM electron tomography, 3D reconstruction, satellite segmentation, and atomic-resolution imaging of gold core-satellite nanoparticles prepared at IMN, FAU Erlangen. This repository contains a representative tomography dataset and an atomic-resolution image.


## At a glance

- **Tilt series:** aligned HAADF-STEM stack with a matching tilt-angle file and SerialEM metadata.
- **Reconstruction:** supplied SIRT reconstruction with 100 iterations; segmentation mask and rendered movies are included as analysis outputs.
- **HRTEM:** the requested Ceta 910 kx image, showing lattice fringes and its 5 nm scale bar.
- **Code:** the supplied interactive Python reconstruction workflow and MATLAB alignment example. The original external helper toolboxes are not bundled.

## Results

### Reconstruction and segmentation

The videos are included below with playback controls and direct file links as fallbacks.

<video src="results/tomography/reconstruction_xy.mp4" controls preload="metadata" width="100%"></video>

[Open reconstruction video](results/tomography/reconstruction_xy.mp4)

<video src="data/tomography/segmentation/segmentation.mp4" controls preload="metadata" width="100%"></video>

[Open segmentation video](data/tomography/segmentation/segmentation.mp4)

[Reconstruction and segmentation comparison](data/tomography/segmentation/reconstruction_vs_segmentation.mp4)

<video src="data/tomography/tilt_series/tilt_series.mp4" controls preload="metadata" width="100%"></video>

[Open tilt-series video](data/tomography/tilt_series/tilt_series.mp4)

The reconstruction is a scalar tomographic volume. Segmentation is a separate label volume used to delineate regions for visualization and measurement. The available files do not document the segmentation labels or provide a validated chemical map, so a segmented region should not be called Au or SiO2 from the mask alone. HAADF contrast is sensitive to atomic number and mass-thickness, but composition assignment should be supported by suitable chemical analysis (for example EDS/EELS) or other project documentation.

### Atomic-resolution image

![HRTEM image, Ceta 910 kx; 5 nm scale bar](<data/hrtem/hrtem_ceta_910kx.jpg>)

[Open the full-resolution image](<data/hrtem/hrtem_ceta_910kx.jpg>). Lattice fringes and local changes in fringe orientation/spacing can be inspected at the core-satellite interface. A crystallographic plane-spacing or orientation assignment should be made from calibrated measurements and supporting diffraction/metadata, rather than from visual appearance alone.

### Plot generation

`code/python/make_figures.py` generates a three-plane orthoslice figure and three maximum-intensity projections directly from the reconstructed MRC volume. It uses the volume voxel coordinates; physical axes are only labeled when voxel spacing is present in the MRC header. The supplied XY movie remains the source result for the existing slice-by-slice visualization.

```powershell
python -m pip install numpy matplotlib mrcfile
python code/python/make_figures.py
```

The figures are written to `results/tomography/figures/`. They are visual summaries; segmentation, intensity thresholds, and rendering choices do not create new measured evidence.

![Orthogonal central slices from the reconstruction](results/tomography/figures/orthoslices.png)

![Maximum-intensity projections along each volume axis](results/tomography/figures/max_projections.png)

## Tomography fundamentals

### Projection model and the Radon transform

In the ideal parallel-beam model, each detector pixel measures an integral of the object along one ray. For a 3D scalar density/contrast field $f(\mathbf r)$, the projection at orientation $\theta$ is

$$
p_\theta(u,v) = (\mathcal R f)(\theta,u,v) = \int_{-\infty}^{\infty} f\!\left(\mathbf r_\theta(u,v)+t\,\mathbf d_\theta\right)\,dt,
$$

where $\mathbf d_\theta$ is the beam direction and $(u,v)$ parameterize detector position. The Radon transform $\mathcal R$ maps a 3D object to all its line-integral projections. Electron tomography samples only a finite set of angles, so the inverse problem is incomplete and noisy. Tilt-axis errors, residual drift, limited angular range, and detector noise all affect the result.

For HAADF-STEM, the line-integral model is an approximation: the signal is also influenced by atomic number, mass-thickness, detector geometry, and multiple scattering. The reconstructed voxel values therefore represent reconstruction contrast, not automatically an absolute composition or density.

### Discrete forward model

After discretizing the volume into $n$ voxels and the tilt series into $m$ detector measurements, the forward model is

$$
\mathbf b = A\mathbf x + \boldsymbol\epsilon.
$$

Here $\mathbf x\in\mathbb R^n$ contains unknown voxel values, $\mathbf b\in\mathbb R^m$ contains measured projection values, $A\in\mathbb R^{m\times n}$ is the projection (system) matrix, and $\boldsymbol\epsilon$ represents noise and modeling error. An element $a_{ij}$ describes how much voxel $j$ contributes to ray measurement $i$. Reconstruction seeks a volume whose simulated projections agree with the acquired data.

### Simultaneous Iterative Reconstruction Technique (SIRT)

The equations below are written as display mathematics and should render as formatted equations on GitHub. SIRT starts from an initial estimate $\mathbf x^{(0)}$ and repeatedly compares the measured projections with projections predicted by the current estimate. Let the forward-projection residual at iteration $k$ be

$$
\mathbf r^{(k)} = \mathbf b - A\mathbf x^{(k)}.
$$

A common row- and column-normalized additive SIRT update (the form associated with Gilbert's iterative reconstruction treatment) is

$$
\mathbf x^{(k+1)} = \mathbf x^{(k)} + \lambda C A^{\mathsf T} R\left(\mathbf b-A\mathbf x^{(k)}\right),
$$

where $\lambda$ is a relaxation factor, $R=\operatorname{diag}(1/r_i)$, $C=\operatorname{diag}(1/c_j)$, $r_i=\sum_j a_{ij}$, and $c_j=\sum_i a_{ij}$. Zero-sum rows/columns are omitted or handled with zero inverse weights. Component-wise,

$$
x_j^{(k+1)} = x_j^{(k)} + \frac{\lambda}{c_j}\sum_i \frac{a_{ij}}{r_i}\left(b_i-\sum_\ell a_{i\ell}x_\ell^{(k)}\right).
$$

The steps in one iteration are:

1. **Forward project:** calculate $A\mathbf x^{(k)}$, the synthetic tilt series predicted by the current volume.
2. **Compare:** form residuals $\mathbf b-A\mathbf x^{(k)}$ for all measured rays.
3. **Backproject:** distribute each residual to voxels along its ray through $A^{\mathsf T}$, weighting by the system geometry.
4. **Normalize and update:** apply row/column sensitivity normalization and the relaxation factor to get the next volume.
5. **Repeat:** stop at the chosen iteration count or a justified convergence/stability criterion.

Unlike sequential ART updates, SIRT accumulates corrections from all projections before updating the volume. This often produces smoother, more stable updates, but does not remove ambiguities caused by missing angles or incorrect alignment. More iterations do not necessarily mean a more accurate reconstruction; iteration count and any constraints should be reported with the reconstruction.

### Missing wedge and angular coverage

The supplied tilt-angle file spans approximately $-67^\circ$ to $+67^\circ$, about 134 degrees of a 180-degree single-axis range. The unmeasured angular region is a missing wedge in Fourier space. It reduces information along particular spatial directions and can elongate structures or blur interfaces. This matters when comparing particle shape, satellite positions, or apparent gaps. Report the acquisition range alongside 3D interpretations.

## Processing overview

1. **Specimen preparation:** SEM-based pillar preparation for STEM tomography.
2. **Tilt-series acquisition:** HAADF-STEM projections acquired over tilt angle; the aligned stack and angle list are supplied for the representative dataset.
3. **Alignment:** the MATLAB example uses the `toreal-kormilina` toolbox, cross-correlation filtering, center-of-mass shifts, and repeated common-line/projection-matching steps. Drift correction and alignment quality should be checked against the source stack and metadata before reuse.
4. **Reconstruction:** the supplied Python workflow calls `englisch_toolbox` and selects GPU SIRT modes. The included reconstruction result is named `SIRT100`; its settings and parameter file should be retained with any later reprocessing.
5. **Segmentation and rendering:** a separate mask volume and supplied movies visualize reconstructed structure. Segmentation thresholds/labels should be documented before interpreting satellite counts or phase identity.
6. **Atomic-scale analysis:** the HRTEM image provides complementary 2D lattice information at the interface; it does not by itself provide the 3D orientation of every satellite.

## Repository layout

```text
.
├── code/
│   ├── matlab/align_tilt_series.m
│   └── python/
│       ├── sirt_reconstruction.py
│       └── make_figures.py
├── data/
│   ├── tomography/
│   │   ├── tilt_series/       # aligned MRC, angles, metadata, movie
│   │   ├── reconstruction/    # SIRT100 MRC volume
│   │   └── segmentation/      # mask and comparison movies
│   └── hrtem/                 # selected Ceta 910 kx image
├── results/tomography/        # supplied reconstruction movie and generated figures
├── .gitattributes             # Git LFS rules for MRC/MP4
└── README.md
```

## Reproducing the supplied workflows

### MATLAB alignment

Open `code/matlab/align_tilt_series.m` in MATLAB with the `toreal-kormilina` toolbox available. Set the environment variable `TOREAL_ROOT` to the toolbox folder before running. The example points at the included representative dataset aligned stack as a starting input; edit the `filename` variable to use an unaligned source stack when performing a fresh alignment. Review the tilt angles, axis orientation, crop, filters, excluded projections, and output path for the dataset before execution. The toolbox is not included in this repository.

### Python SIRT reconstruction

`code/python/sirt_reconstruction.py` is the supplied interactive script. It imports `englisch_toolbox`, which is not included here. Its menus support preprocessing, alignment/import, masking, reconstruction settings, resolution analysis, and export. Install/configure that project toolbox and its CUDA/Astra dependencies in the intended environment before running. The script's defaults include `SIRT3D_CUDA`, 100 reconstruction steps, GPU index 0, and a 180-degree nominal tilt range; verify these defaults against each dataset's actual metadata. No claim is made that running this script reproduces the supplied volume byte-for-byte without the original toolbox version and full parameter record.

## Data notes and sharing

- `.mrc` volumes and `.mp4` previews are tracked with Git LFS. Install Git LFS before cloning/pushing so the large assets resolve correctly.
- The largest individual file is the SIRT volume (~1.91 GB decimal), below GitHub Free/Pro's current 2 GB per-file Git LFS limit. The complete LFS set is several GB; check account storage and download-bandwidth quota before making the repository public or distributing it widely.
- This is a selected example dataset. Add further particles with consistent raw/aligned/reconstruction/segmentation folders and acquisition metadata when they are ready.
- Keep original acquisition metadata and calibration alongside derived volumes. Record voxel spacing, tilt-axis convention, preprocessing, alignment shifts, SIRT relaxation/constraints, software versions, and segmentation labels for quantitative comparisons.
- MRC header inspection of the representative dataset SIRT100 volume reports dimensions 765 x 784 x 795 voxels, float32 values, and approximately 1.398 angstrom voxel spacing on each axis (cell dimensions divided by grid size). Confirm calibration against acquisition/reconstruction metadata before quantitative measurement.
- Confirm project/institution permissions for public distribution of microscopy data and documents before publishing.

## References

- Gilbert, P. (1972). “Iterative methods for the three-dimensional reconstruction of an object from projections.” *Journal of Theoretical Biology*, 36, 105–117.
- *3D Characterization in Materials Science, SoSe 2026, Lecture 10: Reconstruction Techniques* (user-provided course PDF, dated 2026-07-14). Consult the original lecture material for its notation and course-specific derivation.
- Supplied source scripts: `SIRT.txt` and `E2_aligntiltserieswith projection.txt` from the project materials; repository copies are in `code/`.









