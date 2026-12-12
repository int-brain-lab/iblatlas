## [1.3.2]
### Fixed
- `plots.load_slice_files` asked the S3 bucket for `atlas/<slice>_<Mapping>_paths.npy`, but the keys there are lower case, so the vectorised slices (`vector=True`) could not be downloaded to a fresh cache
- MERFISH volumes (`merfish_scrapping/02_create_volumes.py`): one hemisphere of the coronal donors was dropped in nearly every voxel (mirrored points are duplicates for `griddata`), the cells are now folded at the midline (`BrainAtlas.midline_x`) and both hemispheres pooled before interpolation, all types are interpolated from a single triangulation (minutes instead of hours); the volumes need to be regenerated

## [1.3.1]
### Fixed
- `AllenAtlas` lateralization: the left and right labels were split at bregma instead of the midline, so 3 columns (10 um) and 1 column (25 um) next to the midline carried the left sign. The cached label lookup file is now `annotation_<res>_lut_v02.npz`, and is recomputed on first use
### Added
- `Ephys100` and `EphysCosmos` mappings (and `-lr` versions): optimal cuts of the ontology tree on ephys-atlas features, EphysCosmos separates pons and medulla
- `Qiu2018Atlas` and `Dorr2008Atlas`: the Toronto and Needles MRI scalings plus a 5° pitch around Bregma to level the Bregma-Lambda surface, as in Pinpoint
- `affine` argument in `BrainCoordinates`, `BrainAtlas` and `AllenAtlas`: a (3, 3) linear transform (e.g. a rotation) applied around Bregma after the scaling
- `BrainAtlas.midline_x`: the ML coordinate (m, relative to the atlas origin) of the plane about which the atlas is mirror-symmetric, -44 um for the Allen CCF; see `ALLEN_CCF_MIDLINE_ML_UM` for the Allen CCF at every resolution (#41)
### Changed
- `BrainAtlas` is now an abstract class: child classes must define the `imidline` property, the ML volume index of the midline. `AllenAtlas` and `FranklinPaxinosAtlas` do, and `iblatlas.genomics.agea.AGEAAtlas` replaces the direct `BrainAtlas` of `agea.load_atlas`
- `BrainCoordinates` is now defined by a single (4, 4) `matrix`. `dx`, `x0`... and the per-axis methods (`x2i`, `xscale`, `xlim`...) are unchanged for axis-aligned atlases, and raise a `ValueError` for an axis mixed with others by a rotation

## [1.3.0]
### Fixed
- `merfish.load_volume(label='processed')` dropped the last 5 types at every taxonomy level instead of the
  non-neuronal ones: at the subclass level it removed the immune subclasses but kept 18 glial and vascular ones.
  The non-neuronal types are now flagged from the taxonomy tables with the new `merfish.is_non_neuronal()`
### Added
- `merfish.load_volume(include_non_neuronal=True)` keeps the non-neuronal types in the processed volume,
  normalized as proportions among all cells instead of among neurons
- `iblatlas.genomics.lipids.load_volume()` to load lipid volumes from the Lipid Brain Atlas (CC-BY 4.0)

## [1.2.1]
### Fixed
- `BrainRegions.get()` returned only the first character of `name`/`acronym` for a single region id
- atlas GUI: fixed tooltips

## [1.2.0]
### Added
- `iblatlas.connectivity.mesoscale` to load the Oh/Knox regularized-regression mesoscale
  connectivity matrix (regionalized, with per-structure volumes) and the Harris et al. (2019)
  cortico-thalamic hierarchy scores

## [1.1.0]
### Added
- `iblatlas.genomics.merfish.load_volume` to load MERFISH cell-type density volumes, denoised by default

## [1.0.0]
### Added
- `CITATION.cff` citation file for the repository

## [0.10.0]
### Modified
- attempt redownload of Allen atlas volume if file unreadable

## [0.9.0]
### Added
- `iblatlas.atlas.streamlines.xyz_to_depth` possible to get both absolute and percentage cortical depth.
- merfish folder on AWS contains generated volumes

### Modified
- `iblatlas.atlas.streamlines` has its own package.

## [0.8.0]
### Added
- `iblatlas.atlas.tilt_spherical` allows to recompute spherical coordinates after tilting the brain
- documented the creation of merfish volumes in ./iblatlas/genomics/merfish_scrapping/02_create_volumes.py
### Fixed
- `iblatlas.gui.atlasview` syntax is now compatible with Python 3.10
- `iblatlas.atlas.xyz_to_depth` allows for duplicate ixyz indices in the volume

## [0.7.0]
### Added
- `iblatlas.atlas.xyz_to_depth` a lookup from xyz coord to depth in cortex
### Modified
- Moved `iblatlas.plots.get_bc10` to `iblatlas.atlas.get_bc`

## [0.6.0]
### Added
- `iblatlas.genomics.agea` option to load pre-processed volume
- `iblatlas.gui.atlasview` QT-based GUI to explore the Allen Atlas

## [0.5.7]
### Modified
- `iblatlas.plots.plot_scalar_on_slice` option to add mask with specific color when using vector=True

## [0.5.6]
### Bugfix
- Cast list to numpy array for compatibility with numpy 2.0

## [0.5.5]
### Modified
- removed instances of `np.NaN` to replace with `np.nan` for numpy 2.0 compatibility
- set python 3.10 as minimum python version

## [0.5.4]
### Modified
- `iblatlas.plots.plot_swanson_vector` option to show colorbar

## [0.5.3]
### Modified
- `iblatlas.plots` uses matplotlib.colormaps.get_cmap instead of deprecated cm.get_cmap

## [0.5.2]
### Modified
- `iblatlas.plots` uses colors.get_cmap instead of deprecated colors.get_cmap

## [0.5.1]
### Modified
- `iblatlas.genomics.merfish.load` does not return an error when dask is installed but
dask.dataframe is not.

## [0.5.0]
### Added
- `iblatlas.genomics.merfish` module for working with the Allen gene expression
 atlas in the `iblatlas.genomics.merfish` module

## [0.4.0]
### Added
- `iblatlas.genomics.agea` module for working with the Allen gene expression
 atlas in the `iblatlas.genomics.agea` module
### Modified
- slices of the atlas are now always returned with consistent sizes regardless of the volume layout on disk
- atlases now can have an extra dimension in the image volume, to allow for multiple layers

## [0.3.0]
### Modified
- Insertion._get_surface_intersection: can return None if and when mode is not set to raise and insertion is not intersecting with any surface
- BrainAtlas.mask(): method that computes a mask of the convex brain volume shape

## [0.2.1]

### Modified
- HOTFIX: Pass reg id into polygon functions in plot_scalar_on_slice

## [0.2.0]

### Modified
- Changed packaging from setup.py to pyproject.toml

## [0.1.1]

### Modified
- Change examples and docstrings to reference iblatlas instead of ibllib

## [0.1.0]

### Added
 - Atlas files that were located in the ibllib github repository. These include all files
   in the ibllib.atlas module, in examples.atlas and ibllib.tests.test_atlas.py
