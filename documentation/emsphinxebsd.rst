
EMSphInxEBSD
==================================================

EMSphInxEBSD is a GUI for indexing EBSD patterns using spherical harmonics, part of the `EMSphInx`_ package.

.. _EMSphInx: https://github.com/EMsoft-org/EMSphInx

Main Window
------------------------------------

The main window consists of a menu bar (top), live indexing result (left), indexing parameters (right), and progress/status bar (bottom). To index an EBSD scan first specify the parameters by editing the summary panel directly, loading a namelist file, and/or using the wizard (Menu |tri| File |tri| Wizard). Once the parameters are specified hit the 'Start' button and indexing will begin. 

Indexer initialization may take several minutes on the first run as Fourier transforms are being planned. To preplan DFTs use Menu |tri| Tools |tri| Build Wisdom.

The app resolves relative input and output paths from the folder
containing the namelist. Save As writes the resolved paths. On macOS the status bar
shows which file the app is checking. If access times out or macOS denies
access, check for a system prompt or use **Select Files** to choose the
referenced files, then retry. Selecting files in this dialog leaves the
indexing settings unchanged. The output folder must exist and be writable.

Use **Stop** to cancel a file check or indexing run. A running transform
or write may need to finish first. The app discards cancelled work before
publishing results. Once replacement of the output files starts, the app
finishes that operation.

The main window is split into 3 primary sections as seen in the screenshot below: live indexing result (left), `Parameter Summary Panel`_ (right), and status bar (bottom)

.. image:: images/emsphinxebsd/main_win.png
  :width: 600
  :alt: Main Window Screenshot

.. |tri| unicode:: U+25B6 .. right triangle

Menu Bar
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

File Menu
************************************

============= ==============================================================
**Item**      **Function**
Open...       load indexing parameters from a namelist (.nml) file
Save...       save current indexing parameters from a namelist (.nml) file
Wizard...     build indexing parameters interactively using the wizard (the wizard will be prepopulated with current values if possible)
============= ==============================================================

Tools Menu
************************************

============================ ==============================================================
**Item**                     **Function**
Clear Wisdom                 delete any accumulated wisdom, see `FFTW Words of Wisdom`_ for details about FFT wisdom
Build Wisdom...              plan DFTs sizes needed for specified bandwidths
Import Wisdom...             load DFT plan wisdom from a file (adds to existing wisdom)
Export Wisdom...             export DFT plan wisdom to a file
Convert Master Pattern...    convert an EMsoft HDF5 master pattern to SHT format
Extract Master Projection... extract a stereographic projection from an SHT file
============================ ==============================================================

Please note that wisdom is hardware specific and for best performance shouldn't be shared between platforms. 

.. _FFTW Words of Wisdom: http://www.fftw.org/fftw3_doc/Words-of-Wisdom_002dSaving-Plans.html

Help Menu
************************************

================ ==============================================================
**Item**         **Function**
About...         display information about this program
Citations...     display relevant citations - both for this program and for any currently selected master patterns
Help...          link to this documentation
================ ==============================================================

Parameter Summary Panel
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
The parameter summary panel is split into 6 sections detailed below: 

#. Input files - EBSD pattern source and simulated master pattern 
#. Pattern Processing - pattern size and image preprocessing 
#. Camera Calibration - detector geometry description 
#. Scan Information - orientation map dimensions and region of interest 
#. Indexing Parameters - spherical cross correlation and threading parameters 
#. Output Files - locations to save indexing results 

If you are uncomfortable filling parameters directly, use the wizard. 

Input Files
************************************

================ ============= =========================================
**Name**         **Type**      **Value**
patfile          file          EBSD patterns to index (*.up1,* .up2, *.ebsp, or* .h5)
patdset          string        path to patterns within hdf5 file (ignored for other formats)
masterfile       file list     spherical master pattern files to index against (.sht), first file is phase 0 in output, second file is phase 1, etc.
psymfile         file          pseudosymmetric rotations to check (optional, single phase only), see `Pseudosymmetry`_
================ ============= =========================================

Pattern Processing
************************************

============= ============ ===============================================
**Name**      **Type**     **Value**
patdims.w     integer      width of detector in pixels
patdims.h     integer      height of detector in pixels
circmask      integer      circular mask radius (-1 for no mask, 0 for inscribed circle, >0 for radius in pixels)
gausbckg      boolean      should a 2D Gaussian background be subtracted from patterns
nregions      integer      number of tiles for `adaptive histogram equalization`_ (0 for no equalization)
============= ============ ===============================================

.. _adaptive histogram equalization: https://doi.org/10.1016/S0734-189X(87)80186-X

The circular mask is centered on the detector. A positive ``circmask``
specifies the radius in input pattern pixels. The projection scales this
radius with the pattern and combines only pixels inside the circle.

Camera Calibration
************************************

========= ========= ========================================================
**Name**  **Type**  **Value**
========= ========= ========================================================
delta     real      Detector pixel size in microns
vendor    enum      Pattern center convention (EMsoft, Bruker, EDAX or Oxford)
pctr      real(3)   Pattern center coordinates in the vendor's units below
thetac    real      Camera elevation angle in degrees
========= ========= ========================================================

Detector width is the number of columns in a pattern times ``delta``.
Pattern centers are relative to the outer edges of the detector, and the
center of the first pixel is half a pixel inside them, as in EMsoft. Older
versions put the first pixel center on the edge, which stretched the patterns
by about 1 to 3%. A pattern center that gave good results with an older
version can be off by that much, so fit it again.
See the `EMsoft tutorial paper`_ for pattern center calibration and the
`EMsoft EBSD forward model paper`_ for the camera geometry.

``IndexEBSD --fit input.nml`` samples up to 512 patterns spread evenly over
the scan or the area selected by ``roimask``. It prints the fitted ``pctr``
line and leaves the input file unchanged. You can omit ``datafile`` when
fitting. The score it maximizes is
normalized by the patterns inside the detector window, so it differs from
the scores in the output of a scan.

Both mean scores use the fitted patterns that also matched at the starting
center. If only some matched, the fit reports how many were compared.
If none matched, the starting score is unavailable and the fitted score
uses all fitted patterns.

-  The fit starts from ``pctr`` and looks up to about 15% of the detector
   distance away. ``delta`` and ``thetac`` aren't fitted, so they must be right.
-  List every phase of the scan in ``masterfile``. Patterns of a missing
   phase match the wrong master pattern and can give a wrong pattern center.
-  The fit uses the scan's own settings, but at least bandwidth 113. Lower
   bandwidths don't locate the pattern center as well.
-  The standard errors don't include errors in the camera tilt or the
   master pattern.

.. _EMsoft tutorial paper: https://doi.org/10.1184/R1/7792505
.. _EMsoft EBSD forward model paper: https://doi.org/10.1017/S1431927613001840

Pattern Center Conventions:

======== ========== ================ =============== ================
**Name** **EMsoft** **Bruker**       **EDAX**        **Oxford**
pctr.x   pixels     detector widths  detector widths detector widths
pctr.y   pixels     detector widths  detector widths detector heights
pctr.z   microns    detector heights detector widths detector widths
origin   center     top left         bottom left     bottom left
======== ========== ================ =============== ================

Scan Information
************************************

=============== ============ ===================================================================================
**Name**        **Type**     **Value**
scandims.w      integer      width of scan grid in pixels
scandims.h      integer      height of scan grid in pixels
scandims.dx     real         width of grid pixel in microns
scandims.dy     real         height of grid pixel in microns
roimask         string\*     string representation of region of interest to index (or empty to index everything)
=============== ============ ===================================================================================

An empty or omitted ROI indexes the whole scan. An explicit region must
select at least one pixel, including after inversion. Pixels outside the
region and uniform patterns have phase 255 (unindexed) in HDF5.

The ROI string is a series of (x,y) image coordinates (integer pixels)
with 3 shapes defined:

#. Rectangle - first coordinate is origin, second coordinate is rectangle size
#. Ellipse - 'e' + bounding box as rectangle
#. Polygon - vertices in order (first/last point specified twice)

The region of interested can be inverted (the excluded region selected
instead of the included region) by prepending the string with 'i'. Here
are some ROI string examples:

-  only points inside the rectangle with corners at (12, 34) and (56,
   79) - "12, 34, 44, 45"
-  the same rectangle specified as a polygon - "12, 34, 12, 79, 56, 79,
   56, 34, 12, 34"
-  only points outside the circle with radius 50 and center (60, 70) -
   "ie10, 20, 100, 100"

If you're uncomfortable manipulating the ROI string please use the
wizard.

Indexing Parameters
************************************

+----------+----------+-------------------------------------------------------------------------------+
| **Name** | **Type** | **Value**                                                                     |
+----------+----------+-------------------------------------------------------------------------------+
| bw       | integer  |Spherical harmonic bandwidth. Higher values retain finer angular detail        |
|          |          |and generally require more computation and memory. The Euler grid side is      |
|          |          |at least ``2 * bw - 1``. The program rounds it up to an FFT-friendly size.     |
|          |          |Small prime factors often help the FFT. GPU throughput also depends on         |
|          |          |the master symmetry and the padded side. Test nearby values on the same        |
|          |          |patterns and check the orientations and missing matches. Examples include      |
|          |          |53, 63, 68, 74, 88, 95, 113, 120, 123, 158, 172, 203, 221 and 263.             |
+----------+----------+-------------------------------------------------------------------------------+
| normed   | boolean  |should normalized or unnormalized cross correlation be used for indexing -     |
|          |          |normalization is slightly slower but is suggested when pseudosymmetry is       |
|          |          |anticipated or to index against multiple phases                                |
+----------+----------+-------------------------------------------------------------------------------+
| refine   | boolean  |should newtons method refinement be used - slower but improves precision       |
+----------+----------+-------------------------------------------------------------------------------+
| nthread  | integer  |number of threads to index with (0 to determine from number of virtual cores)  |
|          |          |- performance peaks at ~1.5x the number of real cores                          |
+----------+----------+-------------------------------------------------------------------------------+
| batchsize| integer  |number of patterns to dispatch to a thread at once (0 to estimate a reasonable |
|          |          |number based on bw) - extremely small values will incur additional threading   |
|          |          |overhead but large values make the 'stop' button take longer to work           |
+----------+----------+-------------------------------------------------------------------------------+

Output Files
************************************

============== ============ ==============================================================================
**Name**       **Type**     **Value**
datafile       file         location to write indexing results and meta data to (required)
vendorfile     file         optional location to write vendor file (.ang or .ctf)
ipfmap         file         optional location to write Z reference IPF map (.png)
qualmap        file         optional location to write (normalized) spherical cross correlation map (.png)
============== ============ ==============================================================================

After a successful run, the desktop status bar and command line report how
many selected patterns matched. A blank pattern counts as unmatched.
Pixels outside the region of interest and missing runner-up orientations
do not enter the count. The HDF5 file records the totals in
``EMheader/SelectedPatterns`` and ``EMheader/UnmatchedPatterns``.

An unexpected indexing error stops the run before it replaces any output.
The message identifies the scan row and column, counting from one. For a
grouped search the message gives the group size and its first position.
An unavailable accelerator can still fall back to individual searches.

Parameter Wizard
------------------------------------

The EBSD namelist generation wizard has 6 panels to interactively fill the required parameters for indexing:

#. Experimental Pattern Selection
#. Master Pattern Selection
#. Detector Geometry
#. Scan Geometry
#. Indexing Parameters
#. Summary

Any error messages are displayed in the status bar (bottom left)

Experimental Pattern Selection
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: images/emsphinxebsd/pat_sel.png
  :width: 571
  :alt: Experimental Pattern Selection Screenshot

Pattern File
************************************

File to read EBSD patterns from. HDF5 (.h5, .hdf, .hdf5), EDAX (.up1,
.up2), Oxford (.ebsp), and EMsoft (.data) files are supported. The
pattern dimensions, bitdepth, and number of patterns will be determined
automatically for all files except EMsoft raw files. Additional meta
data will be parsed depending on file type

-  HDF5 EBSD scan files
-  EDAX files when there is a .ang with the same path/name
-  Oxford files when there is a .ctf with the same path/name

The following additional metadata will be read and prepopulated if
possible:

-  pattern center calibration
-  detector tilt
-  scan dimensions
-  scan pixel size
-  Pattern quality and indexing confidence maps (for ROI selection)

Pattern Info
************************************

Detector geometry will be automatically determined for most file
formats. Raw binary files require specifying the pattern size.

Image Processing
************************************

The easiest way to select parameters is with the 'Preview...' button.
When the button is clicked 'Preview Count' evenly spaced patterns will
be read from the file. The raw pattern is displayed on the left and the
processed pattern on the right. Change which pattern is displayed with
the scroll bar and adjust parameter values below. If the dialog is
closed with the 'OK' button the current values will be populated into
the wizard, otherwise they will be discarded.

If your pattern file doesn't have associated maps for ROI selection you
can tick the 'Compute Image Quality Map for ROI Selection' box to
calculate IQ during pattern loading. If the box is ticked a computed IQ
map will be available on the 'Scan Geometry' page.

.. image:: images/emsphinxebsd/pat_proc.png
  :width: 600
  :alt: Image Processing Window Screenshot

Master Pattern Selection
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: images/emsphinxebsd/mp_sel.png
  :width: 571
  :alt: Master Pattern Selection Screenshot

Indexing Master Patterns
************************************

Spherical master patterns to index against. Multiple patterns can be
selected for multi-phase indexing. The first pattern in the list is
phase 0, the second phase 1, etc. Use the up/down arrow buttons (bottom
left) to reorder patterns. Click the file browse button (bottom right) to
browse for a single master pattern file (.sht) to add to the indexing
list. Master patterns can be removed from the list by unticking the
checkbox (macOS or Linux only) or double clicking.

Master Pattern Library
************************************

In desktop packages that include the `EMsoft SHTdatabase <https://github.com/EMsoft-org/SHTdatabase>`_,
click **Load bundled** to add the included EBSD masters to the searchable list.
Search for **alpha-titanium** or **beta-Titanium**, for example, and select
the entry matching the accelerating voltage of the scan. The library
includes 10, 15, 20, 25 and 30 kV. The 20 kV titanium pair is included
only when the package contains the corrected masters. Bundled entries are loaded on demand
each time you use the wizard. Your own files remain in the saved library.
Please cite the references identified by the masters you use.

All previously used master patterns that aren't currently in the
'Indexing Master Patterns' box are listed here. Master patterns can be
sorted by clicking on the column headers:

-  File - full path the master pattern file
-  Formula - material formula string
-  Name - material/phase name
-  S.Syb - structure symbol
-  kV - accelerating voltage
-  Tilt - sample tilt (degrees)
-  Laue - crystal Laue group
-  SG# - space group number (effective for overlap patterns)

Known master patterns can be permanently removed from the list by
selecting and then pressing the delete button (bottom left). Displayed
master patterns can be filtered by file, formula, name, or s.syb with
the search bar (top). Use the search button (bottom left) to filter by
kV, Tilt, SG#, and/or composition. All master pattern files in a folder
(recursive) can be added with the directory browse button (bottom
right). Move master patterns to the indexing list by ticking the
checkbox (macOS or Linux only) or double clicking.

.. image:: images/emsphinxebsd/mp_filt.png
  :width: 600
  :alt: Library Filters Screenshot

Detector Geometry
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: images/emsphinxebsd/pat_cen.png
  :width: 571
  :alt: Detector Geometry Selection Screenshot

Pixel Size
************************************

Indexing requires the effective pixel size of the EBSD patterns in
microns. Most scintillator based detectors have a pixel size of 50-100
microns. However if the detector is binned the effective pixel size
increases by the binning factor. The unbinned detector width is read
only and specified in pixels (it is the size from the Experimental
Pattern Selection page). Consider a 640x480 detector with 50 micron
pixels used to collect patterns with 4x4 binning:

-  The pattern size is 160x120
-  The effective pixel size is 200 microns (50 \* 4)
-  The detector width is 32 mm or 32000 microns (640 \* 50 == 160 \*
   200)

'Binned Pixel Size' is the effective pixel size assuming the patterns
were collected using 'Binning' x 'Binning' camera binning. Assuming that
'Binning', 'Binned Pixel Size', and 'Detector Width' are specified, then
changing one will update the others accordingly:

-  If 'Binning' is changed 'Binned Pixel Size' will be updated to keep
   'Detector Width' constant
-  If 'Binned Pixel Size' is changed 'Detector Width' will be updated
   using the current 'Binning'
-  If 'Detector Width' is changed 'Binned Pixel Size' will be updated
   using the current 'Binning'

For the above example, the following combinations are all valid. Binning
== 1 uses the effective experimental parameters, binning == 4 allows
specifying the true pixel size, and other values are mathematically
equivalent:

======= ======================= ================= ==============
Binning Unbinned Detector Width Binned Pixel Size Detector Width
1       160 pixels              200 um            32 mm
2       320 pixels              100 um            32 mm
4       640 pixels              50 um             32 mm
8       1280 pixels             25 um             32 mm
======= ======================= ================= ==============

Pattern Center
************************************

The EMsoft pattern center is computed from the normalized pattern center
using the binned pattern dimensions and pixel size. If the vendor
dropdown is changed the normalized pattern center will be computed from
the EMsoft pattern center using the current pixel size. See the
`EMsoft tutorial paper`_ for pattern center calibration and the
`EMsoft EBSD forward model paper`_ for the geometric model.

To fit the pattern center, select a master pattern for every phase on the
previous page. Enter the pixel size, detector tilt and a starting center,
then click **Fit...**. The fit samples the selected region of interest
when available. You can also fit before entering scan dimensions or output
files. In that case the fit samples the entire pattern file.

Compare the starting and fitted coordinates, the estimated standard errors
and the two mean scores. **N/A** means none of the fitted patterns matched
at the starting center. A low fitted score can indicate a wrong center or a
missing phase. **Accept** applies the fitted coordinates in the same
convention. **Cancel** stops a running fit or discards its result.

The fit uses a minimum bandwidth of 113 and leaves the indexing bandwidth
unchanged. If you choose a higher bandwidth than the fit used, the wizard
offers to repeat the fit when you click **Next** on the Indexing Parameters
page.

.. _EMsoft tutorial paper: https://doi.org/10.1184/R1/7792505
.. _EMsoft EBSD forward model paper: https://doi.org/10.1017/S1431927613001840

Scan Geometry
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: images/emsphinxebsd/scan_dims.png
  :width: 571
  :alt: Scan Geometry Screenshot

Scan Dimensions
************************************

Specify the number or columns / rows in the EBSD map scan grid and the
grid pixel size in microns

Region of Interest
************************************

A region of interest (ROI) can be used to restrict indexing to a subset
of the scan. ROI building requires a grayscale map either computed or
loaded during experimental pattern selection. The percentage of pixel
contained in the ROI is displayed in the coverage box and the ROI can be
removed (index everything) with the clear button. To draw an ROI
interactively click the 'Select ROI...' button.

ROI Drawing Dialog
''''''''''''''''''''''''''''''''''''

.. image:: images/emsphinxebsd/roi_sel.png
  :width: 498
  :alt: ROI Drawing Dialog Screenshot

Select the ROI shape from the dropdown and draw a region accordingly.
Pixels to index are unmodified and pixels to skip are grayed. Tick the
inverted box to draw an exclusion region instead of an inclusion region.
An existing ROI can be adjusted by clicking + dragging on a handle to
change the shape or inside the selection to translate. If fine control
on ROI positioning is needed the coordinates can be edited directly on
the left.

-  Rectangle - click on origin + drag to extend (hold shift during drag
   for square)
-  Ellipse - click on bounding box origin + drag to extend (hold shift
   during drag for circle)
-  Polygon - click to start

   -  During construction

      -  click to start / add a new point
      -  hold shift to snap line to horizontal or vertical
      -  press delete to remove the most recent point
      -  right click to close shape

   -  After construction

      -  right click on a point to remove it
      -  double click on a point to duplicate it (inserted after point)

Indexing Parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: images/emsphinxebsd/idx_param.png
  :width: 571
  :alt: Indexing Parameters Screenshot

Specify the bandwidth, if normalize/unnormalized cross correlation
should be used, and if newton's method based refinement should be used.

Bandwidth
************************************

Bandwidth sets how much angular detail the spherical harmonics retain.
The default rotation grid has at least ``2 * bw - 1`` samples per Euler
angle. For a full grid with side length N, the cost of the 3D FFT grows
roughly as N\ :sup:`3` log(N). The time to index a scan also includes
pattern processing, spectrum assembly, peak search and refinement.

On the GPU, symmetry can reduce the work on one axis. For a master
with rotational order *f* around Z, the sampled correlation repeats
after ``N / gcd(N, f)`` columns. For example, a fourfold master has a
period of 225 columns at bandwidth 113 (side 225) and 60 columns at
bandwidth 120 (side 240). The larger grid can therefore run faster.

Compare nearby bandwidths separately for each master. Include noisy
areas and grain boundaries, and inspect changes in orientation and
the number of unindexed pixels. The initial grid spacing is 360° / N.
Newton refinement can locate peaks between grid points.

Master pattern symmetry
************************************

At the start of indexing, the desktop app and ``IndexEBSD`` compare each
master pattern with copies rotated by its crystal symmetries. If the
normalized autocorrelation for any rotation is below 0.95, a warning
identifies the file. Check the master before relying on the orientations.
The warning also appears when ``psymfile`` is set. Indexing continues while
the desktop warning is open.

This check catches missing symmetries. A distorted master can still have
all the expected symmetries, so passing the check does not establish its
accuracy.

Pseudosymmetry
************************************

Some master patterns nearly match themselves after a rotation that isn't a
symmetry of the crystal. Their patterns can be indexed in the
pseudosymmetric orientation by mistake. When you start indexing without
a ``psymfile``, both the desktop app and ``IndexEBSD`` check each master
pattern. They warn when the normalized autocorrelation for a
pseudosymmetric rotation reaches 0.7 or more, where 1 is a true symmetry.
Indexing continues while the warning is open.

For a single phase, the warning includes every such rotation. In the
desktop app, **Copy to Clipboard** copies the whole warning. Save just the
rotation block in a text file. The first line is ``qu``, the second is the
number of rotations and each remaining line is a quaternion ``w x y z`` in
Cartesian crystal coordinates::

    qu
    1
    0.5 0.5 0.5 0.5

In the desktop app, select the file under **Input Files** in ``psymfile``
and start indexing again. Use **Save As** to keep the setting in a
namelist. Clear the field to resume automatic warnings. On the command
line, set ``psymfile`` in the namelist to the file name relative to ``ipath``.

Some crystals have several pseudosymmetric rotations. Keep all of them in the
file, or patterns can still be indexed in the ones left out. One rotation is
enough for each: the program adds the opposite rotation and the variants that
follow from the crystal's symmetry.
It ignores turns within 1° of a crystal symmetry, including the identity.
If no usable rotations remain, indexing stops before writing any results.
Supply a different rotation or clear ``psymfile`` to resume automatic warnings.
After indexing a pattern it refines every candidate and keeps the best.
This always uses refinement and works with one master pattern at a time.

The output reserves an extra scan for each candidate. If several candidates
refine to the same orientation within about 1% of a grid step, including
crystal symmetry equivalents, only the highest score counts. Distinct
matches are ranked by score. Unused ranks have phase 255.

``Pseudosymmetry Margin`` in the first scan is the lead of the best match
over the next distinct match. Zero means a tie. A missing runner-up or
an unindexed pixel gives ``NaN``. Pixels with a small margin are ambiguous.
An inaccurate pattern center can make the wrong candidate score higher.

Polarity
************************************

Crystals without inversion symmetry can have two polarities, such as the
gallium and nitrogen faces of GaN. Their patterns look almost the same, and
indexing doesn't test both unless you ask for it. Don't rely on the polarity
of a normal scan. In simulated scans at a bandwidth of 113, more than 20% of
the GaN patterns had the wrong one.

The desktop app and ``IndexEBSD`` warn about this in the same way as for
`Pseudosymmetry`_. To test both polarities, save the rotations from the
warning as the ``psymfile``. For GaN (point group 6mm), that is 180° about x::

    qu
    1
    0 1 0 0

How well this works depends on how similar the two polarities are. These
results are for simulated patterns with noise, at a bandwidth of 113. Real
patterns can do worse.

======================= ========================== ==============================
**Crystal**             **Normalized**             **Correct polarity**
                        **autocorrelation**        **when both are tested**
GaN, ZnO, AlN, 4H-SiC   0.92 to 0.96               at least 99%
GaSb, InAs, ZnTe        0.98                       94 to 96%
Cubic BN                0.987                      90%
ZnSe                    0.996                      76%
GaAs, InSb              0.999 and higher           56 to 63%, 50% is chance
======================= ========================== ==============================

From 0.99, the warning doesn't suggest a file, because the result wouldn't be
reliable.

Some crystals also have pseudosymmetric rotations. Every combination with the
opposite polarity must then be in the file, and the polarity warning lists
them all. For chalcopyrite::

    qu
    4
    0.5 0.5 0.5 0.5
    0.707107 0 0 0.707107
    0.707107 0 0.707107 0
    0.707107 0.707107 0 0

This doesn't apply to left- and right-handed crystals such as quartz. No
rotation turns one into the other, so each needs its own master pattern.

Normalization
************************************

Using normalized spherical cross correlation is slightly slower but is
suggested when pseudosymmetry is anticipated or to index against
multiple phases.

Refinement
************************************

Newtons method refinement add some overhead but gives maximum
orientation precision. If refinement is unticked then a sub-pixel
maximum will be interpolated from the 3x3x3 box surrounding the maximum
in the Euler angle grid.

Output Files
************************************

An output data file is required and contains the indexing results as
well as all parameter metadata. A vendor file (ang or ctf) can be
optionally generated to help import results into other software
packages. Finally IPF (z reference) and spherical cross correlation maps
(png) can be optionally generated.

Summary
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. image:: images/emsphinxebsd/summary.png
  :width: 571
  :alt: Summary Screenshot

A read only summary of the generated parameters is displayed. Refer to
the `Parameter Summary Panel`_ for details.

Example Data
------------------------------------

The full 10 scan sequence used in the `indexing`_ paper `can be
downloaded here`_. The entire sequence is ~600 MB, a smaller file (~80
MB) containing only scan 10 is `also available`_. A nickel master
pattern corresponding to the scan conditions is in `the github repo`_

Reasonable selections to walk through wizard for this  dataset (only
non-default values listed):

#. Experimental Pattern Selection
   -  Pattern File: HikariNiSequence.h5 - Scan 10

#. Master Pattern Selection

   -  Indexing Master Patterns: Ni {20kV 75.7deg}.sht

#. Detector Geometry

   -  Binning: 1
   -  Binned Pixel Size: 475

#. Scan Geometry (no changes)
#. Indexing Parameters

   -  Bandwidth: 53
   -  Refinement: |check|

#. Summary (read only)

.. _indexing: https://doi.org/10.1016/j.ultramic.2019.112841
.. _can be downloaded here: https://kilthub.cmu.edu/ndownloader/files/14503052
.. _also available: http://vbff.materials.cmu.edu/wp-content/uploads/2019/10/Hikari_Scan10.zip
.. _the github repo: https://github.com/EMsoft-org/EMSphInx/blob/master/data/Ni%20%7B20kV%2075.7deg%7D.sht
.. |check| unicode:: U+2611 .. check box
