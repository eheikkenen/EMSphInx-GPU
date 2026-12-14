# Desktop redistribution review

The quickest release path is to prepare the CPU builds and offer CUDA
build instructions alongside the source. Keep the linked CUDA binaries
for internal testing until the licensing question below is settled.
This technical review covers the dependencies in the tested builds.
Legal clearance for distribution is still open.

## Why the CUDA builds need review

The Windows executable imports `cufft64_12.dll`. The Ubuntu executable
links to `libcufft.so.11` and `libcudart.so.12`. Both also link FFTW and
include GPL-covered EMSphInx code. See the [build targets](../CMakeLists.txt)
and the [FFTW license](https://www.fftw.org/fftw3_doc/License-and-Copyright.html).

1. NVIDIA lists redistributable cuFFT and runtime files in Attachment A
   of the [CUDA 13.1.1 agreement](https://docs.nvidia.com/cuda/archive/13.1.1/eula/index.html)
   and [CUDA 12.0.1 agreement](https://docs.nvidia.com/cuda/archive/12.0.1/eula/index.html).
   The terms permit open source development and testing,
   restrict redistribution and prohibit putting the SDK under an open
   source license. Review the actual SDK version used for each release.
2. [GPLv2 sections 2, 3, 6 and 7](https://opensource.org/license/gpl-2-0)
   cover licensing the combined work, providing source and avoiding
   additional restrictions. Section 3's exception for ordinary system
   components is narrow and excludes components shipped with the
   executable. cuFFT is a separately supplied math library. We have
   no basis to assume that exception covers it.
3. The [Free Software Foundation's GPL FAQ](https://ftp6.gwdg.de/pub/gnu/www/licenses/gpl-faq.html#GPLIncompatibleLibs)
   explains its view of linking and exceptions. Moving cuFFT out of
   the ZIP or having APT download it leaves the executables linked
   to it. A separate installation alone does not settle that question.

No CUDA linking exception was found in the project or bundled FFTW
terms. Ask for a review of the specific binaries and permission from
the relevant rights holders if needed. The EMSphInx file headers name
Carnegie Mellon's technology transfer office. FFTW separately offers
[alternative terms through MIT](https://www.fftw.org/fftw3_doc/License-and-Copyright.html).
Permission for EMSphInx alone cannot change FFTW's license. NVIDIA
also provides a licensing contact in the CUDA supplement.

The Ubuntu 24.04 build used toolkit 12.0.1. Its `libcufft11` package
labels the license in `/usr/share/doc/libcufft11/copyright` as 11.6.2.
Confirm the applicable terms for those exact files before redistribution.

## What to prepare for the CPU packages

* Supply the [GPL text](../license.txt), copyright and change notices,
  and complete corresponding source for the build, including applicable
  dependency sources, patches and build scripts. Offer the matching
  source alongside each download. A private Git link is insufficient for
  public recipients. A public development repository is optional.
* Include the [miniz MIT notice](../include/miniz/LICENSE), the pinned
  [SHTfile BSD notice](https://github.com/EMsoft-org/SHTfile/blob/e49ad6b9229e420f334654918f9c7b0213ffe186/LICENSE)
  and the selected HDF5 release's `COPYING` file. Check bundled third-party
  components as well as the [wxWidgets binary exception](https://wxwidgets.org/about/licence/).
* For Windows, check the build environment's redistribution entitlement
  against the [Microsoft terms and list of redistributable files](https://learn.microsoft.com/en-us/visualstudio/releases/2022/redistribution).
  The test ZIP uses release DLLs from the Visual C++ Redist directory.
  Also review the GPL implications of including these DLLs in the ZIP.
  An alternative is to direct users to the official Microsoft runtime
  installer when the runtime is missing.

The current test archives do not contain a complete release source and
notice set. Avoid including private scans or master patterns without
separate permission to distribute them.
