# Desktop redistribution notes

Each desktop package identifies its source revision in `README.txt`.
The release includes a matching source archive with the build scripts,
dependency sources and Windows installer source. The [package guide](packaging.md)
describes the tools, drivers and system packages supplied separately.

## CUDA dependencies

The Windows installer contains the application executables. It obtains
cuFFT and the CUDA runtime separately from NVIDIA or from local copies
of the original archives. It checks both the archives and the extracted
DLLs against the [pinned hashes](../packaging/windows/cuda.json).
The Windows executable imports `cufft64_12.dll`. APT supplies the CUDA
libraries for the Ubuntu DEB. The Ubuntu executable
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
   explains its view of linking and exceptions. Both the Windows installer and
   APT leave the executables linked to cuFFT. Separate downloads alone
   do not settle that question.

The package does not grant an additional CUDA linking exception.
The EMSphInx file headers name Carnegie Mellon's technology transfer
office. FFTW separately offers
[alternative terms through MIT](https://www.fftw.org/fftw3_doc/License-and-Copyright.html).
Permission for EMSphInx alone cannot change FFTW's license. NVIDIA
also provides a licensing contact in the CUDA supplement.

The Ubuntu 24.04 build used toolkit 12.0.1. Its `libcufft11` package
labels the license in `/usr/share/doc/libcufft11/copyright` as 11.6.2.
Confirm the applicable terms for those exact files before redistribution.

## Sources and notices for all editions

* Supply the [GPL text](../license.txt), copyright and change notices,
  and complete corresponding source for the build, including applicable
  dependency sources, patches and build scripts. Offer the matching
  source alongside each download. A private Git link is insufficient for
  public recipients. A public development repository is optional.
* Include the [miniz MIT notice](../include/miniz/LICENSE), the pinned
  [SHTfile BSD notice](https://github.com/EMsoft-org/SHTfile/blob/e49ad6b9229e420f334654918f9c7b0213ffe186/LICENSE)
  and the selected HDF5 release's `COPYING` file. Check bundled third-party
  components as well as the [wxWidgets binary exception](https://wxwidgets.org/about/licence/).
* Windows packages now depend on the installed Visual C++ x64 runtime.
  Use the [Microsoft installer](https://learn.microsoft.com/en-us/cpp/windows/latest-supported-vc-redist)
  when needed. The package check rejects application-local MSVC runtime
  copies. Consult the [Microsoft redistribution terms](https://learn.microsoft.com/en-us/visualstudio/releases/2022/redistribution)
  before bundling any additional Microsoft files.
* The [matching source kit](packaging.md#matching-source-archive) includes
  the project's build scripts, installer source and dependency archives.
  Review final signatures and SHA-256 checksums after packaging.

## Master patterns and example data

The default package omits the full master database. Test builds can opt in
to the EBSD portion of [SHTdatabase at 7d41f76](https://github.com/EMsoft-org/SHTdatabase/tree/7d41f7617fe0d1a3947b8fa3ef73072b90b011e4/EBSD).
Keep its [BSD 3-Clause license](https://github.com/EMsoft-org/SHTdatabase/blob/7d41f7617fe0d1a3947b8fa3ef73072b90b011e4/LICENSE),
README and citation guidance alongside the files. This permission covers
the upstream database. Check the provenance of any additional masters
separately. The example uses the nickel master from the EMSphInx repository
and six synthetic patterns. Keep private scans out of the packages.

The desktop packaging rules stage notices for the bundled dependencies.
Before publishing, check the notices and matching source archives against
the actual binaries and the toolchain used for each platform.
