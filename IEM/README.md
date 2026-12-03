# Contributing

* Use CLion (preferred) or other CMake supporting IDE
* If using CLion's generated profiles, add the proper vcpkg triplet to the CMake options (e.g. `-DVCPKG_TARGET_TRIPLET=x64-mingw-dynamic` for mingw)
* If using the CMakePresets.json from this repo, make sure your environemnt has a variable called `VCPKG_ROOT`. You should just add this to your system variables or your bash profile