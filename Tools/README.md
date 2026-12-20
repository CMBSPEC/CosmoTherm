# Scattering packages

The links beside CSpack and DCpack on GitHub open the exact revisions
recorded by CosmoTherm. Run these commands from the CosmoTherm root.

```sh
make CSpack DCpack
make CSpack-version DCpack-version
```

The first command fills both directories at the recorded versions. The
second shows the recorded commits and the local versions. An ordinary
build fetches CSpack automatically. DCpack is optional and fetching it
leaves the solver's double Compton rates unchanged.

## Choose a release

Each command accepts a tag or a full commit ID. Omit the version to select
the latest commit on that package's `master` branch.

```sh
make update-CSpack CSPACK_VERSION=v1.2
make update-DCpack DCPACK_VERSION=v2.0
```

After changing CSpack, rebuild with `make` or reinstall the Python interface.
Save any local changes in the package before switching versions.

## Share a version change

Commit the submodule and its matching version file together. Git uses
the submodule to display the source link. The build also needs the commit
ID in source archives that have no Git metadata. Stage the pair for the
package you changed.

```sh
git add Tools/CSpack cmake/CSpack.commit
git add Tools/DCpack cmake/DCpack.commit
```

See the [installation guide](../README.md#scattering-packages) for clone,
offline build and CMake instructions.
