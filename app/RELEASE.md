# autorift_itslive

A self-contained executable that runs the ITS_LIVE offset-production chain on a pair of scenes and writes the
product netCDF. It needs no Julia installation. This file describes how to run it, what each sensor takes, and
how a release is laid out; it ships at the root of every bundle and beside the releases in S3.

## What you give it

```
autorift_itslive [<sensor>] <reference> <secondary> [<output.nc>] [options]
autorift_itslive [<sensor>] [<output.nc>] -r <scene>... -s <scene>... [options]
```

- **`<sensor>`** names the kind of pair, from the table below. Without it the sensor is the reference's: its
  Landsat mission, `S2`, `AST`, `S1` for an SLC, `S1BURST` for bursts or a list of SLC zips, `NL1` or `NL2`.
- **`<reference>` and `<secondary>`** are the two scenes. Each is its scene ID (see "Scene IDs"), a local path,
  an `s3://` URI or an `https://` URL. Landsat and NISAR are read in place, a window at a time; Sentinel-2 and ASTER bands, Sentinel-1 zip members and
  Sentinel-1 bursts are copied to scratch first. The pair is processed in acquisition order whichever scene you
  name first, and the product reports the earlier one as `id_img1`. The sensor must match the reference; for a
  NISAR pair the reference also decides the polarization (below). A scene of the wrong kind is refused with an
  error naming it.
- **`-r`/`--reference` and `-s`/`--secondary`** give the two scenes as lists instead, as HyP3 passes them:
  each scene a separate argument, or several in one separated by spaces or commas, up to the next option. A
  burst pair's bursts are listed this way; `None` lists nothing.
- **`<output.nc>`** is where the ITS_LIVE product netCDF is written, at the end of a successful run. Without it
  the product is written to the working directory under its ITS_LIVE name,
  `<earlier>_X_<later>_G0120V02_P<valid>.nc`, `<valid>` the percentage of the searched grid with a result.
- **`--bucket NAME`** and **`--bucket-prefix PREFIX`** upload the written product to
  `s3://NAME/PREFIX/<file name>` with the AWS credential chain's credentials, together with its browse image
  `<product>.png` and its thumbnail `<product>_thumb.png`. The browse is the speed `v` drawn in the ITS_LIVE
  color map, and the thumbnail is at most 100 pixels a side; both are pixel for pixel what `hyp3-autorift`
  draws. With them go the product's catalog records: its STAC item (`<product>.stac.json`) and NSIDC's
  `<product>.nc.premet` and `<product>.nc.spatial`. These are what the ITS_LIVE metadata step
  (`itslive-metadata`) writes of the product, naming it where it was published, or else where it was
  uploaded. The objects are tagged with HyP3's `file_type` (`product`, `amp-browse`, `amp-thumbnail`).
- **`--publish-bucket BUCKET`** publishes the same six files to the ITS_LIVE Open Data bucket (`its-live-data`,
  or `its-live-data-test`) under `velocity_image_pair/<platform>/v02/<region>`, the region the product's
  10° cell (`N80W040`). The upload uses `PUBLISH_ACCESS_KEY_ID` and `PUBLISH_SECRET_ACCESS_KEY` for that
  bucket alone. With `--bucket` as well, `publish_info.json`, which records where the product was published,
  is uploaded beside the product for the ITS_LIVE metadata step. `None` means no bucket, as HyP3 passes
  an unset parameter.

| sensor | reference and secondary | credentials | scratch |
|---|---|---|---|
| `L4` `L5` | two Landsat scenes; the reference is of the named mission (`L4` → Landsat 4, `L5` → Landsat 5), the secondary any Landsat 4, 5, 7, 8 or 9 scene. Each scene is its landsatlook STAC item, or its green band (`_B2.TIF`) with `_MTL.json` and `_ANG.txt` beside it | AWS | 1 GB |
| `L7` | the same, with a Landsat 7 reference and the panchromatic band (`_B8.TIF`) | AWS | 4 GB |
| `L8` `L9` | the same, with a Landsat 8 or 9 reference and the panchromatic band (`_B8.TIF`) | AWS | 5 GB |
| `S2` | two Sentinel-2 L1C products: the `B08.jp2` inside the product's `.SAFE`, or its Earth Search STAC item | none | 2.5 GB |
| `AST` | two ASTER L1T granules: each granule's `_VNIR_B03N.tif` (band 3N, 15 m) | Earthdata | 0.1 GB |
| `S1` | two Sentinel-1 IW SLC products: the `.SAFE` directory or the `.zip` | Earthdata | 30 GB |
| `S1BURST` | for each pass, the IW SLC `.zip`s its bursts are in, comma-separated, with `--subset` naming the area; or the extractor URLs of its bursts, comma-separated (`https://sentinel1-burst.asf.alaska.edu/<SLC>/IW<n>/<POL>/<index>.tiff`); or the SAFE `burst2safe` assembles. The bursts the two passes share | Earthdata | 18 GB |
| `NL1` | two NISAR RSLC `.h5` granules of one frame | Earthdata | 67 GB |
| `NL2` | two NISAR GSLC `.h5` granules of one frame | Earthdata | about 50 GB |

### Scene IDs

A scene may be named by its ID alone, and is then read from where its provider serves it:

| ID | read from |
|---|---|
| Landsat, `LC08_L1TP_021248_20210507_20210517_02_T1` | its landsatlook STAC item |
| Sentinel-2, `S2A_MSIL1C_20200624T181931_N0209_R127_T19XDJ_20200624T201221` | its `B08.jp2` in the public `s3://sentinel-s2-l1c` bucket |
| ASTER L1T, `AST_L1T_00407222024142636_20251005235025` | its `_VNIR_B03N.tif` at LP DAAC, as CMR lists it |
| Sentinel-1 SLC, `S1A_IW_SLC__1SDV_20211118T161558_20211118T161625_040628_04D1E5_D6DE` | its zip at ASF |
| Sentinel-1 burst (`S1BURST`), `S1_342239_IW3_20211202T161351_VV_3876-BURST` | its SLC's zip at ASF, which ASF's catalog (CMR) names |
| NISAR, `NISAR_L1_PR_RSLC_008_155_D_055_7700_SHNA_A_20251226T225459_20251226T225536_X05009_N_P_J_001` | its `.h5` at ASF, as CMR lists it |

A burst pair's scenes are their burst IDs, comma-separated. Each burst is read out of its SLC's zip as with
`--subset`, so a burst late in a slice costs most of its subswath's raster.

Credentials are read from the environment:

- **AWS**: Landsat is read from requester-pays `s3://usgs-landsat`, so the AWS credential chain (environment,
  `AWS_PROFILE`, or the instance role) must name an account that can pay. Run in `us-west-2` to avoid transfer
  charges.
- **Earthdata**: NISAR granules, Sentinel-1 zips and Sentinel-1 bursts are read from ASF, and ASTER bands from
  LP DAAC, with Earthdata Login.
  A burst pair from zips reads each subswath's measurement raster from its start to the last burst it needs,
  so a burst late in a slice costs most of that subswath's raster; the extractor serves each burst alone but
  generates it on first request, which can take a minute.
  Set `EARTHDATA_TOKEN`; or `EARTHDATA_USERNAME` and `EARTHDATA_PASSWORD`, which the run writes to a private
  `.netrc` of its own for the run's length; or put the `urs.earthdata.nasa.gov` entry in `~/.netrc` (or the
  file `NETRC` names).
- Sentinel-2 (the public `s3://sentinel-s2-l1c` bucket, read unsigned) and Sentinel-1 orbits (the public `s1-orbits` bucket) need none.

## Examples

Each is a pair that has run. `N` is the unpacked bundle directory (see "Getting a release").

```bash
N=autorift_itslive-<version>-<platform>
X=$N/bin/autorift_itslive
```

**Landsat** (L4 and L9 take the same form, with `L4` and `LT04` items, or `L9` and `LC09` items):

```bash
L=https://landsatlook.usgs.gov/stac-server/collections/landsat-c2l1/items
$X L5 $L/LT05_L1TP_146037_19940407_20200913_02_T1 $L/LT05_L1TP_146037_19950325_20200912_02_T1 l5.nc --scratch /mnt/nvme/scratch
$X L7 $L/LE07_L1GT_060115_20080309_20200913_02_T2 $L/LE07_L1GT_060115_20090107_20200912_02_T2 l7.nc --scratch /mnt/nvme/scratch
$X L8 $L/LC08_L1TP_021248_20210507_20210517_02_T1 $L/LC08_L1TP_021248_20220611_20220617_02_T1 l8.nc --scratch /mnt/nvme/scratch
```

**Sentinel-2** from the public `s3://sentinel-s2-l1c` bucket, by scene ID or Earth Search STAC item:

```bash
$X S2 S2A_MSIL1C_20200626T204021_N0209_R014_T07VEG_20200626T235742 \
  S2B_MSIL1C_20200701T204019_N0209_R014_T07VEG_20200701T223901 s2.nc --scratch /mnt/nvme/scratch
E=https://earth-search.aws.element84.com/v1/collections/sentinel-2-l1c/items
$X S2 $E/S2A_7VEG_20200626_0_L1C $E/S2B_7VEG_20200701_0_L1C s2.nc --scratch /mnt/nvme/scratch
```

**Sentinel-1** from ASF:

```bash
A=https://datapool.asf.alaska.edu/SLC/SA
$X S1 $A/S1A_IW_SLC__1SDV_20211118T161558_20211118T161625_040628_04D1E5_D6DE.zip \
      $A/S1A_IW_SLC__1SDV_20211130T161558_20211130T161625_040803_04D7FE_C225.zip s1.nc --scratch /mnt/nvme/scratch
```

**Sentinel-1 bursts from SLC zips**: each pass's zips, comma-separated, and a polygon (longitude, latitude)
whose bursts are correlated: each burst both passes hold at least half of whose footprint the polygon covers.
The polygon is a WKT `POLYGON` or `MULTIPOLYGON`; one crossing the antimeridian is given split at ±180°,
as OPERA stores its frames, and its pieces are rejoined.
Here OPERA frame 6527, 27 bursts across two slices of each pass:

```bash
A=https://datapool.asf.alaska.edu/SLC/SB
$X S1BURST $A/S1B_IW_SLC__1SDH_20180630T095955_20180630T100022_011601_015537_A96A.zip,$A/S1B_IW_SLC__1SDH_20180630T095929_20180630T095957_011601_015537_164D.zip \
           $A/S1B_IW_SLC__1SDH_20180712T095955_20180712T100022_011776_015AA2_1C61.zip,$A/S1B_IW_SLC__1SDH_20180712T095930_20180712T095958_011776_015AA2_0514.zip \
           frame6527.nc --scratch /mnt/nvme/scratch \
           --subset 'POLYGON ((-54.566829 68.120827, -53.843994 69.633187, -47.505678 69.239085, -48.620562 67.757728, -54.566829 68.120827))'
```

**Sentinel-1 bursts from the extractor**: the bursts of each pass, comma-separated (here IW3, VV, bursts 3 to 6 of
both passes):

```bash
R=https://sentinel1-burst.asf.alaska.edu/S1A_IW_SLC__1SDV_20211202T161342_20211202T161411_040832_04D8FA_3876/IW3/VV
S=https://sentinel1-burst.asf.alaska.edu/S1A_IW_SLC__1SDV_20211214T161341_20211214T161410_041007_04DF04_91C4/IW3/VV
$X S1BURST $R/3.tiff,$R/4.tiff,$R/5.tiff,$R/6.tiff $S/3.tiff,$S/4.tiff,$S/5.tiff,$S/6.tiff burst.nc --scratch /mnt/nvme/scratch
```

**NISAR** from ASF, an RSLC pair (`NL1`) and a GSLC pair (`NL2`):

```bash
U=https://nisar.asf.earthdatacloud.nasa.gov/NISAR
a=NISAR_L1_PR_RSLC_008_155_D_055_7700_SHNA_A_20251226T225459_20251226T225536_X05009_N_P_J_001
b=NISAR_L1_PR_RSLC_009_155_D_055_7700_SHNA_A_20260107T225459_20260107T225536_X05009_N_P_J_001
$X NL1 $U/NISAR_L1_RSLC_BETA_V1/$a/$a.h5 $U/NISAR_L1_RSLC_BETA_V1/$b/$b.h5 nl1.nc --scratch /mnt/nvme/scratch

a=NISAR_L2_PR_GSLC_003_170_D_053_7700_SHNA_A_20251028T235201_20251028T235238_X05009_N_P_J_001
b=NISAR_L2_PR_GSLC_007_170_D_053_7700_SHNA_A_20251215T235203_20251215T235240_X05009_N_P_J_001
$X NL2 $U/NISAR_L2_GSLC_BETA_V1/$a/$a.h5 $U/NISAR_L2_GSLC_BETA_V1/$b/$b.h5 nl2.nc --scratch /mnt/nvme/scratch
```

## Running it

Options: `--scratch DIR`, `--cache-io pread|mmap`, `--filter-tile N`, `--heap-hint-gib N` (default 12),
`--orbit-dir DIR` (S1), `--dem PATH` (S1, NL1), `--quiet`. `--help` lists them in full.

**Surge search.** `--surge-dt-max DAYS` and `--surge-search-range M_PER_DAY`, given together, search a pair
`DAYS` apart or closer at least `M_PER_DAY` (at most 54.8, the widest search the geogrid gives a cell) on each axis wherever the parameter files search. Both
are off by default. On 100 random dt ≤ 16 d pairs per sensor, a 30 m/day range raised the total compute by 8%
(L4/5), 26% (L7), 59% (L8/9), 54% (S2) and 47% (S1), and kept ×0.84 (L7) to ×0.99 (S2, S1) of the default's
cells: a wider window makes small chips fail the displacement filter more often, so cells move to larger chips
or drop out.

**Output and exit codes.** Each stage's time goes to stderr (`download`, `geometry`, `imagery`, `correlate`,
`package`), then `wrote <path>`. Exit `0` is success, `1` a failed run (the reason follows `error:` on
stderr), `2` a usage error.

**Threads.** If `JULIA_NUM_THREADS` is unset the executable runs itself again with `auto`, which is every core
the process may use. The measurements below use 4.

**Scratch.** `--scratch` must be on disk. The run refuses a RAM-backed `tmpfs` or `ramfs`, which includes `/tmp`
on Amazon Linux 2023. The run creates a directory of its own under it and removes it when it ends. A run killed
by a signal cannot remove its directory, so the next run on the same scratch does. A Sentinel-2 band given as
a URL is copied there first (about 125 MB each), as are the members of a Sentinel-1 zip and the bursts; the
tile caches for a NISAR pair reach tens of GB, so use local NVMe for the radar sensors.

**Resources.** Measured on a Graviton5 instance (m9gd.xlarge, 4 vCPU, 16 GiB, local NVMe) with 4 threads,
pairs drawn at random from the benchmark lists. Peak memory is the maximum resident anonymous memory.

| sensor | peak memory | peak scratch | time |
|---|---:|---:|---|
| `L4` `L5` `L7` `L8` `L9` | 5.2 GiB | 5 GB | 25 to 100 s |
| `S2` | 2.1 GiB | 2.5 GB | about 25 s |
| `S1` | 9.4 GiB | 30 GB | 2 to 3 min |
| `S1BURST` | 5.8 GiB | 18 GB | 1.5 to 4 min |
| `NL1` | 7.2 GiB (10 GiB for a large pair) | 67 GB | 1 to 17 min |
| `NL2` | 8.3 GiB (one pair) | about 50 GB* | about 25 min |

\* From an earlier run at 10 threads; the other scratch figures are the 4-thread maxima.

A 16 GiB instance with 100 GB of local scratch runs every sensor. Landsat and Sentinel-2 fit in 8 GiB. The
NISAR figures are not measured above 4 threads.

**NISAR frequency and polarization.** A NISAR product is read at frequency A, at HH if the reference lists it
and otherwise at VV. A granule with no frequency A (mode `NASV`, which acquires frequency B alone) is refused
with `<file> opens at frequency B, not A`.

**Failures that are not bugs.** A pair over no ice fails with `every search radius is zero`: the ITS_LIVE
parameter raster has no search range there. A Sentinel-1 pair whose subswaths differ in burst count is
refused. The ASF burst extractor sometimes answers a request with an HTTP or TLS error; run the pair again.

## FFTW wisdom

FFTW plans its transforms by measuring, and keeps what it learned as "wisdom". A run that starts from the
same wisdom plans every transform the same way, so its products are bit-identical to the last run's; a run that
has to measure may plan some transforms differently, and about 0.01 to 0.1% of the pixels then differ. The
executable therefore starts every run from the wisdom the bundle carries, in
`share/autorift_itslive/fftw-wisdom/`.

A file is named `<cpu>-fftw<version>.wisdom`, where `<cpu>` is the CPU model the OS reports (on Graviton, the
core name) and the version is FFTW's. A run reads only the file with its own CPU's name. It works on a
temporary copy, which is deleted when the run ends, so nothing a run measures is kept and runs do not change
the bundle.

| file | CPU | grown by |
|---|---|---|
| `neoverse-v3-fftw1.10.0.wisdom` | Graviton5 (tested on m9g, m9gd) | Landsat 4/5, 7 and 8/9, S2, S1, S1BURST, two NL1 pairs, NL2 |
| `neoverse-v2-fftw1.10.0.wisdom` | Graviton4 (tested on m8g) | Landsat 4/5, 7 and 8/9, S2, S1 |
| `AMD_EPYC_9R45-fftw1.10.0.wisdom` | AMD EPYC 9R45 (tested on m8a) | Landsat 4/5, 7 and 8/9, S2, S1, S1BURST |
| `Apple_M2_Max-fftw1.10.0.wisdom` | Apple M2 Max | the union of the wisdom the golden-case gates measured |

"Grown by" lists the runs that added plans to the file. It does not mean every pair of that sensor is
covered: plan sizes depend on a pair's chip and search sizes, and a pair the file has not seen measures its
missing plans, which can add tens of seconds. NISAR is covered on Graviton5 only.

**On any other CPU** (Graviton2 and 3, Intel, other AMD models) the bundle has no file. The run measures every
plan it needs: it is slower, and its products are only bit-reproducible against other runs that started from
the same wisdom, not against runs on another CPU. To give such a CPU a file:

1. On an instance of that type, copy the bundle's wisdom directory to a persistent one
   (`cp -r $N/share/autorift_itslive/fftw-wisdom ~/wisdom_grow`; make an empty one if you like) and
   run representative pairs, one after another, with `AUTORIFT_FFTW_WISDOM_DIR=~/wisdom_grow` set. A run with
   that variable set reads the directory and adds what it measures to it.
2. Copy the file written there (named for the CPU) into the bundle's `fftw-wisdom` directory on every instance
   of that type, or into a directory every run's `AUTORIFT_FFTW_WISDOM_DIR` points at. To make it part of the
   next release, add it to `app/wisdom/` in the repository.

Another CPU's file can be renamed to the new CPU's name to avoid measuring, but a plan tuned on one core's cache
hierarchy is a poor plan on another; treat that as a stopgap.

## Getting a release

Tagged releases are attached to the repository's GitHub Releases, each with its bundles, their `.sha256`
and a `manifest.json`. The same bundles, on `debian:bookworm-slim`, are the container image
`ghcr.io/alex-s-gardner/itsliveoffsetproduction.jl:<tag>` (`latest` for the newest tag; linux/amd64 and
linux/arm64):

```bash
docker run --rm -v "$PWD:/home/autorift/out" -w /home/autorift/out \
  ghcr.io/alex-s-gardner/itsliveoffsetproduction.jl:latest \
  S2A_MSIL1C_20200624T181931_N0209_R127_T19XDJ_20200624T201221 S2B_MSIL1C_20210614T181919_N0300_R127_T19XDJ_20210614T203037 \
  --scratch /home/autorift/scratch
```

The product is written to the mounted directory under its ITS_LIVE name. Pass credentials into the container
as environment variables (`-e AWS_PROFILE`, `-e EARTHDATA_USERNAME`, ...) as the pair needs them.

Releases also live under `s3://its-live-data/production_code/image_pair/`:

```
latest.json                                  the current version: {"version": ..., "manifest": ...}
README.md                                    this file
versions/<version>/
    autorift_itslive-<version>-<platform>.tar.zst         one bundle per platform
    autorift_itslive-<version>-<platform>.tar.zst.sha256
    manifest.json                            commit, build date, sizes, checksums, notes
```

- Versions up to `v0.1.0-29` name the bundle and its executable `autorift_itslive_production`; later ones
  `autorift_itslive`.
- `<version>` is `git describe` of the commit the bundles were built from (for example `v0.1.0-14-g9f47bbd`:
  14 commits after the `v0.1.0` tag, at commit `9f47bbd`); a tagged commit's is the tag alone. A version is written once and never overwritten;
  `latest.json` is the only object that changes.
- `<platform>` is `linux-aarch64` (AWS Graviton), `linux-x86_64` (Intel and AMD) or `macos-arm64` (Apple
  silicon). `manifest.json` records where each was built and tested.
- Each bundle runs on any CPU of its platform: it carries the code paths of Julia's own release binaries
  and chooses one at run time (`linux-x86_64`: `generic`, `sandybridge`, `haswell`, `x86-64-v4`;
  `linux-aarch64`: `generic` through `neoverse-512tvb`; `macos-arm64`: `generic`, `apple-m1`). The
  `linux-x86_64` bundle has run on an AMD EPYC 9R45 only.

Fetch, verify and unpack the current one:

```bash
S3=s3://its-live-data/production_code/image_pair
V=$(aws s3 cp $S3/latest.json - | sed -n 's/.*"version": *"\([^"]*\)".*/\1/p')
P=linux-aarch64                       # or linux-x86_64, macos-arm64
N=autorift_itslive-$V-$P
aws s3 cp $S3/versions/$V/$N.tar.zst . && aws s3 cp $S3/versions/$V/$N.tar.zst.sha256 .
sha256sum -c $N.tar.zst.sha256        # macOS: shasum -a 256 -c
zstd -dc $N.tar.zst | tar -xf -
$N/bin/autorift_itslive --help
```

## What is in a bundle

```
autorift_itslive-<version>-<platform>/
    bin/autorift_itslive     the executable
    lib/                                the runtime and its libraries (GDAL, PROJ, HDF5, NetCDF, FFTW, ...)
    share/                              data the libraries read (GDAL and PROJ data, the CA bundle, ...)
    share/autorift_itslive/fftw-wisdom/    FFTW wisdom, one file per CPU model (above)
    share/autorift_itslive/VERSION         the version every product records (autoRIFT_software_version)
    README.md                           this file
```

The directory is relocatable as a whole: move or copy it anywhere and run `bin/autorift_itslive`.
On Linux it needs only the host's C library (glibc); every other library comes from the bundle.

## Checking a bundle

`tools/release/smoke.sh <bundle>` in the repository runs one fast pair of each sensor through a bundle and
checks that each reaches its geometry stage (about a minute and a half in all). Run it on an instance of the
type you will deploy to, with the credentials above in place.
