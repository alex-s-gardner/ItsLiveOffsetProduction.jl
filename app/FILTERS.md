# Image filters

The filter each pair's images get before correlation, and the measurements it was chosen from. The rule itself
is `correlator_filter` and `native_filter` in `src/scenes.jl`.

| Pair | Read-time filter | Correlator filter |
|---|---|---|
| Sentinel-1 | none | `Wallis(21)` |
| NISAR | none | `Highpass(5)` |
| Sentinel-2, Landsat 8/9, ASTER | none | `WallisHighpass(5)` |
| Landsat 7 before 2003-05-31 | none | `WallisHighpass(5)` |
| Landsat 7 on or after 2003-05-31 (SLC off) | `WallisGapfill(5, 0.25)` | `Highpass(5)`, zero-valued pixels invalid |
| Landsat 4/5 | `WallisHighpass(5)`, then the `Destripe` band-reject | none |

`WallisHighpass(w)` is AutoRIFT's locally normalized second-order high-pass,

    (I − 2·box_w(I) + box_w(box_w(I))) / std_w(I),

Wallis normalization of a squared box high-pass. It equals `Wallis` followed by `Highpass` of the same width
where local contrast is uniform. Near zero frequency it passes signal in proportion to f⁴, where the box
high-pass inside `Wallis` passes it in proportion to f², so it suppresses slow brightness changes between the
two dates (shading, illumination, haze) more strongly while passing the same fine texture.

A Landsat 7 SLC-off pair gets the two-pass form: its gaps are filled with unit-variance noise at the Wallis
stage, which matches a Wallis output's variance, and the correlator applies the high-pass.

## Measurements

### Optical sensors

Each optical group was correlated with `Wallis` and with `WallisHighpass` on the same pairs and the same
displacement filter. Stable-ground spread is the pooled standard deviation of the offsets over stable ground;
mosaic error is the speed-matched error against the ITS_LIVE v2.1 annual mosaic.

| Group | Pairs | Points kept | Stable-ground spread | Pairs with lower spread | Mosaic error | Runtime |
|---|---|---|---|---|---|---|
| Sentinel-2 | 60 | ×0.986 | ×0.891 | 58 | ×0.909 | ×1.00 |
| Landsat 4/5 | 53 | ×0.977 | ×0.925 | 51 | ×0.935 | ×0.97 |
| Landsat 8/9 | 54 | ×0.979 | ×0.971 | 39 | ×0.988 | ×1.00 |
| Landsat 7 before SLC failure | 29 | ×0.914 | ×0.893 | 29 | ×0.908 | ×0.99 |
| Landsat 7 SLC off | 30 | ×0.963 | ×0.984 | 22 | ×0.977 | ×0.82 |
| ASTER | 30 | ×0.904 | ×0.950 | 29 | ×0.951 | ×1.05 |

Points lost per pair range widely (to ×0.47 on one Landsat 8/9 pair). The quarter of pairs that lose the most
are low-coverage scenes (8–22% of the product grid resolved, against 20–48% for the rest) whose stable-ground
spread under `Wallis` is about twice the others', and they gain the most accuracy: over all 256 pairs the
fraction of points kept and the ratio of stable-ground spreads correlate at +0.53.

`Wallis` replaced `Highpass` for the optical sensors before this, on a similar comparison: on 60 Landsat 8/9
pairs it kept 10.6% more points at the same stable-ground spread (×1.025) and mosaic error (×0.997). `Highpass`
alone also failed badly on 4 of 30 Landsat 7 pairs (stable-ground spread 4 to 12 times that of `Wallis`).

### Sentinel-1

Sentinel-1 IW burst pairs (HH and VV; 6, 12, 18 and 24 days; eight glacier regions) were correlated with each
filter at the production displacement filter, and with `Highpass(21)` at four looser and stricter displacement
filters as well, so a filter can also be compared with `Highpass(21)` at the same number of points kept
(interpolated along those five settings). Against `Highpass(21)` on 530 pairs (291 with enough stable ground for
every filter):

| Filter | Points kept | Stable-ground spread | At equal points kept | Pairs with lower spread | Mosaic error |
|---|---|---|---|---|---|
| `Wallis(21)` | ×1.000 | ×0.944 | ×0.943 | 274 | ×0.954 |
| `WallisHighpass(21)` | ×0.999 | ×0.955 | ×0.956 | 267 | ×0.958 |
| `Wallis(11)` | ×0.966 | ×0.886 | ×0.926 | 281 | ×0.898 |
| `Highpass(11)` | ×0.979 | ×0.960 | ×0.987 | 280 | ×0.968 |
| `Highpass(5)` | ×0.893 | ×0.759 | ×0.881 | 291 | ×0.825 |
| `Highpass(41)` | ×1.004 | ×1.000 | ×0.984 | 59 | ×1.014 |

`Wallis(21)` is better at equal points kept in every time separation, region and polarization (×0.88–0.98)
except Greenland-W (×1.02, mosaic error ×0.99). Narrower filters of every type lie on the same trade of points kept
against spread as loosening or tightening the displacement filter does; widths below 7 lose 11–47% of points.
No filter at all matches `Highpass(21)` (on 26 pairs: points kept ×1.002, spread at equal points kept ×1.002,
mosaic error ×1.011), so the width-21 high-pass removes little that the normalized cross-correlation does not
already ignore; the gain comes from the local contrast normalization. Correlation takes about 1 s longer per
pair with `Wallis(21)` than with a high-pass.

NISAR was not part of this comparison.

## Not to do

A Landsat 7 pair with no SLC-off scene has no gaps. Gap-filling it and then high-passing with zero-valued pixels
invalid halves its coverage: about half of a scene's raster is the zero border.
