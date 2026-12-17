# Image filters

The filter each pair's images get before correlation, and the measurements it was chosen from. The rule itself
is `correlator_filter` and `native_filter` in `src/scenes.jl`.

| Pair | Read-time filter | Correlator filter |
|---|---|---|
| Sentinel-1, NISAR | none | `Highpass` (width 21 for Sentinel-1) |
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

## Not to do

A Landsat 7 pair with no SLC-off scene has no gaps. Gap-filling it and then high-passing with zero-valued pixels
invalid halves its coverage: about half of a scene's raster is the zero border.
