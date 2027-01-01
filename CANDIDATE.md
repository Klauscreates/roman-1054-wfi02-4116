# WFI02-4116 · Candidate record

**Open for independent validation** · [Interactive report](https://klauscreates.github.io/roman-1054-wfi02-4116/) · [Follow-up issue](https://github.com/Klauscreates/roman-1054-wfi02-4116/issues/1) · [Machine-readable record](candidate.json)

| Field | Value |
| --- | --- |
| Local identifier | Roman program 1054, WFI02 detection 4116 |
| Adopted ICRS direction | RA 268.41818063°, Dec −28.85740972° |
| Reference epoch | 2026-09-15 at 22:13:08 UTC |
| Nearby bright star | HD 162720, Gaia DR3 4056608125991017728 |
| Working interpretation | Separate infrared field source |
| Confirmed source identifier | Unresolved |
| Measured distance or parallax | Unavailable |

The coordinate digits preserve the search center. Centroid errors and reference-frame systematics are much larger than the last displayed digit. The Gaia identifier belongs to HD 162720.

## Evidence

The [initial VISTA fits](physical/centroids.csv) yielded ten passing measurements over nine distinct nights from 2010 to 2018. Their median offset of 0.067″ from the later Roman direction is sensitive to the original selection. It cannot be used as the star's total motion over 16 years.

I then used [76 additional nights](epochs/new_test.csv) selected by date and image resolution. In each image the test considered local maxima around the reference direction and compared them with the moving prediction. Of the 42 nights with a maximum within 0.25″, [34 passed stricter checks](epochs/compact_test.csv). The closest peaks tend to remain near the Roman direction as HD 162720 moves. A persistent blend or position bias from bright-star glare remains possible.

## Catalog evidence

| Search | Result |
| --- | --- |
| [295 VIRCAM source lists](epochs/registrations.csv) | Among 81,065 entries, one H-band row falls within 0.25″ after registration. The image shows glare. |
| [VIRAC2 time series](epochs/epoch_candidates.csv) | Eight rejected-table assignments within 0.25″ trace to three shared measurements. No secure identification. |
| [DECaPS2](epochs/external_matches.csv) | Closest published position 0.923″ away. One g-band detection, zero accepted detections. |
| [UKIDSS GPS](epochs/external_matches.csv) | Closest published position 2.824″ away, close to HD 162720 at the 2006 epoch. |

![Six image audits with catalog rows marked by gold crosses](epochs/frames.png)

The VIRCAM lists include overlapping pointings and tiles. The VIRAC2 check used nearby parent IDs, so a detection assigned solely to a distant parent could be missed. The [ESO release notes](https://www.eso.org/rm/api/v1/public/releaseDescriptions/227#page=10) explain the shared-detection flag. The external survey searches used object catalogs, with individual-epoch tables checked for VIRCAM.

## Competing interpretations

The [seven-band aperture measurements](physical/sed.csv) constrain angular size for a specified atmosphere and extinction. A 2,800 K dwarf with 0.15 mag extinction at 1 μm and radius 0.15 R☉ would be about 100 pc away. Relaxing the extinction ceiling gives a minimum at 0.26 mag and approximately 98 pc. A 4,800 K giant behind 1.15 mag with a 7 R☉ radius gives 8.28 kpc. Adopting 10 R☉ gives 11.82 kpc. These are [conditional calculations](epochs/flux_check.csv).

The [trajectory trials](epochs/trajectories.csv) disfavor a nearby dwarf with substantial transverse speed. Slower motion is compatible with the same images. Neither the model scores nor the positional counts uniquely select a giant.

## Next observation

Obtain high-resolution images across several parallax phases and roll angles. Fit both sources and their neighbors together, test centroid bias with artificial stars, and estimate proper motion and parallax relative to local reference stars. A distance of 100 pc predicts 10 mas of parallax, compared with 0.125 mas at 8 kpc. Revisit catalog assignments with the resulting uncertainties before changing the status.
