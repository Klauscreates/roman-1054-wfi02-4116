# Roman 1054 · WFI02-4116

**An infrared candidate near HD 162720**  
**[Open the interactive report ↗](https://klauscreates.github.io/roman-1054-wfi02-4116/)** · [Candidate record](CANDIDATE.md) · [Open investigation](https://github.com/Klauscreates/roman-1054-wfi02-4116/issues/1) · [Data and code](https://github.com/Klauscreates/roman-1054-wfi02-4116/releases/tag/v1.0.0)

Does this faint peak move with the bright star beside it? The VISTA images favor a separate field source. Its catalog identity, distance and stellar type remain unresolved.

[![Explore the 76-night viewer in the interactive report](docs/vista-comparison.png)](https://klauscreates.github.io/roman-1054-wfi02-4116/)

The cyan circle marks the sky position measured in the Roman analysis. The dashed circle shows where the peak should be if it moved alongside HD 162720 at a constant relative position. The white cross marks HD 162720. North is up and east is left.

## What repeated across 76 additional nights?

| Test | Result |
| --- | --- |
| Pixel peak within 0.25″ of the fixed direction | 42 nights |
| Also passed shape and contrast checks | 34 nights on two detectors |
| Pixel peak at the co-moving prediction | 0 nights |
| Strongest of 33 comparison directions | 6 nights |

The observations are affected by glare, saturation and crowding. These counts measure positional coincidences. They cannot establish a discovery probability. Earlier surveys contain ambiguous detections nearby, so a claim of a previously uncatalogued star would be premature.

## Explore the investigation

1. [Explore the interactive report](https://klauscreates.github.io/roman-1054-wfi02-4116/) in a browser. Step through all 76 nights, toggle the predicted positions and adjust the assumed stellar radii. No installation or sign-in is required. A [downloadable report](https://github.com/Klauscreates/roman-1054-wfi02-4116/releases/download/v1.0.0/WFI02-4116-report.html) preserves the original offline analysis.
2. Read the [candidate record](CANDIDATE.md) for the position, survey checks and competing explanations. The same record is available as [JSON](candidate.json).
3. Follow the [reproduction guide](REPRODUCE.md) to run the checks from the preserved data. The release includes all three stages of the investigation.
4. Track the missing evidence in [issue #1](https://github.com/Klauscreates/roman-1054-wfi02-4116/issues/1).

## How far away could it be?

A dwarf at 100 pc with a transverse speed of 30 km/s would move about 1″ in 16 years. None of the tested directions at that speed reproduced the observed peaks. A slowly moving dwarf still fits, as does a distant giant. A parallax measurement is needed to distinguish them.

![Matching nights for trial trajectories at 100 pc and 8 kpc](epochs/motion.png)

## Data credits

This research uses the project's Roman WFI program 1054 measurements and data obtained from the ESO Science Archive Facility. VISTA observations at Paranal include [VVV, 179.B-2002](https://doi.eso.org/10.18727/archive/67) and [VVVX, 198.B-2004](https://doi.eso.org/10.18727/archive/68). The time-series catalog is [VIRAC2, Smith et al. (2025)](https://arxiv.org/abs/2501.06295).

Additional sources include ESA Gaia DR3, the SVO Filter Profile Service, PHOENIX models, the Legacy Surveys viewer, and the NOIRLab Astro Data Lab [DECaPS2](https://datalab.noirlab.edu/data/decaps) and [UKIDSS GPS DR11+](https://datalab.noirlab.edu/data/ukidss) tables. See the [Roman dataset records](provenance.json) and [VISTA inventory](epochs/all_index.csv) for provenance. The project identifier is local to this analysis.
