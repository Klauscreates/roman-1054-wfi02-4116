# Reproducing the investigation

[View the interactive report online](https://klauscreates.github.io/roman-1054-wfi02-4116/) to inspect the observations directly. The instructions below cover the offline analysis.

The [v1.0.0 release](https://github.com/Klauscreates/roman-1054-wfi02-4116/releases/tag/v1.0.0) provides the fixed data used for each analysis. The Git tree keeps the analysis code, selected tables and plots for review. Use the release bundles for execution because they also contain the FITS cutouts, local reference catalogs and model arrays.

## Latest analysis

1. Download [WFI02-4116-evidence.zip](https://github.com/Klauscreates/roman-1054-wfi02-4116/releases/download/v1.0.0/WFI02-4116-evidence.zip). Compare the file's SHA-256 with [SHA256SUMS](SHA256SUMS).
2. Extract to a short, clean folder. Open `epochs/REPORT.html` to read the interactive report with its local tables.
3. For an offline replay, first install the pinned dependencies in a Python 3.13 environment. The recorded build used Python 3.13.5. In PowerShell, from the extracted folder run the following commands.

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B reproduce.py
```

The last command checks input hashes and reruns the calculations and figures. It rewrites the generated outputs in that extracted copy. The [recorded replay](offline_replay.txt) ends with a verification message. Input files include the earlier Roman aperture measurements and image centroids. This replay starts after the detector reduction.

## Earlier stages

Extract each bundle in a separate folder to keep the versions distinct.

| File | Scope | Entry point |
| --- | --- | --- |
| [HD162720.zip](https://github.com/Klauscreates/roman-1054-wfi02-4116/releases/download/v1.0.0/HD162720.zip) | Original Roman patches, wavelength and subtraction checks | `REPORT.html` and `python -B replay.py` |
| [HD162720-followup.zip](https://github.com/Klauscreates/roman-1054-wfi02-4116/releases/download/v1.0.0/HD162720-followup.zip) | Photometric calibration, atmospheric models, original VISTA checks | `physical/REPORT.html` and `python -B replay.py` |
| [WFI02-4116-evidence.zip](https://github.com/Klauscreates/roman-1054-wfi02-4116/releases/download/v1.0.0/WFI02-4116-evidence.zip) | Epoch lists, additional image tests, trajectory and distance comparisons | `epochs/REPORT.html` and `python -B reproduce.py` |

Use the latest [candidate record](CANDIDATE.md) when interpreting historical results. The earlier packages preserve the evidence available at each step. The acquisition scripts document archive requests and may depend on the original workspace layout. The portable replays use the saved responses and require no survey login. Preserve source identifiers as text when opening CSV files.
