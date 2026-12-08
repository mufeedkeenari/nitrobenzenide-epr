# Resolving potassium coupling in nitrobenzenide EPR

How do you tell whether a small hyperfine splitting is resolved when it is comparable to the width of an EPR line? I worked through three published X-band spectra of the nitrobenzenide radical anion to explore that question. Two of the spectra use the same potassium base with different chelating ligands, and a third provides a comparison with another potassium base.

![Measured EPR traces and models with and without potassium splitting](docs/potassium-splitting.png)

## Run the analysis

```sh
python -m pip install -r requirements.txt
python analyze.py
```

The cropped measurement tables are included. The script writes a figure and the fit parameters, held-interval errors, and numerical cross-checks to `output/`. Allow a few minutes for the multiple starting points. Python 3.11 or later is needed to regenerate the data tables from the source archive.

## What the spectra support

| Acquisition | Held RMS, K fixed at zero | Held RMS, K fitted | Fitted K spacing |
| --- | ---: | ---: | ---: |
| KHMDS + 15-crown-5 | 0.11239 | 0.02088 | 0.203 G |
| KHMDS + [2.2.2] cryptand | 0.01962 | 0.01962 | 0.070 G |
| KOtBu + [2.2.2] cryptand | 0.01192 | 0.01192 | 0.001 G |

The crown ether scan has a clear improvement when the potassium quartet is fitted. Both cryptand scans give nearly identical prediction errors with or without the quartet. In the KHMDS cryptand scan, the fitted spacing is about 14% of the Voigt half-width, so the value in the table should be read as a model estimate below resolution. The two numerical evaluations of the fitted curves agree within 0.0000001 RMS in normalized intensity.

## How the comparison works

1. Build a derivative Voigt spectrum from nitrogen and the aromatic protons. In the second model, add an effective spin-3/2 potassium nucleus, which splits each line into a quartet. Let the linewidth and quadratic background adjust independently in both fits.
2. Set aside every fifth 0.30 G interval before estimating parameters or signal normalization. Fit on every fourth remaining point, choosing the starting point by training residuals. Assess both models on the same withheld intervals.
3. Use the Fourier factorization of the nuclear multiplet to fit efficiently, then sum Voigt derivatives in field space to check the fitted curves. Compare the fitted spacing with the half-width of a single Voigt line.

These are three selected acquisitions. Neighboring field intervals share structure and instrument noise, so the withheld-interval errors measure prediction within a scan. Different acquisition settings can change the signal-to-noise ratio. The model estimates an effective splitting and uses one potassium quartet. It gives no population estimate for different ion-pair structures.

## Data and credit

Daniel Reta and B. Shivaprasad Achary released the measurements as *EPR and NMR spectra upon reaction of nitrobenzene with Lewis bases*, Zenodo version 2, under CC BY 4.0. The CSVs contain the original derivative intensities in a 52 G region around the reference field. `data/sources.json` gives each Bruker acquisition path and the archive hash. The published fits are excluded from the analysis. [Dataset](https://doi.org/10.5281/zenodo.14968906) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) · [Companion paper](https://doi.org/10.1021/acsomega.5c02989)

To regenerate those tables, download `Nitrobenzene_EPR_NMR.zip` from the dataset record and run `python prepare_data.py Nitrobenzene_EPR_NMR.zip`.

## Software license

The repository owner's original software and documentation are licensed under the [PolyForm Noncommercial License 1.0.0](LICENSE). Use of that material outside the permitted purposes requires separate permission from the owner.

The three spectrum CSVs under `data/` contain measurements by Reta and Achary and retain their CC BY 4.0 license.
