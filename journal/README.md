# Peak deformation of a conducting drop under a single electric pulse

This directory contains the journal-neutral manuscript. Simulation records are stored under `studies/`.

## Manuscript

Build the paper inside the journal directory with the following command. The source includes the figures and the generated rows for Table 5, so a LaTeX build needs neither Python nor CFD software.

    latexmk -pdf -interaction=nonstopmode -halt-on-error article.tex

The existing class and bibliography style are retained. The preamble balances an unclosed conditional in the supplied title macro without editing the class.

## Reproducing the revision

From the repository root or the root of the complete revision archive, use a Python environment with the packages in requirements.txt. The calculations use only saved records. They do not invoke OpenFOAM or Basilisk.

    python3 journal/scripts/analysis.py > journal/analysis.txt
    python3 journal/scripts/check.py
    python3 journal/scripts/figures.py
    cd journal
    latexmk -pdf article.tex

The analysis uses the same 55 training records and the original response transformation. Of the 28 withheld cases, 13 informed a development choice and 15 were held out from those choices. The two verification pulses remain outside these sets. No simulation record is written by these commands.

- Section 5 reports timing sensitivity, the independent and pooled prediction errors, log-scale bands, sensitivity to small peaks and first crossings of the deformation levels. Use the commands above to reproduce the figures and tables. The modules in `figures/scripts/` provide supporting functions and retain their original standalone analyses.
- The CSV file crossings.csv gives all 24 first crossings in inertio-capillary times. The upper deformation curve generally crosses earlier. The lower curve crosses later. Together they show sensitivity to the pointwise GP band. They cannot certify a maximum admissible pulse duration or a breakup threshold.
- Section 6 compares the three linear models, derives the short-pulse attenuation and the radius of maximum inviscid response, and distinguishes those estimates from interpolation at fixed dimensional pulse duration.
- The independent checks compare the matrix-exponential solution with a time-integrated oscillator, verify the analytical limits, check the held-out predictions and confirm the two viscous pulse histories. The three radius sweeps are repeated with a finer duration grid.
- Figures 2, 3 and 9 are supplied as PDFs in `figures/`. Figure 1 is drawn in LaTeX. The remaining figures are regenerated from the original data and saved outlines.

The complete revision archive includes the archived inputs used by the revision scripts. The source-only archive contains the LaTeX build inputs. The archived flow fields are unnecessary for either workflow.
