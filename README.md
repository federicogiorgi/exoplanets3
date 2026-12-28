# Single-point unreliability: from single-cell transcriptomics to exoplanet discovery

Analysis code of the article by Federico M. Giorgi.

A star without a detected planet may have none, or its planets may have been missed. The code calculates the chance of missing them, pools similar stars, and tests in one survey what was learned in another. It then follows the same idea for the planet candidates of Gaia and for the dips in the light curves of TESS. The search of all 86 TESS sectors returned nine new planet candidates.

An interactive map of the stars with known planets and of the new candidates is at https://federicogiorgi.github.io/milkyway/ (code: https://github.com/federicogiorgi/milkyway).

## How to run it

Run every script from the main folder of the repository, in the order of its number. The first lines of each script say what it does, how to call it and what it writes.

```
python code/001_download_known.py
Rscript code/004_pilot_dropout_kepler.R
Rscript code/013_replication.R small all Kepler
```

Two folders are created next to `code/`: `planet_data/` for downloads and large tables (about 10 GB with the two TESS sectors on which the limits were set; the search of all 86 sectors, step 039, needs much more space and time), and `results/` for the results. `Text_S1_settings_of_the_tests.txt` lists the settings of every test, which of them were fixed beforehand, and every later change.

Tested with R 4.5 (data.table, bit64, RANN, igraph, uwot, mgcv, Matrix, ggplot2, patchwork) and Python 3.14 (numpy, scipy, Pillow, matplotlib, python-docx).

## Steps

| Scripts | What they do | In the paper |
|---|---|---|
| 001, 005, 008, 009, 012 | Download and join the catalogs of planets and searched stars | 2.1, 2.2 |
| 003 | Map of the known planet hosts, and its batch effect | 3.2 |
| 004, 007, 010, 011, 099 | Probability of detecting a planet, planet frequencies, table of the searched stars | 2.3, 3.1 |
| 013, 016, 021, 055, 057 | Frequencies learned in one survey and tested in the other | 2.5, 3.3 |
| 022 | Seven clusters of similar stars and their planets | 3.4 |
| 019 | Planets discovered later | 2.6, 3.5 |
| 002, 018, 020, 024, 027 | Line widths of the Gaia candidates | 2.7, 3.6 |
| 025, 025b, 025c, 026, 028 | Gaia orbits against archived velocities | 2.8, 3.6 |
| 029 to 035, 037, 040 | Dips in TESS sectors 14 and 40, on which the limits of the checks were set | 2.9 |
| 039, 040b, 043, 047 | Search of all 86 TESS sectors, artificial planets, false positives of single dips | 2.9, 3.7 |
| 041, 042, 044, 046, 047b, 048, 058, 098 | Dips joined across sectors, known objects, Gaia orbits, false positives of joined dips | 2.10, 3.8 |
| 045, 045c, 045f, 060 to 069, 071 to 079 | Checks of the unexplained stars one by one, and the page on which their dips were inspected | 2.11, 3.9 |
| 070, 091 to 094 | The stars that passed the checks, searched in published tables | 2.11, 3.9 |
| 050, 051, 080 to 083, 086 | Figures and supplementary files | |

Steps 041, 044 and 046 work on all sectors. With the environment variable `DIP_SECTORS=14,40` they give the tables of the two sectors on which the limits were set (Tables S10 to S12). Step 050 writes the figures of the first version to `paper/version2/figures/`; give `paper/figures/` as second argument for the present ones.

## Input data

All public. The scripts download the NASA Exoplanet Archive, the Extrasolar Planets Encyclopaedia, Gaia DR4, the velocity archives and the TESS-SPOC light curves. These tables have to be placed in `planet_data/raw/` by hand:

- `k2/`: planets and noise of the searched stars from [Zink et al. 2021](https://doi.org/10.3847/1538-3881/ac2309); stellar parameters from [Hardegree-Ullman et al. 2020](https://doi.org/10.3847/1538-4365/ab7230); the K2 target list of the NASA Exoplanet Archive
- `tess_spoc/targets/`: the target list of each sector, from the [TESS-SPOC page at MAST](https://archive.stsci.edu/hlsp/tess-spoc)
- `known_lists/`: community candidates from [ExoFOP](https://exofop.ipac.caltech.edu/tess/), the [TESS eclipsing binaries](https://doi.org/10.3847/1538-4365/ac324a), and the candidate lists cited in the paper

This work has made use of data from the European Space Agency (ESA) mission [Gaia](https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC), and of the NASA Exoplanet Archive, operated by the California Institute of Technology under contract with NASA.

## License

The code is released under the [MIT license](LICENSE). The input data belong to their sources and keep their own terms.
