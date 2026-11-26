# Niche_Abatus_Neder2026
Variable selection and Circumpolar Species Distribution Model. Case of study Abatus


# Abatus Distribution Modelling and Phylogenetic Data

## Repository contents
AUTHOR: CAMILA NEDER (contact: cami.n37@gmail.com)

This repository contains the occurrence records, R scripts, GIS outputs from species distribution modelling (SDM) of *Abatus* species.
More information for phylogenetics analysis in Neder, C. (2026). Integrating genetic and ecological data for Abatus distribution modeling under Climate Change. Zenodo. https://doi.org/10.5281/zenodo.23571697

### Data and scripts

| Filename | Description |
|---|---|
| `occ_Abatus_1990to2024_v2026.txt` | List of species occurrence records used as input data for species distribution modelling (SDM). |
| `SI_biomod_SDM_CN2025_clock.R` | R script for species distribution modelling using circumpolar projections and the calibration approach in clock format, following Guillamont et al. (2018) and an updated version adapted from Neder et al. (2024). |
| `SI_PCAbyClade.R` | R script for conducting Principal Component Analysis (PCA) separately for each phylogenetic clade. |
| `Neder_etal_2026_AbatusDistribution.gdb.zip` | Compressed GIS geodatabase containing the final raster outputs of the SDM projections. These include present-day and future projections under two climate scenarios, as well as spatial comparisons showing habitat stability, potential habitat loss (local extinction), and potential habitat gain. |


## File formats

- **TXT:** Species occurrence records.
- **R:** R scripts for SDM and PCA analyses.
- **GDB (ZIP):** GIS geodatabase containing spatial modelling outputs.

## Supplementary
This data is supplementary to Neder et al. "Taxonomic uncertainty and biogeographic patterns in Abatus: Insights from phylogenetics and Species Distribution Models under climate change"


## References

- Guillaumot C, Martin A, Eléaume M, Saucède T (2018) Methods for improving species distribution models in data-poor areas : example of sub-Antarctic benthic species on the Kerguelen Plateau. Mar Ecol Prog Ser 594:149–164.
- Neder C, Jerosch K, Pehlke H, Torre L, Sahade R (2024) Antarctic benthic species distribution models and compositional analysis in a coastal ecosystem under glacier retreat. Mar Ecol Prog Ser 750:1–18.
