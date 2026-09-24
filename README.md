## Global-scale drivers of a panzootic: the role of shifting landscapes and anthropogenic stressors in amphibian disease risk

### Description

<p align="justify">

Scripts used to run the analysis and build the figures presented in the manuscript.

</p>

### Abstract

<p align="justify">

Emerging infectious diseases increasingly threaten biodiversity worldwide and become harder to predict and mitigate due to interactions between disease susceptibility and global change. We leveraged a global dataset of Batrachochytrium dendrobatidis (Bd) infections in amphibians and applied a machine learning approach to evaluate the importance of factors predicting disease risk on a global scale. We include elevation as a baseline abiotic factor as this has previously been shown to mediate Bd risk across systems. We also include biotic factors that are relevant to this disease system, including host traits (body size, habitat use, and temporal activity) and host species diversity. Previous studies have shown mixed evidence of the dilution effect when using species richness alone; we include species richness as well as functional diversity, as this may more closely approximate shared microhabitat use (and thus opportunities for pathogen transmission). Finally, we include three global change factors that are relevant to this system, change in precipitation and change temperature since industrialization as well as the human footprint index, to examine how anthropogenic stressors both impact Bd risk and mediate the effects of baseline abiotic and biotic factors. We constructed separate boosted regression tree models for Bd occurrence and prevalence, evaluated feature importance, and examined global predictions in Bd occurrence and prevalence. In both models, the most important features included elevation, change in temperature, change in precipitation, human footprint, amphibian body length, species richness, and functional diversity. Interestingly, high species richness was associated with high probability of Bd occurrence and high Bd prevalence (opposite to the dilution effect hypothesis), while functional diversity showed a bimodal distribution, with both low and high functional diversity associated with increased probability of Bd occurrence

## codes

All analyses were performed in [R language](https://www.r-project.org/) version 4.5.3. This folder contains R code files used to merge the databases, run the analysis and construct the figures presented in the manuscript.

## data

This folder contains the raw data.