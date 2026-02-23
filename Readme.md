## Overview

This directory contains code associated with **Robust Estimation of Location in Matrix Manifolds Using the Projected Frobenius Median** by Houren Hong, Kassel Liam Hingee, Janice L. Scealy and Andrew T.A Wood. 


## Files in the Directory

The code and data for the Kendall shape space example are in the directory `Kendall shape space/`, including numerical results in Section 5.1 of the main paper and Section S3.3 of the Supplementary Material. 

- `simu1_fn.R`: all functions used in this directory are defined in this script.

- `simu1.R`: simulation results and figures in Section 5.1 can be obtained by running `simu1.R` with `n_outlier`  set to 20, 40, or 90, and setting s0 to each of the configurations.

- `handshape.R`: this scripts reproduces all results and figures in Section S3.3 of the Supplementary Material. Both the transformed hand-shape data (see file `HandsCS.mat`) and the raw data (see the folder `RawData`) can be accessed at https://github.com/DrewLazar/RobustManifold. 

The code and data for the projective Stiefel manifold are in the directory `Projective Stiefel/`, including numerical results in Section 5.2 and Section 5.3 of the main paper and Section S3.4. of the Supplementary Material.

- `simu2_fn.R`: all functions used in this directory are defined in this script.

- `simu2.R`: simulation results for Section 5.2 can be reproduced by running `simu2.R` with `Kappa` setting to each of the cases, and `n_outlier` setting to 5, 15, 20 when the sample size `n=50`. Alternatively, when the sample size `n=200`, `n_outlier` set to 20, 60, or 90.

- `papua3.csv`: the earthquake data are available in `papua3.csv`. This data is reported in the Table 1 of Hejrani et al. (2017).

- `papua_EDA.R`: contains the code for the exploratory data analysis of the earthquake data in Section 5.3, as well as the generation of Figures 4 and Figure S3 of the Supplementary Material. 

- `papua.R`: the remaining results and figures of Section 5.3 can be obtained by running `papua.R`.

- `CI.R`: simulation results for Section S3.4 can be obtained by running this script with the sample size `n=20` or `n=50`.

Results are saved in `.RData` files and can be used to generate the figures in the main paper using the code provided in each R script.

## Required R packages:
- Directional (6.9)
- shapes (1.2.7)
- expm (1.0-0)
- rgl (1.3.31)
- MASS (7.3-60.2)
- sf (1.0-19)
- ggplot2 (3.5.1)
- rnaturalearth (1.0.1)
- rnaturalearthdata (1.0.0)

## Reference
-   Hejrani, B., Tkalčić, H. and Fichtner, A. (2017). Centroid moment tensor catalogue using a 3-D continental scale Earth model: Application to earthquakes in Papua New Guinea and the Solomon Islands. *Journal of Geophysical Research: Solid Earth* **122**(7), 5517-5543.
