# TLC to Chromatogram simulator

![](https://github.com/gilbertblanson/TLC-to-Chromatogram/blob/main/demoapp.gif)

An interactive ShinyApp that takes your TLC results and turns them into predicted chromatograms for manual or commercial silica column chromatography.

## Getting Started

You can access the app on any device at [ansonc.shinyapps.io/TLC-Chromatogram/](https://ansonc.shinyapps.io/TLC-Chromatogram/). To run it locally, download the app.R and run it in RStudio.

This app simulates normal-phase silica chromatograms from TLC data for both manually packed columns and commercial pre-packed cartridges. It is meant to be an aid to the benchtop chemist who typically still runs tonnes of hand columns. The model uses a plug-flow + dispersion model to generate peaks at the calculated retention volumes (V'r), as described by Fair and Kormos in their 2008 publication.

Beyond base functionality, prediction of Rfs at different percents of the more polar solvent has been built in as well. The regression model was derived from a capacity factor (k') model first presented by Jandera and Churáček:

k' = (a + bx)^(m)

Using the following relationship between k' and Rf, the equation can be modified like so:

k' = (1 - Rf)/Rf

Rf = (a + bx)^(-m)

To convert that to elution volume, Fair and Kormos used the following equation:

V_R' = V_v * (1 + k) * C = (V_v/R_F) * C, where C is a correction constant = 0.64.

With new data provided by Xu Hao ([link](https://github.com/woshixuhao/Discovery_of_column_chromatography/tree/main/data)), the equation was refined to the following:

V_R' = V_v * 0.9329*(1 - Rf)/Rf + 0.8787

This is the equation implemented in the program.

Words of warning when using the program:
-  This was specifically developed for manual flash columns using normal phase silica, 40–63 µm (230–400 mesh), 60 Å pore size, pH range of 6.5–7.5. Commercial silica cartridges have different efficiencies and thus the observed V'r and bandwidth may differ. Most autocolumn companies have their own proprietary optimisation software, it is recommended to use that instead.
-  As per the original publication: Greater error for more highly retained analytes stems from the inverse relationship between Rf and V'r and thus, errors are more likely to propagate. It is therefore recommended that the spreadsheet not be used for Rf values less than ∼0.08; RF values less than ∼0.1 produce extremely broad peak shapes due to the broadening associated with a large V'r. Due to the nature in which bandwidth (Vb) and resolution (Rs) are calculated, any error in the calculation of V'r will be carried into both Vb and Rs.

## Acknowledgments

-   Justin Fair and Chad Kormos for their [original publication](https://doi.org/10.1016/j.chroma.2008.09.085) which presented the theory this ShinyApp builds upon.
-   Pavel Jandera and Jaroslav Churáček for their work on [capacity factor prediction](https://doi.org/10.1016/S0021-9673(00)99325-7), and Paweł Kręcisz, Kamila Czarnecka, and Paweł Szymański for [their work](https://doi.org/10.1093/chromsci/bmab097) which provided the inspiration to translate that to Rf prediction.
-   MKB for his assistance and guidance throughout the project.
