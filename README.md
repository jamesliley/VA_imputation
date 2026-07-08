# VA_imputation
Development of a proposal to calibrate estimated posterior cause of death probabilities in verbal autopsies by optimising various estimated objective functions. 

# Overview

This is a repository containing code used in experimentation to evaluate our proposed method. 

Currently this code is intended to evaluate statistical properties of methods in a controlled environment. In subsequent work we intend for the functions in this repository to be developed into an R package. This software should not be considered for use in realistic circumstances at this stage. 

# Contents

Currently this repository contains several folders.

- ```R```: contains ```simulations.R```, a suite of functions; pipelines for single simulation runs of three separate simulation tasks, and a script which collects and analyses simulation results.
- ```RData```: contains an R object, derived from the ```openVA``` package, which is used for setting up simulations.
- ```images```: empty, to contain simulation outputs. 
- ```results```: contains plots outputted from the simulation. 

Raw simulation results are not kept in the repository due to large size. 