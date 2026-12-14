# Correlation function calculation with Lévy source and Coulomb FSI

 Bose-Einstein correlation function integral calculation based on a Lévy source, incorporating the Coulomb final-state interaction. Most of the integrals can be performed analytically, only one, very well behaving integral remains, that is performed numerically. These codes form the basis of the publication [Eur. Phys. J. C (2023)](https://doi.org/10.1140/epjc/s10052-023-12161-y) [[arXiv:2308.10745]](https://arxiv.org/abs/2308.10745) by Márton Nagy, Aletta Purzsa, Máté Csanád, Dániel Kincses, who also coauthored the codes in this repository. The generalization to non-spherical sources, and the treatment of the frame transformation between LCMS and PCMS used in the betaT part of this package (see [`betattest.cc`](betattest.cc)), are described in [Eur. Phys. J. C 86, 560 (2026)](https://doi.org/10.1140/epjc/s10052-026-15776-z) [[arXiv:2601.19626]](https://arxiv.org/abs/2601.19626).

## Description
This package contains a calculation for quantum-statistical correlation functions, including Coulomb-correction, based on analytic results and a final numerical integration. For the calculation to work, the `boost` library is needed, although the numerical integral can be programmed by the user as well. One plotting code and the fit test requires `ROOT` (latter also `Minuit2`), and several `python` libraries are required for the `python` plotters as well.

## Dependencies

For the calculation to work, the following libraries are needed:
- **C++**:
  - `boost`: for numerical integration.
  - `ROOT`: for some of the plotting scripts and fitting tests. `Minuit2` is also required for the fit tests.
- **Python**:
  - `numpy`: for data handling.
  - `matplotlib`: for plotting.

## File content

### Basics
- [**README.md**](README.md): This README file
- [**Makefile**](Makefile): Using `make all`, it will create all executables (which will have the suffix `.exe`), and requires the existence of a `deps` directory (to store the dependencies)

### Libraries
- [**CoulCorrCalc.cpp**](CoulCorrCalc.cpp): The main calculator class, containing the formulas and the final integral (via the Gauss-Kronrod method of `boost`)
- [**CoulCorrCalc.h**](CoulCorrCalc.h): Header file for the `CoulCorrCalc` class
- [**HypCalculator.cpp**](HypCalculator.cpp): The functions in this class calculate the hypergeometric function 2F1.
- [**HypCalculator.h**](HypCalculator.h): Header file for the `HypCalculator` class
- [**functions.cpp**](functions.cpp): Auxiliary functions, such as the Gamma function
- [**functions.h**](functions.h): Header file for `functions.cpp`
- [**basics.h**](basics.h): Basic constants, needed for all calculations

### Testing of the libraries
- [**coulcorrtest.cc**](coulcorrtest.cc): An example code for testing the library. It prints Q, the pure (no Coulomb) correlation function, the full correlation function and the Coulomb correction, and in two more columns the full correlation function and the Coulomb correction calculated with betaT (with Q and R in LCMS, see [`betattest.cc`](betattest.cc))
- [**coulcorrtestplot.py**](coulcorrtestplot.py): A `python` plotter for the test result (including the betaT curves, if present)
- [**fitexample.cc**](fitexample.cc): An example `Minuit2` fit code, fitting the "fake" data provided in [`Cqdata.txt`](Cqdata.txt) (which was generated with [`coulcorrtest.cc`](coulcorrtest.cc), with the parameters alpha=1.2, R=5.3 fm, lambda=0.8). It can also fit with the betaT correction, see below
- [**Cqdata_betaT.txt**](Cqdata_betaT.txt): "Fake" data for testing the betaT fit: the same Q values, errors and statistical fluctuations as in [`Cqdata.txt`](Cqdata.txt), but generated with betaT=0.9 (with the betaT calculation of [`coulcorrtest.cc`](coulcorrtest.cc), and the same alpha, R, lambda)
- [**betattest.cc**](betattest.cc): Testing the betaT functionality, i.e., the calculation of the correlation function in LCMS with the Coulomb correction calculated in PCMS, as described in [arXiv:2601.19626](https://arxiv.org/abs/2601.19626)

### Testing the precision of the Gauss-Kronrod integral
- [**integraltest.cc**](integraltest.cc): Calculation of the integral with various precision settings
- [**integraltest.py**](integraltest.py): A `python` plotter for the result of `integraltest.cc`
- [**integraltest.C**](integraltest.C): A `ROOT` plotter for the result of `integraltest.cc`

## Running the codes
- A `deps` directory should be created, this is where `make` stores the dependencies.
- A `make all` command creates all executables (they will have the `.exe` suffix), or a specific `make <codename>.exe` command produces just the given executable (here `<codename>` can be for example `coulcorrtest`, `fitexample` or `integraltest`).
- One shall run `./coulcorrtest.exe > coulcorrtest.out` and then `python coulcorrtestplot.py` to produce a test plot (can edit `coulcorrtest.cc` to make the plot for different parameters).
- The code `fitexample.cc` is run as `./fitexample.exe`, and it produces a fit (and writes out the corresponding messages) to `Cqdata.txt`, as mentioned above. A data file and a betaT value can be given as arguments, `./fitexample.exe [datafile] [betaT]`; for example `./fitexample.exe Cqdata_betaT.txt 0.9` fits `Cqdata_betaT.txt` with the betaT correction (betaT = KT/mT is not fitted, it is a property of the KT bin).
- The code `integraltest.cc` should also be run as  `./integraltest.exe > integraltest.out`, which then can be plotted as `python integraltest.py`, or via ROOT as `root.exe -b -q integraltest.C` (where the variable `const char* inputfile` has the name of the file from which data are to be plotted).

## Example results
The below example has been created using the output from [coulcorrtest.cc](coulcorrtest.cc) via [coulcorrtestplot.py](coulcorrtestplot.py) (the betaT curves are calculated as described in [arXiv:2601.19626](https://arxiv.org/abs/2601.19626))

<img width="640" alt="image" src="https://github.com/user-attachments/assets/2c67d40b-0a3c-4282-8142-1bfa04183aa2" />

The below examples have been created using the output from [integraltest.cc](integraltest.cc) via [integraltest.py](integraltest.py)

![integraltest Q040](https://github.com/csanadm/CoulCorrLevyIntegral/assets/38218165/d3362a56-d303-4187-b83c-61817ec2df94)
![integraltest Q200](https://github.com/csanadm/CoulCorrLevyIntegral/assets/38218165/b6cb5c80-b3d2-4925-8336-57806f08608c)

The fit example code [`fitexample.cc`](fitexample.cc), using the "fake" data [`Cqdata.txt`](Cqdata.txt) generates the following output:

`Fitting Cqdata.txt with betaT = 0`<br>
`Minuit2Minimizer : Valid minimum - status = 0`<br>
`FVAL  = 163.628528208775265`<br>
`Edm   = 2.31624560757104601e-07`<br>
`Nfcn  = 239`<br>
`N         = 0.999426     +/-  0.0016909`<br>
`lambda    = 0.801399     +/-  0.027961`<br>
`R         = 5.3208       +/-  0.159243`<br>
`alpha     = 1.18897      +/-  0.0435182`<br>
`Probability: 163.629/191->0.924927`<br>
`Fit status:`<br>
`Fit converged, full accurate cov. matrix`<br>
`(fitstatus=0,covstatus=3)`<br>
`Minos errors:`<br>
`err0: +0.00166718 -0.00171808`<br>
`err1: +0.0292056 -0.0268804`<br>
`err2: +0.167903 -0.151789`<br>
`err3: +0.0438573 -0.0432895`<br>
The fit output shall be compared to the input parameters of N=1, alpha=1.2, R=5.3 fm, lambda=0.8.

The fit with the betaT correction, `./fitexample.exe Cqdata_betaT.txt 0.9`, generates the following output:

`Fitting Cqdata_betaT.txt with betaT = 0.9`<br>
`Minuit2Minimizer : Valid minimum - status = 0`<br>
`FVAL  = 163.574475608747889`<br>
`Edm   = 6.39861553723569718e-09`<br>
`Nfcn  = 257`<br>
`N         = 0.999509     +/-  0.00168286`<br>
`lambda    = 0.798506     +/-  0.0285359`<br>
`R         = 5.30564      +/-  0.161364`<br>
`alpha     = 1.19261      +/-  0.0441674`<br>
`Probability: 163.574/191->0.925361`<br>
`Fit status:`<br>
`Fit converged, full accurate cov. matrix`<br>
`(fitstatus=0,covstatus=3)`<br>
`Minos errors:`<br>
`err0: +0.0016553 -0.00170497`<br>
`err1: +0.0295106 -0.0271683`<br>
`err2: +0.168408 -0.152214`<br>
`err3: +0.0440761 -0.0435036`<br>
The input parameters are again N=1, alpha=1.2, R=5.3 fm, lambda=0.8. Fitting the same data without the betaT correction (`./fitexample.exe Cqdata_betaT.txt 0`) gives a worse fit (chi2 = 187.4 for the same NDF=191) with biased parameters (lambda = 0.687, R = 4.68 fm, alpha = 1.35).

The below test plot compares two versions of calculating the correlation function in LCMS (when the Coulomb calculation is in PCMS), see [arXiv:2601.19626](https://arxiv.org/abs/2601.19626) for details

<img src="https://github.com/user-attachments/assets/f514f3ec-a260-4273-ba0d-6e02b361365d" alt="" width="500">

## Publications
- Márton Nagy, Aletta Purzsa, Máté Csanád, Dániel Kincses, <i>A novel method for calculating Bose-Einstein correlation functions with Coulomb final-state interaction</i>, [Eur. Phys. J. C (2023)](https://doi.org/10.1140/epjc/s10052-023-12161-y) [[arXiv:2308.10745]](https://arxiv.org/abs/2308.10745)
- Márton I. Nagy, Máté Csanád, Dániel Kincses, <i>A self-consistent calculation of non-spherical Bose-Einstein correlation functions with Coulomb final-state interaction</i>, [Eur. Phys. J. C 86, 560 (2026)](https://doi.org/10.1140/epjc/s10052-026-15776-z) [[arXiv:2601.19626]](https://arxiv.org/abs/2601.19626)
