
# Vibrio natriegens model parameter optimization

This repository contains supporting material for paper *Wilken, St Elmo, et al.
"Multi-omic data fusion reveals the in vivo enzyme kinetics of Vibrio
natriegens at the genome-scale." (2026)*, currently residing at
<https://www.biorxiv.org/content/10.64898/2026.06.02.729587v1.abstract>.

The code does the following:

- it builds many differentiable *V. natriegens* models with parameters derived
  from proteomics measurements (there are many models to compensate for
  measurement uncertainty without solving probabilistic linear optimization
  problems)
- as the main goal, it optimizes the current state-of-the-art estimates of
  reaction enzymatic efficiency parameters (in short, k-cats) to provide a
  better, preferentially mechanistic explanation of the observed live colonies
  of *V. natriegens*.

# How-to

To re-run the analysis, first [install Julia](https://julialang.org/downloads/)
(preferably 1.11, but newer versions should work just as well), then install
necessary packages in an environment:

- First start Julia:
  ```sh
  julia --project=.
  ```
- then enter packaging mode by pressing `]`
- install the Vibrio model from the repository:
  ```
  add https://github.com/wilkengroup/VibrioNatriegens.git#v0.2
  ```
- type `instantiate`, which should install all required dependencies

With packages installed, you can first run the model building step:

```sh
julia --project=. prepare_models.jl
```

and then the actual parameter optimization step:

```sh
julia --project=. run_descent.jl
```

The computation takes several dozen minutes to a few hours on recent hardware
that we tested (acquired between 2015 and 2025).

Outputs will be available in ...
