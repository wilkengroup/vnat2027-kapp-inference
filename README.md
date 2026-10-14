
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

With packages installed, you first set up the global constants in the
configuration file `config.jl`. Mainly, there's a variable for the number of
variants of each model to be randomly generated and examined.

With the config set up, you can run the model-building step:

```sh
julia --project=. prepare_models.jl
```

...and then the actual parameter optimization step:

```sh
julia --project=. -e 'include("run_descent.jl"); run_many();'
```

The last computation step is _large_ and takes quite a lot of time even on
modern hardware. You can split the whole computation by passing small subsets
of the whole exploration space to `run_many`, which examines all model variants
and conditions in several replicates (see the default options in
`run_descent.jl`). For example, you can only examine a single replicate of one
single condition in a given run with:

```sh
julia --project=. -e 'include("run_descent.jl"); run_many(conditions=["Succinate"], replicates=[1]);'
```

The full computation takes several dozen minutes to a few hours on recent
hardware that we tested (acquired between 2015 and 2025).

The intermediate model are generated into directory `results/`. The data from
optimization of kinetic parameters are written out into `results_descent/`.
