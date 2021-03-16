# MCMC with `molsim`

_A quick tutorial by Kelvin Lee_

## Introduction

- Why can't we just least-squares fit?
- A Bayesian approach to molecular detection
- 

## Defining a model

- A model makes some assumptions about the physics, and simulates what you would expect based on those assumptions
- For the most part, a model in `molsim` is assuming some probability distribution of parameters that are then used to simulate the molecule emission
- Conditioning the model would be to use MCMC to sample values from the probability distributions, and see how well they explain the data (the likelihood that your data originated from those parameters)

### How it is implemented in `molsim`

The components of MCMC modeling are written in an object-oriented way in `molsim`: there are a few abstract classes written, and the more complex components inherit properties and functions from them. For example, the [`AbstractDistribution`](https://github.com/bmcguir2/molsim/blob/3e6567a09cf97d0bf4eaeb3d69b5dd6404868a1c/molsim/mcmc/base.py#L35) class basically sets the common behavior of any probability distribution; there is a `sample` method that returns a random value drawn, and a `ln_likelihood` method that evaluates the log likelihood of a parameter, as governed by its distribution. The other distributions, such as [`DeltaLikelihood`](https://github.com/bmcguir2/molsim/blob/3e6567a09cf97d0bf4eaeb3d69b5dd6404868a1c/molsim/mcmc/base.py#L85) and [`GaussianLikelihood`](https://github.com/bmcguir2/molsim/blob/3e6567a09cf97d0bf4eaeb3d69b5dd6404868a1c/molsim/mcmc/base.py#L178) inherit these same implementations so that every distribution behaves the same way. 

As much as possible, the rest of the MCMC backend uses the same strategy: any emission model is based on the `AbstractModel` class, which provides the core shared functionality like `simulate_spectrum`, and functions to compute the prior and log likelihoods. A model can more or less be thought of as a collection of probability distributions, and from an implementation perspective it is honestly little more than book keeping.

To illustrate, look at the [`SingleComponent`](https://github.com/bmcguir2/molsim/blob/3e6567a09cf97d0bf4eaeb3d69b5dd6404868a1c/molsim/mcmc/models.py#L26) class (implemented as a `dataclass` that inherits from `AbstractModel`). It is the simplest concrete implementation of a source of emission currently, comprising a single source size, radial velocity, column density, line width, and excitation temperature.

## Preparing the data

The `molsim.mcmc.preprocess` module contains all of the functions needed to prepare data for MCMC modeling.

## Performing the sampling

## Analyzing the results