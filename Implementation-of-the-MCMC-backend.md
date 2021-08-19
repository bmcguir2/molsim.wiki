# Introduction

The `mcmc` module of `molsim` was designed to facilitate development and computation of composable modeling of astronomical spectra. More simply put, the design philosophy behind a lot of how the code is implemented was to allow users create "building blocks" of models, put them together transparently, and then perform MCMC sampling: regardless of whether it's one molecule, one components, or multiple molecules and multiple sources. At its core, the abstraction is really quite simple: 

1. A "model" comprises the physical description of the emission - basically `Source` in the main `molsim` modules. Every parameter within a model - i.e. excitation temperature, column density - is encoded in the model as random variables
2. Together with a molecular catalog, a model simulates emission.
3. We can "score" how well this model predicts the observed data by evaluating the likelihood - akin to the mean squared error.
4. Assuming every model operates independently, we can combine multiple models of emission together by combining their likelihoods: in log space, this is the sum of the log likelihood.
5. MCMC sampling attempts to maximize the log likelihood (i.e. produce models that are most likely associated with the data) with some randomness.

The abstraction in the `mcmc` module is to ask a user to define a "model" that inherits from `AbstractModel` which evaluates the likelihood, and use `EmceeHelper` that will carry out sampling _over_ a given model.

This wiki entry serves to explain how things were implemented, how a typical user working with TMC-1 may look at modeling, and how you can put together _your own_ model using the building blocks and with object oriented programming principles like inheritance. 

# Implementation

This section will go module by module, starting from how probability distributions are implemented.

## `mcmc.base`

At the heart of statistics, we need to be able to evaluate the likelihood of a probability distribution. The top parent of this is the `AbstractDistribution` class, which implements a bunch of abstract methods that dictate how a probability distribution _should_ behave. This includes a `param` property, which holds parameters for parameterized distributions (e.g. Gaussians), a `sample` method that draws a random sample, and a `ln_likelihood` that evaluates the log likelihood given a value.

All other distributions inherit from this class, which encode different behaviors:

### `DeltaLikelihood`

This is the simplest likelihood, and is used to effectively "freeze" parameters in MCMC sampling: every value except the initial value returns `-np.inf`, which corresponds to impossible likelihoods. When sampling, this basically means that a parameter belonging to this distribution will never find any other value.

### `UniformLikelihood`

This is the least informative (not information free!) distribution currently implemented; basically gives equal weighting to every parameter value within a specified range.

### `GaussianLikelihood`

This is the most informative distribution currently implemented, defined by a most likely value (`mu`) and spread (`var`).

The way that these distributions are primarily used is in definition of the priors: we can basically control how sampling works by making certain parameter values infinitely unlikely, while biasing towards certain values _we think_ are more likely than others (with Gaussians, for example). The `sample` method for each distribution is used to initialize MCMC sampling, so that we nominally comprise the parameter space as adequately as possible.

### `EmceeHelper`

The last class in `mcmc.base` is `EmceeHelper`, which abstracts out a lot of micromanagement for carrying out MCMC simulations, and analyzing the results. In particular, the `EmceeHelper.sample` method will - given a corresponding MCMC model - carry out the MCMC sampling using the `emcee` package, with options to restart sampling from where it left off, and how the prior is initialized. Some important things to keep in mind is that when sampling is requested, the first order of business is to carry out `likelihood_checks`, which ensure that the initial positions are indeed valid. This, and the sampling progress are logged in the file `emcee_sampling.log`.

***

## `mcmc.models`

This module is where the bulk of the module lives (and definitely in dire need for refactoring). At the core, we have `AbstractModel`, which - similar to `AbstractDistribution` - dictates how each model should behave. Every model needs a way to calculate the prior likelihood of a set of parameters, simulate a spectrum, and evaluate the log likelihood given observational data. The order of things is thus:

1. Call `compute_prior_likelihood` on the same set of parameters
   - Call `prior_constraint` first, which provides user flexibility _beyond_ distributions (i.e. tying velocity components together)
2. Call `compute_log_likelihood`
   - Call `simulate_spectrum` given the parameters
   - Calculate the log likelihood; essentially `obs - calc`

The log likelihood is then returned to the MCMC sampler, which factors this in for deciding what to do in the next step.

Now how the bog standard models are actually implemented bifuricates in the current version of the code.

As a sidenote, generally each model class will have a `from_yml` class method that is used to create a model based on a YAML input file.

### `SingleComponent`

This class is the simplest model type, and is closest to the base abstraction of "here are parameters, simulate the emission of a molecule". This class encapsulates five parameters encoded as probability distributions, as well as an `Observation` and `Molecule` object from `molsim`. The former is holds the observational data that is later used for the log likelihood calculation, and the `Molecule` object is used to hold the catalog for simulation, as well as to compute the partition function.

When it comes to evaluating the prior likelihood, it's simply a matter of looping over each of the distributions and the corresponding parameter value, and returning the sum of the log probabilities. Before that, however, the method will call `prior_constraint`, which, by default does nothing but allows for a user to override this method to provide fine-grain control over sampling by writing `if-else` statements that trigger on certain parameter values, and returning `-np.inf`. For example, we write a `NewModel` class that has the same behavior as `SingleComponent` except we modify the prior constraint:

```python
class NewModel(SingleComponent):
    def prior_constraint(self, parameters: np.ndarray):
        if parameters[0] >= parameters[1]:
            return -np.inf
        else:
            return 0.
```

### `MultiComponent`

In the next step up, we generalize to multiple sources of emission with the same molecule. By in large, the abstraction basically has a `MultiComponent` model comprise multiple "submodels" of `SingleComponent`, and the likelihood methods of `MultiComponent` know to iterate over each `SingleComponent` and add up their log probabilities. Admittedly, the code in this class is a bit spaghetti and needs refactoring to help with transparency.

### `TMC1FourComponent`

As a special type of `MultiComponent`, this class encodes a constraint on _four velocity components_:

```python
    def prior_constraint(self, parameters: np.ndarray) -> float:
        ="""
        Applies the TMC-1 four component velocity constraint, where we
        make sure that the four velocity components do not stray too
        far from one another.
        Parameters
        ----------
        parameters : np.ndarray
            NumPy 1D array containing parameter values
        Returns
        -------
        float
            Return zero if the constraints are met, otherwise negative
            infinity.
        """
        vlsr1, vlsr2, vlsr3, vlsr4 = parameters[[4, 5, 6, 7]]
        if (
            (vlsr1 < (vlsr2 - 0.05))
            and (vlsr2 < (vlsr3 - 0.05))
            and (vlsr3 < (vlsr4 - 0.05))
            and (vlsr2 < (vlsr1 + 0.3))
            and (vlsr3 < (vlsr2 + 0.3))
            and (vlsr4 < (vlsr3 + 0.3))
        ):
            return 0.0
        else:
            return -np.inf
```

### `CompositeModel`

This model actually inherits from `AbstractModel`, whereas the previous ones described is kind of daisy chain where each model builds on top of another. The `CompositeModel` builds in the molecule direction: instead of more velocity components, we work on simulating multiple molecules. The encapsulation is more or less the same, although the way parameters are stored is quite different, as it builds around the capability to share parameters by using array indexing to reference a value and distribution. The other particular associated with this type of model is that it will interpolate the simulated spectrum onto a common frequency grid for _every_ molecule.

If done manually, the way this model is meant to be instantiated is by providing a nested list of parameter indices, and a variable number of `Model` objects. Functionally, parameter passing is the same as any other model as before (i.e. 1D `np.ndarray`), however iterates jointly on each model/parameter index set.

### `TMC1MethylChains`

This is a subclass of `CompositeModel`, that implements the model used to describe A/E nuclear spin symmetry states of the methyl chains in TMC-1, as described in Siebert _et al._ (2021, submitted). This model separates the treatment of a methyl chain into nominally two separate catalogs, such that they have their own column densities and excitation temperatures, however share source sizes and radial velocities (they have to be the same "molecule").

This is also a great example of showing how a new model can be adapted, as the code associated with this subclass doesn't modify a lot of the core behaviors, aside from essentially how the model is created. Without needing to add things directly into the module codebase, if you wanted to create your own model, you can simply create a script in your working directory that implements a subclass like this.

***

Now that there's been some explanation of how everything was designed, we can summarize and provide some concrete use case scenarios to illustrate how you can compose your own model.

Let's say, for example, you wanted to perform sampling over a single molecule/component. If you wanted to do things atomically, you create a distribution object for each parameter first, and then instantiate the `SingleComponent` model with those distributions:

```python
from molsim.mcmc.base import UniformLikelihood
from molsim.mcmc.models import SingleComponent

# set up distributions
ss = UniformLikelihood.from_dict("source", **{"min": 0., "max": 400.})
...

# ... omits the parameter distributions, obs and molecule are molsim objects
model = SingleComponent(ss, ..., obs, molecule)
```

...or the preferred way is to load from a YAML file:

```python
model = SingleComponent.from_yml("model.yml")
```

With a model defined, you can then create a sampling helper object:

```python
from molsim.mcmc.base import EmceeHelper

# this fudges the initial position, as it is needed to support
# legacy formats
initial = [0,] * 5

helper = EmceeHelper(initial)

# 200 chains, 10_000 steps, and `scale=None` samples from priors to obtain
# the initial walker positions
helper.sample(model, walkers=200, iterations=10_000, scale=None)
```

...and that's nominally it! The rest is analyzing the data, which would be another wiki page.

Let's consider a more complicated case, where we want to simulate two molecules that are cospatial. To do so, we can use the `CompositeModel` class to compose two models of two molecules:

```python
from molsim.mcmc.models import CompositeModel

# make your two molecules as single components
molecule_A = SingleComponent(...)
molecule_B = SingleComponent(...)

# we expect 8 free parameters by sharing source size and radial velocity
# the first two parameters correspond to shared parameters
indices = [
   [0, 1, 2, 3, 4,],
   [0, 1, 5, 6, 7,]
]

joint = CompositeModel(indices, molecule_A, molecule_B)
```

Alternatively, using the `from_yml` class method we can create the `CompositeModel` by defining the models in a YAML file:

```yaml
param_indices: [[0, 1, 2, 3, 4,], [0, 1, 5, 6, 7,]]
model_A:
  model: SingleComponent
  yml_path: model_A.yml
model_B:
  model: SingleComponent
  yml_path: model_B.yml
```

Note that the `model` key has to match what the class is called _exactly_. You would then call:

```python
joint = CompositeModel.from_yml("joint_model.yml")
```

Regardless, the sampling is done in the exact same way as before:

```python
helper.sample(joint, walkers=200, iterations=10_000)
```

You can, of course, replace `SingleComponent` with other model types: for instance, a `TMC1FourComponent` to get four velocity components for a single molecule, and so on. The thing to keep in mind of course is that there's a gap between low and high level interfaces: there's a lot of flexibility in doing things atomically and piecing things together, and you can also get away without much code with the high level (i.e. `from_yml` class methods) API.