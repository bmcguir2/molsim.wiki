# Contributing guide

This is a quick primer for how to properly make contributions to `molsim`. We'll discuss mostly things specific to this repository, and for things that are unclear, ask one of the maintainers! That said, the [astropy guide](https://docs.astropy.org/en/stable/development/workflow/development_workflow.html) is extremely comprehensive, and explains a lot of best practices for open source contribution.

## Workflow

The first step, regardless of what you're doing, is to fork the repository into your own account. It's recommended to fork from the `development` branch, and _never_ push/pull directly from the `master` branch.

Once you have forked the repository, clone it into something like `molsim-dev` to differentiate it locally from production builds.

Next, take a look at the issues page: either find a problem you'd like to work on, or if you have something in mind already but doesn't exist, raise the issue; this helps keep track of what things have been done to the code, and at a higher level, track the things we are updating or changing about the code that might be helpful later for diagnosing bugs or unexpected behavior.

Once you've decided what you're working on, create a branch in your development repository, and name it after the issue (you don't have to replicate the full name, but at least have the issue number). If you haven't already, now is also a good time to make a fresh `conda` development environment and install the new branch of `molsim`.