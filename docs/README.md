# OLIVIA Documentation

**OLIVIA: Orbital Likelihood Inference with radial Velocities and Intermediate Astrometry**

OLIVIA fits the orbits of companions (planets, brown dwarfs, low-mass stars) to the reflex motion of their host
star. It is built to be capable of using four kinds of data at once: Radial Velocities (RVs), the Hipparcos Intermediate Astrometric Data
(IAD), the Gaia DR4 Per-Transit (Epoch) Astrometry, and the Hipparcos-Gaia Catalog of Accelerations (HGCA). It grew out of my extensive use of orvara 1.1.4 (Brandt et al. 2021) which made me want to create a better and faster software.

## Let's start, shall we?

| What do you want to do? | Read |
|---|---|
| Install OLIVIA on a new machine (WSL, Linux, macOS) | [installation.md](installation.md) |
| Fit your first star | [quickstart.md](quickstart.md) |
| See complete fits of real systems, with configurations and figures | [examples.md](examples.md) |
| Look up a configuration key | [configuration.md](configuration.md) |
| Know what goes into a run and what comes out | [data-formats.md](data-formats.md) |
| Look up a command or option | [cli.md](cli.md) |
| Collect the numbers of each system for a paper (one CSV row per companion) | [results-table.md](results-table.md) |
| Understand the figures, or change them | [plotting.md](plotting.md) |
| Run a whole campaign (many systems, one manifest) | [campaigns.md](campaigns.md) |
| Fix a problem | [troubleshooting.md](troubleshooting.md) |
| Understand the physics and statistics of the model | [model.md](model.md) |
| Understand what `olivia fit` does step by step | [pipeline.md](pipeline.md) |
| Understand how the code is organized before changing it | [architecture.md](architecture.md) |
| Change, extend, test and release the code | [developer-guide.md](developer-guide.md) |
| Work with GitHub (clone, branch, commit, push, release) | [git-workflow.md](git-workflow.md) |
| Look up one function or class | [api-reference.md](api-reference.md) (an index of every function and class, generated from the code) |

## Reading order for new users

1. [installation.md](installation.md): set up the environment and the data folders.
2. [quickstart.md](quickstart.md): run your first fit and learn what each output file is.
3. [examples.md](examples.md): two real systems, from the configuration to the interpretation of every figure.
4. [configuration.md](configuration.md): every key, for when you want to change something.
5. [troubleshooting.md](troubleshooting.md): keep it at hand.

## Reading order for someone who will modify the code

1. [quickstart.md](quickstart.md): run one fit, so you have seen the inputs and outputs.
2. [model.md](model.md): the equations the code implements. Every later choice follows from them.
3. [architecture.md](architecture.md): which module implements which part of the model, how data flow through
   the code, and the conventions (units, angles, ordering) that every module relies on.
4. [pipeline.md](pipeline.md): the order in which the pieces are called during a fit.
5. [developer-guide.md](developer-guide.md): the rules for changing the code (in particular: every change to the
   likelihood must be made in **two** places, `model.py` and `batch.py`), step-by-step recipes for common
   extensions, the tests, and how to release a new version.
6. [api-reference.md](api-reference.md): while you work, for the details of each function.

## Conventions used in this documentation

* Code, file names, configuration keys and commands are written `like this`.
* "The star" is the host, and a "companion" is anything that orbits it (planet, brown dwarf, less-massive star).
* Units followed the code: masses in M_sun internally (reported in both M_sun and M_Jup for companions), semi-major axes in AU, periods in days (also reported
  in years in the summary), angles in radians internally (reported in degrees), astrometry in mas, RVs in m/s, epochs as JD or BJD.
* Companions are numbered by period, shortest first: "Companion 1" is always the innermost one.
* Section references such as "Sect. 3.2" refer to the (under-preparation) manuscript the code was written for. 
