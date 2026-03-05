# Riemannian Gradient Method with Momentum (RGMM)
Implementation of a globally convergent gradient method with momentum for Riemannian optimization presented in 

[F. Leggio and D. Scuppa - Riemannian Gradient Method with Momentum - arXiv:2603.04078 [math.OC]](https://arxiv.org/abs/2603.04078)


## Installation

A working installation of **MATLAB** and **Manopt** (https://www.manopt.org/) is required.


## Repository Structure

The main directory contains the file `rgmm.m`, which implements the **RGGM** solver developed in this work.  
Details on the required inputs and produced outputs are provided in the code documentation.

The file `run_all.m` runs all the 15 problems, each with 5 combinations of parameters, and starting from 10 different initial points, comparing **RGGM** with other solvers from **Manopt** (**RBB**, **RCG**, **RTR**, and **RLBFGS**)

The directory also includes the `performance_profile.m` code, which reproduces the performance profiles reported in the paper, and the `write_table.m` code, which reproduces the LaTeX tables containing average results on test problems, which are displayed in the `tables_mean_std.pdf` file.

The folder `results` contains 75 files `.mat`, one for each problem, containing the detailed results for each initialization. The folder `figures` contains the CPU-time, iterations and function evaluations performance profiles, both in `.fig` and `.pdf` format.


## Acknowledgements

In case you employed our code for research purposes, please cite:

```
@misc{leggio2026riemanniangradientmethodmomentum,
      title={Riemannian Gradient Method with Momentum}, 
      author={Filippo Leggio and Diego Scuppa},
      year={2026},
      eprint={2603.04078},
      archivePrefix={arXiv},
      primaryClass={math.OC},
      url={https://arxiv.org/abs/2603.04078}, 
}
```
