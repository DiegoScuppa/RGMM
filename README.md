# Projected Gradient Method with Momentum (PGMM)
Implementation of a globally convergent projected gradient method with momentum presented in 

[M. Lapucci, G. Liuzzi, S. Lucidi, M. Sciandrone and D. Scuppa - Projected Gradient Methods with Momentum - arXiv:2601.16683 [math.OC]](https://arxiv.org/abs/2601.16683)


## Installation

A working installation of **MATLAB** and **CUTEst** is required.


## Repository Structure

The main directory contains the file `pgmm.m`, which implements the **PGGM** solver developed in this work.  
Details on the required inputs and produced outputs are provided in the code documentation.

The directory also includes the `performance_profile` code, which reproduces the performance profiles reported in the paper and the LaTeX tables containing detailed results on test problems.

The folders `box_constraints` and `ball_constraints` contain the performance profiles, LaTeX tables, and MATLAB scripts used to compare **PGGM** with **SPG**  (Birgin, E. G., Martínez, J. M., Raydan, M., *Nonmonotone spectral projected gradient methods on convex sets*,  SIAM Journal on Optimization, 2000).

- In `box_constraints`, the comparison is performed on box-constrained problems from the **CUTEst** collection  
  (https://github.com/ralna/CUTEst).

- In `ball_constraints`, the comparison is carried out on ℓ₁-norm–constrained logistic regression problems from the **LIBSVM** dataset collection  (https://www.csie.ntu.edu.tw/~cjlin/libsvmtools/datasets/binary.htm).

For the latter class of problems, the corresponding `.mat` files containing the problem data are also provided.


## Acknowledgements

In case you employed our code for research purposes, please cite:

```
@misc{lapucci2026projectedgradientmethodsmomentum,
      title={Projected Gradient Methods with Momentum}, 
      author={Matteo Lapucci and Giampaolo Liuzzi and Stefano Lucidi and Marco Sciandrone and Diego Scuppa},
      year={2026},
      eprint={2601.16683},
      archivePrefix={arXiv},
      primaryClass={math.OC},
      url={https://arxiv.org/abs/2601.16683}, 
}
```
