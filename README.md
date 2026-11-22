# Numerical Bifurcation Analysis of the One-Dimensional Bratu Problem Using Pseudo-Arclength Continuation

Understanding the behavior of nonlinear differential equations requires identifying and analyzing their bifurcation points, where the number or stability of solutions may change. When analytical solutions are difficult to obtain, numerical methods provide an important tool for bifurcation analysis. However, numerically tracking solution branches can be challenging, particularly near fold points, where standard continuation methods may fail. This project investigates pseudo-arclength continuation, a numerical method for tracking solution branches as a bifurcation parameter varies, including through fold points. We apply this method to the one-dimensional Bratu problem, a steady-state equation arising from a nonlinear reaction-diffusion model, to locate and analyze its bifurcation point. We demonstrate the method's ability to traverse simple fold points and investigate its convergence properties with respect to both spatial discretization and pseudo-arclength step size.

## Code
Included in this ReadME is a a description of the code files and how they are used

Files natCont and pseudoArcContNonSym implement the main numerical methods of this project: natural and pseudo-arclength continuation respectively. File newtonSolve implements Newtons method as used in the corrector step of continuation.

Files testNatCont and testPacNonSym implement both continuation methods on the Bratu problem. The first file is used to generate figure 3 from the article. The second file is used to generate figures 4 and 5. 

The file generateUExact is where I generate figure 1. 

File PACError is where I perform the numerical experiments. This file is used to generate figures 6,7,8 and Table 1.



## Required files structure

- `README.md` — this file
- `pdf/` — location for the final PDF paper
- `bio/` — location for your bio information and image

