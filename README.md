
# Numerical Bifurcation Analysis of the One-Dimensional Bratu Problem Using Pseudo-Arclength Continuation

## Abstract

Understanding the behavior of nonlinear differential equations requires identifying and analyzing their bifurcation points, where the number or stability of solutions may change. When analytical solutions are difficult to obtain, numerical methods provide an important tool for bifurcation analysis. However, numerically tracking solution branches can be challenging, particularly near fold points, where standard continuation methods may fail. This project investigates pseudo-arclength continuation, a numerical method for tracking solution branches as a bifurcation parameter varies, including through fold points. We apply this method to the one-dimensional Bratu problem, a steady-state equation arising from a nonlinear reaction-diffusion model, to locate and analyze its bifurcation point. We demonstrate the method's ability to traverse simple fold points and investigate its convergence properties with respect to both spatial discretization and pseudo-arclength step size.

## Repository Structure

The repository is organized as follows:

```text
Bratu-Pseudo-Arclength-Continuation/
│
├── README.md
│
├── Main/
│   ├── main.m
│   └── [additional main scripts]
│
├── Continuation/
│   ├── pseudoArcContNonSym.m
│   ├── natCont.m
│   └── [additional continuation functions]
│
├── Analysis/
│   ├── [stability analysis scripts]
│   ├── [error analysis scripts]
│   └── [refinement study scripts]
│
├── Figures/
│   └── [generated figures]
│
└── Functions/
    ├── residualFunc.m
    ├── residualJacob.m
    └── [additional supporting functions]
```

*Note: Replace the example directory and file names above with the actual organization of your repository.*

## Instructions for Running the Code

The code was developed and tested using MATLAB [version].

### Requirements
- MATLAB [version or newer].
- Required toolboxes: [list toolboxes, or state "None"].

### Running the Code
1. Clone or download this repository.
2. Open MATLAB and set the repository directory as the current working directory.
3. Add the repository and its subdirectories to the MATLAB path:
   ```matlab
   addpath(genpath(pwd))
   ```
4. Navigate to the `Main` directory and run:
   ```matlab
   main
   ```
5. Additional scripts for stability, error, and refinement analyses can be found in the corresponding directories.

## Attribution and AI Disclosure

### AI Tool Usage (Code and Article)

**Code:** [Describe any generative AI tools used in developing or modifying the code, including the specific functions involved and how the generated output was verified.]

**Article:** [Describe any generative AI tools used in preparing the written article, including proofreading, editing, or mathematical explanations.]

**Figures:** [Describe any generative AI tools used to generate or modify figures, diagrams, or other visual materials.]

If no generative AI tools were used for a particular component, explicitly state:
"No generative AI tools were used in this component of the project."

### Existing Repositories and Code Resources

[List any external repositories, tutorials, or code resources used in developing this project. For each source, identify the specific functions or files utilized and explain how they were adapted.]

If no external repositories or code resources were used, state:

"All code was written from scratch using standard MATLAB functionality and documentation. No external code repositories or tutorials were utilized."


