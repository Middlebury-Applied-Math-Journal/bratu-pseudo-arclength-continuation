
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
├── Expirements_and_Validations/
│   Contains all experiments ran to generate figures and validate methods.
    PACerror.m performs expirements regarding error analysis of the continuation methods.
    generateUexact.m is the code for plotting and validating the analytical solutions to the Bratu Problem, used to generate Figure 1 in the Journal Article
    pacExpirements.m is the code for performing any validation of the continuation methods, including the code to generate the bifurcation diagrams, and stability plot.
    testNatCont.m tests and validates the NatCont function, and is used to generate Figure 2
├── Figures/
│   Contains all figures in final write-ip
├── Article/
│   Contains a final pdf of the journal article
├── bio/
│   Contains everything needed for bio, including text and photo.
└── src/
|    Includes all function files, such as PAC, NC, Newtons
```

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


