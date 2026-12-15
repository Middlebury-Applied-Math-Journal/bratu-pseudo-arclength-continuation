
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

**Code:** ChatGPT was used primarily to generate color maps to increase the aesthetics of figures 1,4,6, and 7. Additionally, ChatGPT was used for trouble shooting bugs when making the original PAC function file. Any recommendations from AI were then verified when the file produced the known bifurcation diagram of the Bratu Problem.  

**Article:** ChatGPT was used to help generate Latex to make Table 1, as I was mostly unfamiliar with how to do so. Additionally, ChatGPT was used in the synthesis of sources, primarily at the beginning of the semester, when advanced research journals didn't communicate ideas in a clear enough way for me. As the semester progressed and I became more familiar with continuation, I stopped using ChatGPT to help understand steps in papers.

**Figures:** Other than generating color schemes, no AI was used in the production of figures for this article.

### Existing Repositories and Code Resources

"All code was written from scratch using standard MATLAB functionality and documentation. No external code repositories or tutorials were utilized."


