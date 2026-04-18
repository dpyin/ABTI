This repository is used to manage the code related to the paper ["On the Conjecture of Stability Preservation in Arbitrary-Order Adams-Bashforth-Type Integrators"](https://link.springer.com/article/10.1007/s10543-026-01120-0), and it contains the following content:

1. "Time_Matrix.m" generates time discretization matrices $\mathbf{A}, \mathbf{S}(\alpha), \mathbf{F}$ and $\mathbf{S}(0)$ based on parameter $\alpha$ and order $q$.  
2. "zeta_and_z.m" is the generation script for Figure 2 in the paper, i.e., the *root locus curve*. Readers can modify the order $q$ and parameter $\alpha$ according to their needs to verify the observation mentioned in Remark 1 of the paper.  
3. "check_BV.m" corresponds to the generation script for Figures 3 and 4 in the paper.  
4. "test_ODE.m" corresponds to Example 1 in the paper, i.e., the accuracy test for ODEs.  
5. ".m" corresponds to Example 2 in the paper, i.e., the test for the optimal CFL condition number for parabolic equations.  
6. "compare_RoAS_3.m" corresponds to the generation script for Figure 6 in the paper.
