function [zNew, exitFlag, iter] = newtonSolve(z0, F, JF, tol, maxIter)
%INPUTS:
%   z0 is initial guess
%   F(z)=0 is system 
%   JF is Jacobian of F
%   tol is the tolerance for convergence
%   maxIter is max number of iterations allowed
%OUTPUTS:
%   xNew is the approximated solution to F = 0
%   exitFlag = 1 if not converged, 0 if converged
%   iter is the number of iterations that were required
%GOAL:
%   solve F(xSym)=0 using newtons method
%   Newton Step is x_new = x_old-J_inv(x_old)F(x_old)

    zNew=z0;
    residual = norm(F(zNew));
    iter = 0;

    while residual>tol && iter<maxIter
        Jac = JF(zNew);%substitute for J(x)
        Fz = F(zNew);%substitude for F(x)
        dx = Jac\Fz; %solve system J*dx=Fx instead of calculating J_inv, so dx = J^(-1)Fx
        zNew = zNew-dx;
        residual = norm(F(zNew));%calculate error of current step
        iter=iter+1;
    end
    exitFlag = (iter == maxIter);
end
