function [Xs, rs, bifPoint, numNewton, condNumber, diff] = pseudoArcContNonSym(r0, x0, F, J, deltaS, maxIt, maxS)
% INPUTS:
%   r0, x0  - initial solution
%   F       - nonlinear system F(x,r)
%   J       - Jacobian of F with respect to [x;r]
%   deltaS  - arclength step size
%   maxIt   - maximum number of continuation steps
%   maxS    - maximum total arclength
%
% OUTPUTS:
%   Xs      - solution vectors
%   rs      - corresponding parameter values
%   bifPoint - estimated parameter value at a fold
%   numNewton - contains the number of Newton iterations required at each
%      step of continuation
%   condNumber - contains the condition number of the augmented 
%       pseudo-arclength Jacobian at every solution point
%   diff - contains the difference between initial guess and converged
%       solution at every iteration

    n = length(x0);
    Xs = zeros(n, maxIt+1);
    rs = zeros(1, maxIt+1);
    Xs(:,1) = x0;
    rs(1) = r0;
    bifPoint = NaN;
    %calculate initial tangent vector
    Jval = J([x0; r0]);
    T = null(Jval);
    T = T(:,1);
    T = T / norm(T);
    %tol/iter for Newtons
    tol = 1e-12;
    newtonMaxIt = 300;

    iter = 1;
    arclength = 0;
    numNewton = NaN(1,maxIt+1);
    condNumber = NaN(1,maxIt+1);
    diff = NaN(1,maxIt+1);

    while iter <= maxIt && arclength < maxS

        % Current solution
        z = [Xs(:,iter); rs(iter)];
        % Calculate tangent at current solution
        Jval = J(z);
        Tnew = null(Jval);
        Tnew = Tnew / norm(Tnew);

        % Enforce consistent orientation
        if T.' * Tnew < 0
            Tnew = -Tnew;
        end

        % Predictor
        zPred = z + deltaS*Tnew;

        % Augmented nonlinear system
        G = @(z) [F(z); Tnew'*(z-zPred)];

        % Augmented Jacobian
        JG = @(z) [J(z); Tnew'];
        condNumber(iter) = cond(JG(z));
        % Newton corrector
        [zNew, exitFlag, numIter] = newtonSolve(zPred, G, JG, tol, newtonMaxIt);
        numNewton(iter) = numIter;
        diff(iter) = norm(zNew-zPred);
        if exitFlag ==1
            disp('Newtons did not converge')
            break;
        end
        % Check for a fold (parameter tangent changes sign)
        if Tnew(end)*T(end) < 0
            frac = -T(end)/(Tnew(end)-T(end));
            bifPoint = rs(iter) + frac*(zNew(end)-rs(iter));
        end

        % Store corrected solution
        Xs(:,iter+1) = zNew(1:n);
        rs(iter+1) = zNew(end);
        T = Tnew;
        iter = iter+1;
        arclength = arclength+deltaS;
    end
    %Delete points we did not reach
    Xs = Xs(:,1:iter);
    rs = rs(1:iter);
    condNumber = condNumber(~isnan(condNumber));
    diff = diff(~isnan(diff));
    numNewton = numNewton(~isnan(numNewton));
    if iter >= maxIt
        disp('maxIter reached')
    end
end
