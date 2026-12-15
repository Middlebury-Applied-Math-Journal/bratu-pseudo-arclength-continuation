function [Us, rs, numNewton, diff] = natCont(rMin, rMax, u0, F, J, h)
 %INPUTS:
 %  rMin,rMax are min/max bounds for r. rMin corresponds to
 %      'easy'solution
 %  u0 is the initial/'easy' solution of the system
 %  F is non-linear system to solve
 %  J is Jacobian of F
 %  h is discretization step-size, assuming h divides rMax-rMin
 %OUTPUTS:
 %  Us is a matrix of every solution obtained on solution branch
 %  rs is each r value corresponding to a solution
 %  numNewton contains the number of Newton iterations required at each
 %      step of continuation
 %  diff contains the difference between each initial guess and final
 %      converged value from Newtons Method
    rs = (rMin:h:rMax).';
    Us = zeros(length(rs), length(u0));

    xGuess = u0;
    numNewton = zeros(length(rs),1);
    diff = zeros(length(rs),1);

    for k = 1:length(rs)
        %Evaluate residual and jacobian at current r value
        r = rs(k);
        Fr = @(u) F(u,r);
        Jr = @(u) J(u,r);
        %Corrector Step
        [xNew, exitFlag, iter] = newtonSolve(xGuess, Fr, Jr, 1e-8, 20);
        numNewton(k) = iter;
        diff(k) = norm(xNew-xGuess);
        if exitFlag == 1
            disp('Newtons did not converge')
            break
        end

        Us(k,:) = xNew;
    end 
    %Remove unused values if we did not make it to rMax
    diff = diff(~isnan(diff));
    numNewton = numNewton(~isnan(numNewton));
end
