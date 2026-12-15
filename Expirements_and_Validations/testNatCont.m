%% Test Natural Continuation on Bratu Problem

x0 = 0; xn = 1;
h = .05;
xMesh = x0:h:xn;
n = length(xMesh);
%num of interior points
m = n - 2;                      

% Define Residual Function
residualFunc = @(u,r) [0; u(1:end-1)] - 2*u + [u(2:end); 0] + h^2*r*exp(u);

e = ones(m-1,1);
%Define the Jacobian
residualJacob = @(u,r) diag(-2 + h^2*r*exp(u)) + diag(e,-1) + diag(e,1);

u0 = zeros(m,1);

rStep = .01;
%perform natural parameter continuation
[Us, rs] = natCont(0, 3.6, u0, residualFunc, residualJacob, rStep);
%% Check that Newton Residual is Small
sol_length = length(rs);
res = zeros(sol_length,1);
%check newton residual for each solution
for i = 1:sol_length
    curr = Us(i,:)';
    Fval = residualFunc(curr, rs(i));
    res(i) = norm(Fval);
end

disp("The maximum residual is " + string(max(res)))
%% Calculate Infinity Norm and Plot for Bifurcation Diagram
infNorm = zeros(length(rs),1);
for i=1:length(rs)
    infNorm(i) = norm(Us(i,:), inf);
end

sage = [115 145 125]/255;   
figure
plot(rs, infNorm, 'LineWidth', 2, Color = sage)
xlabel('r')
ylabel('||u||_\infty')
title('Bifurcation Diagram')



