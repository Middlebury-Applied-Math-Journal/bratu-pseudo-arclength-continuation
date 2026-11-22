%% Test Pseudo-Arclength Continuation
disp('-----------Pseudo-Arclength Continuation----------------')
clear
x0 = 0; xn = 1;
h = .05;
xMesh = x0:h:xn;
n = length(xMesh);
m = n - 2;                      

% 1D Bratu: u'' - r*exp(u) = 0, u(0)=u(1)=0   (u is an m-by-1 column)
residualFunc = @(z) [0; z(1:end-2)] - 2*z(1:end-1) + [z(2:end-1); 0] + h^2*z(end)*exp(z(1:end-1));

e = ones(m-1,1);
residualJacob = @(z) [diag(-2 + h^2*z(end)*exp(z(1:end-1))) + diag(e,-1) + diag(e,1), h^2.*exp(z(1:end-1))];

u0 = zeros(m,1);
sStep = .1;


[Us, rs, bifPoint] = pseudoArcContNonSym(0, u0, residualFunc, residualJacob, sStep, 1000, 30);

%% Check that Newton Residual is Small
sol_length = length(rs);
res = zeros(sol_length,1);
%check newton residual for each solution
for i = 1:sol_length
    curr = Us(:,i);
    Fval = residualFunc([curr; rs(i)]);
    res(i) = norm(Fval);
end

disp("The maximum residual is " + string(max(res)))
%% Find Solution Values for Given r
%Augment our solutions with zero boundary conditions
Us = [zeros(1,length(rs)); Us; zeros(1,length(rs))];
%find index of bifurcation point
bifInd = find(rs == max(rs));
r1Inds = zeros(1,2);
r2Inds = zeros(1,2);
ind1  = 1;
ind2 = 1;
%find indexes where r=1,2
for i =2:length(rs)
    if ((rs(i-1)-1)*(rs(i)-1)<0)
        r1Inds(ind1) = find(abs((rs-1)) == min(abs(rs(i)-1), abs(rs(i-1)-1)));
        ind1 = ind1+1;
    end
    if ((rs(i-1)-2)*(rs(i)-2)<0)
        r2Inds(ind2) = find(abs((rs-2)) == min(abs(rs(i)-2), abs(rs(i-1)-2)));
        ind2 = ind2+1;
    end
end

%% Make bifurcation plot 
cBlue   = [0 114 178]/255;
cVerm   = [213 94 0]/255;
cGreen  = [0 158 115]/255;

infNorm = zeros(length(rs),1);
for i=1:length(rs)
    infNorm(i) = norm(Us(:,i), inf);
end
figure

subplot(1,2,1)
hold on
plot(rs, infNorm, 'LineWidth', 2, Color='k')
plot(rs(r1Inds(1)), infNorm(r1Inds(1)), '.', MarkerSize=30, Color=cBlue)
plot(rs(r1Inds(2)), infNorm(r1Inds(2)), 'o', LineWidth=3, MarkerSize=7, Color=cBlue)
plot(rs(r2Inds(1)), infNorm(r2Inds(1)), '.', MarkerSize=30, Color=cVerm)
plot(rs(r2Inds(2)), infNorm(r2Inds(2)), 'o', LineWidth=3, MarkerSize=7, Color=cVerm)
plot(rs(bifInd), infNorm(bifInd), '.', MarkerSize=20, Color=cGreen)
xlabel('r')
ylabel('||u||_\infty')
title('Bifurcation Diagram')

subplot(1,2,2)
hold on
plot(xMesh, Us(:,r1Inds(1)), LineWidth=2, DisplayName='r=1', Color=cBlue);
plot(xMesh, Us(:,r1Inds(2)), LineWidth=2, LineStyle='--', HandleVisibility='off', Color=cBlue);
plot(xMesh, Us(:,r2Inds(1)), LineWidth=2, DisplayName='r=2', Color=cVerm);
plot(xMesh, Us(:,r2Inds(2)), LineWidth=2, LineStyle='--', HandleVisibility='off', Color=cVerm);
plot(xMesh, Us(:,bifInd),    LineWidth=2, DisplayName='r=3.5 (near fold)', Color=cGreen);
xlabel('x'); ylabel('u(x)')
legend
title('Bratu Solution Profiles')
legend


%% Determine Eigenvalues of Jacobian along Bifurcation Curve 
numSolutions = size(Us,2);
eigens = NaN(1,numSolutions);
bifPointKnown = 3.513830719;

for i = 1:numSolutions
    z = [Us(2:end-1,i); rs(i)];
    Jval = residualJacob(z);
    %Just taking the F_u portion of the augmented Jacobian
    J_u = Jval(:,1:end-1);
    eigens(i) = max(eig(J_u));

end
%Determine where stability changes for plotting purposes
for i = 2:length(eigens)
    if eigens(i-1)*eigens(i)<0
        stab = i;
        break
    end
end

figure
hold on
plot(rs(1:stab), eigens(1:stab), LineWidth=2, Color = '#1a6321')
plot(rs(stab+1:end), eigens(stab+1:end), '--', LineWidth=2, Color = '#1a6321')
title('Local Stability of Solutions')
xlabel('r'); ylabel('Max(\mu)')


