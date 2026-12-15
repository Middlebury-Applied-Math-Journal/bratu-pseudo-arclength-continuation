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
sStep = .01;

%%
[Us, rs, bifPoint, numNewton, condNumber, diff] = pseudoArcContNonSym(0, u0, residualFunc, residualJacob, sStep, 5000, 20);
Us = [zeros(1,length(rs));Us;zeros(1,length(rs))];
bifInd = find(rs == max(rs));
numNewton(isnan(numNewton)) = [];
%% Test bifPoint error for different deltaS values
bifPointKnown = 3.513830719;
sStepMesh = .001:.001:.75;
bPoint = NaN(length(sStepMesh),1);
for i = 1:length(sStepMesh)
    [~, ~, bif] = pseudoArcContNonSym(0, u0, residualFunc, residualJacob, sStepMesh(i), 1000, 20);
    bPoint(i) = bif;
end
figure
plot(sStepMesh, abs(bPoint-bifPointKnown))
% Test bifPoint error for different h value
hs = 1./(5:1:50);
bPoint = NaN(length(hs),1);

for i = 1:length(hs)
    h = hs(i);
    xMesh = x0:h:xn;
    n = length(xMesh);
    m = n - 2;                      

    % 1D Bratu: u'' - r*exp(u) = 0, u(0)=u(1)=0   (u is an m-by-1 column)
    residualFunc = @(z) [0; z(1:end-2)] - 2*z(1:end-1) + [z(2:end-1); 0] + h^2*z(end)*exp(z(1:end-1));

    e = ones(m-1,1);
    residualJacob = @(z) [diag(-2 + h^2*z(end)*exp(z(1:end-1))) + diag(e,-1) + diag(e,1), h^2.*exp(z(1:end-1))];

    u0 = zeros(m,1);
    [~, ~, bifPoint] = pseudoArcContNonSym(0, u0, residualFunc, residualJacob, .1, 400, 20);

    bPoint(i) = bifPoint;
end
figure
plot(hs, abs(bPoint-bifPointKnown))
%% Create Data for Heatmap, try PAC with array of different deltaS and h
bifPointKnown = 3.513830719;
sStepMesh = 1./2.^(1:1:8);           
hs = 1./2.^(1:1:8);
bPoint = NaN(length(sStepMesh),length(hs));
for i = 1:length(sStepMesh)
    sStep = sStepMesh(i);
    for k = 1:length(hs)
        h = hs(k);
        xMesh = x0:h:xn;
        n = length(xMesh);
        m = n - 2;                      
    
        % 1D Bratu: u'' - r*exp(u) = 0, u(0)=u(1)=0   (u is an m-by-1 column)
        residualFunc = @(z) [0; z(1:end-2)] - 2*z(1:end-1) + [z(2:end-1); 0] + h^2*z(end)*exp(z(1:end-1));

        e = ones(m-1,1);
        residualJacob = @(z) [diag(-2 + h^2*z(end)*exp(z(1:end-1))) + diag(e,-1) + diag(e,1), h^2.*exp(z(1:end-1))];
    
        u0 = zeros(m,1);
        [~, ~, bifPoint] = pseudoArcContNonSym(0, u0, residualFunc, residualJacob, sStep, 50000, 20);
    
        bPoint(i,k) = bifPoint;
    end
end
err = (abs(bPoint - bifPointKnown));
%% Create Heatmap Using Image SC
figure

ax = subplot(1,2,1) ; % create axes variable
set ( ax , 'XScale' , 'log' , 'YScale' , 'log');
hold on
err_ds = err(:,end);
err_dh = err(end,:);
loglog(sStepMesh, err_ds, 'o-', 'LineWidth', 2, DisplayName='\Deltas')
loglog(hs, err_dh, 'o-', 'LineWidth', 1.5, DisplayName='h')
loglog(sStepMesh, sStepMesh.^2, 'r--', 'LineWidth', 1.5, DisplayName='Second-Order Convergence')

xlabel('h,\Deltas')
ylabel('Absolute bifurcation point error')
title('Convergence to Bifurcation Point')
legend
hold off

%Obtained with AI, asked AI for a color map that fit the section themes
anchors = [0.94 0.97 0.94; 0.76 0.87 0.78; 0.54 0.72 0.60;
           0.33 0.55 0.43; 0.16 0.36 0.28];
anchorPositions = linspace(0,1,size(anchors,1));
cmap = interp1(anchorPositions, anchors, linspace(0,1,256));

subplot(1,2,2)
imagesc(1:length(hs), 1:length(sStepMesh), log10(err))


colormap(cmap)
clim([min(log10(err(:))), max(log10(err(:)))])

xticks(1:length(hs))
xticklabels(string(hs))

yticks(1:length(sStepMesh))
yticklabels(string(sStepMesh))

xlabel('h')
ylabel('\Deltas')
title('Absolute Error in Estimated Bifurcation Point')

colorbar.Ticks = -5:-1;
colorbar.TickLabels = {'10^{-5}', '10^{-4}', '10^{-3}', '10^{-2}', '10^{-1}'};

%% Visualizing Error when selecting analytical solution based off peak
xMesh = 0:h:1;
amps = max(Us);
alpha = acosh(exp(amps/2));
rEx   = 8*alpha.^2 ./ cosh(alpha).^2;
uEx = @(x,i)  2*log(cosh(alpha(i))./(cosh(alpha(i).*(1-2.*x))));
errR   = abs(rs(:)' - rEx);
relR   = errR ./ rEx;
uExVals = uEx(xMesh, bifInd);
figure
hold on
plot(xMesh, abs(uExVals-Us(:,bifInd).'), 'o-', Linewidth=2, Color='#3d7a99')
xlabel('x'); ylabel('|u_i-u(x_i)|'); title('Error in Solution Profile')

%%
x0 = 0; xn = 1;
h = .05;
xMesh = x0:h:xn;
n = length(xMesh);
m = n - 2;                      
residualFunc = @(u,r) [0; u(1:end-1)] - 2*u + [u(2:end); 0] + h^2*r*exp(u);
e = ones(m-1,1);
residualJacob = @(u,r) diag(-2 + h^2*r*exp(u)) + diag(e,-1) + diag(e,1);

u0 = zeros(m,1);
rStep = .01;
%perform natural parameter continuation
[UsNat, rsNat, nnNat, diffNat] = natCont(0, 3.6, u0, residualFunc, residualJacob, rStep);

%%
hs = 2.^-(2:7);
sStep = 0.01;  maxIter = 100000;
figure;
set(axes, yscale='log')
hold on
for i = 1:length(hs)

    h = hs(i);
    xMesh = (0:h:1)';
    m   = numel(xMesh) - 2;
    mid = round(0.5/h);                       % midpoint is a grid point

    Fres = @(z) [0; z(1:end-2)] - 2*z(1:end-1) + [z(2:end-1); 0] + h^2*z(end)*exp(z(1:end-1));

    e = ones(m-1,1);
    Fjac = @(z) [diag(-2 + h^2*z(end)*exp(z(1:end-1))) + diag(e,-1) + diag(e,1), h^2.*exp(z(1:end-1))];

    [Uss, rs] = pseudoArcContNonSym(0, zeros(m,1), Fres, Fjac, sStep, maxIter, 10);
    Uss = [zeros(1,length(rs));Uss;zeros(1,length(rs))];
    uInf = max(Uss);
    [~, maxInd] =  max(rs);
    as = acosh(exp(uInf/2));
    uSols = NaN(size(Uss));
    infError = zeros(length(rs),1);
    for j = 1:length(rs)
        uSols(:,j) = 2*log(cosh(as(j))./cosh(as(j)*(1-2.*xMesh)));
        err = (uSols(:,j) - Uss(:,j));
        infError(j) = max(abs(err));
    end
    plot(uInf(2:end), infError(2:end), LineWidth=2, Color = '#3d7a99')
end






xline(uInf(maxInd), '--', LineWidth=2, Color = '#1a6321')
xlabel('||u||_\infty'); ylabel('e_k'); title('Error Along Solution Branch')
%%
uInfTargets = [0.5 1.18 3];
hs = 2.^-(2:7);
errAll = NaN(length(uInfTargets), length(hs));
targetInds = NaN(length(hs), length(uInfTargets));
sStep = 0.01;  maxIter = 10000;

figure; 


ax = subplot(2,1,1); hold(ax,'on');
ax.YScale = 'log';
cols = [
    0.20 0.34 0.48;  % muted navy blue
    0.29 0.47 0.59;  % slate blue
    0.39 0.58 0.65;  % dusty blue
    0.43 0.64 0.58;  % muted teal
    0.40 0.62 0.45;  % sage green
    0.57 0.68 0.38   % muted olive green
];

rose = [190 112 125]/255;    
sage = [115 145 125]/255;   
gold = [205 160 90]/255;    
colors = {rose sage gold};

for i = 1:numel(hs)
    h = hs(i);
    xMesh = (0:h:1)';
    xInt  = xMesh(2:end-1);                 % interior points only
    m     = numel(xInt);

    Fres = @(z) [0; z(1:end-2)] - 2*z(1:end-1) + [z(2:end-1); 0] ...
                + h^2*z(end)*exp(z(1:end-1));
    e = ones(m-1,1);
    Fjac = @(z) [diag(-2 + h^2*z(end)*exp(z(1:end-1))) + diag(e,-1) + diag(e,1), ...
                 h^2.*exp(z(1:end-1))];

    [Uss, rs, bifPoint] = pseudoArcContNonSym(0, zeros(m,1), Fres, Fjac, sStep, maxIter, 50);

    uInf = max(Uss, [], 1);                 % 1-by-N, peak of each solution
    as   = acosh(exp(uInf/2));              % alpha matched at the peak

    % analytic profiles, vectorized: (m x 1) with (1 x N) -> m x N
    uSols    = 2*log( cosh(as) ./ cosh(as.*(1 - 2*xInt)) );
    infError = max(abs(uSols - Uss), [], 1);

    plot(ax, uInf(2:end), infError(2:end), 'LineWidth', 2, ...
         'Color', cols(i,:), 'DisplayName', sprintf('h = 2^{%d}', log2(h)));
    for j = 1:length(uInfTargets)
        T = uInfTargets(j);  
        targetInds(i,j) = find(uInf(2:end-1) < T & uInf(3:end) >= T);
        plot(uInf(targetInds(i,j)), infError(targetInds(i,j)), '.', MarkerSize=20, HandleVisibility='off', Color = colors{j})
        errAll(i,j) = infError(targetInds(i,j));
    end
    
end
[~, maxInd] =  max(rs);
xline(uInf(maxInd), '--', LineWidth=2, Color = 'k', DisplayName='fold')
xlabel('||u||_\infty'); ylabel('e_k'); legend; title('Error Along Solution Branch')
xlim([0 6.6])

subplot(2,1,2)
loglog(hs, errAll(:,1), '-o', Color = colors{1}, LineWidth = 2, DisplayName = '||u||_\infty = 0.5(Lower Branch)')
hold on
loglog(hs, errAll(:,2), '-o', Color = colors{2}, LineWidth = 2, DisplayName = '||u||_\infty = 1.18(Fold)')
loglog(hs, errAll(:,3), '-o', Color = colors{3}, LineWidth = 2, DisplayName = '||u||_\infty = 3(Upper branch)')
loglog(hs, hs.^2, 'k--', LineWidth = 2, DisplayName='2nd-Order Reference')
xlabel('h'); ylabel('e_k'); legend; title('Order of Convergence')


%%
condNumberNat = NaN(1, length(rsNat));
rTarg = .5:.5:3.5;
for i = 1:length(rsNat)
    condNumberNat(i) = cond(residualJacob(UsNat(i,:), rsNat(i)));
end
[~, iS] = min(abs(rs(:) - rTarg), [], 1);  
[~, iR] = min(abs(rsNat(:) - rTarg), [], 1);

T = table(rTarg.', condNumberNat(iR).',condNumber(iS).', nnNat(iR), numNewton(iS).', diffNat(iR), diff(iS).')
figure
plot(rsNat, max(UsNat.'))
figure
hold on
semilogy(max(UsNat(1:end-2,:).'), condNumberNat(1:end-2), LineWidth = 2)
semilogy(max(Us(:,1:maxInd)), condNumber(1:maxInd))
xline(uInf(maxInd), '--', LineWidth=2, Color = '#1a6321')




