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


[Us, rs, bifPoint, numNewton, condNumber, diff] = pseudoArcContNonSym(0, u0, residualFunc, residualJacob, sStep, 1000, 30);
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
%% Error Along Solution Branch when choosing analytical solution off r
bifPointKnown = 3.513830719;
uInf = max(Us);
alphasGuess = acosh(exp(uInf/2));
as = NaN(1,length(rs));
as(1)=0;
[~, maxInd] =  max(rs);

for i=2:length(rs)
    f = @(a) cosh(a) - 4*a/sqrt(2*rs(i));
    df = @(a) sinh(a) - 4/sqrt(2*rs(i));
    if i < maxInd
        [aNewt, ~, ~] = newtonSolve(0, f, df, 1e-8, 200);
        as(i) = aNewt;
    else
        [aNewt, ~, ~] = newtonSolve(5, f, df, 1e-8, 200);
        as(i) = aNewt;
    end
    
end

figure
hold on
plot(max(Us), err, LineWidth=2)
xlabel('||U||_\infty'); ylabel('Max Error');
%%
uInf = max(Us);
[~, maxInd] =  max(rs);
as = acosh(exp(uInf/2));
uSols = NaN(size(Us));
infError = zeros(length(rs),1);
for i = 1:length(rs)
    uSols(:,i) = 2*log(cosh(as(i))./cosh(as(i)*(1-2.*xMesh)));
    err = (uSols(:,i) - Us(:,i));
    infError(i) = max(abs(err));
end

figure; 
set(axes, yscale='log')
hold on
plot(uInf(2:end), infError(2:end), LineWidth=2, Color = '#3d7a99')
xline(uInf(maxInd), '--', LineWidth=2, Color = '#1a6321')
xlabel('||u||_\infty'); ylabel('e_k'); title('Error Along Solution Branch')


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




