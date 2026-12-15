
%% Generate a plot of the transcendental value, and how it changes with r

%parameters
r = [2 3.51 5];
as = NaN(length(r),2);

%for each r-value, solve transcendental
for i = 1:length(r)
    f = @(a) cosh(a) - 4*a/sqrt(2*r(i));
    as(i,1) = fzero(f,1);
    as(i,2) = fzero(f,3);
end

navy = [48 68 92]/255;      
rose = [190 112 125]/255;    
sage = [115 145 125]/255;   
gold = [205 160 90]/255;     

figure
subplot(1,2,1);
hold on;

a_mesh = linspace(0,3,500);
a_mesh_cosh = linspace(0,3,40);
%plot transcendental
plot(a_mesh_cosh,cosh(a_mesh_cosh), '-*','Color',navy,'LineWidth',2.5, 'DisplayName','cosh(\alpha)');
plot(a_mesh,4*a_mesh./sqrt(2*r(1)),'Color',rose,'LineWidth',3, 'DisplayName','r=2');
plot(a_mesh,4*a_mesh./sqrt(2*r(2)),'Color',sage,'LineWidth',3, 'DisplayName','r=3.51');
plot(a_mesh,4*a_mesh./sqrt(2*r(3)), 'Color',gold,'LineWidth',3, 'DisplayName','r=5');

plot(as(1,:),cosh(as(1,:)),'.', 'Color',rose, 'MarkerSize',40,'HandleVisibility','off');
plot(as(2,1),cosh(as(2,1)),'.', 'Color',sage, 'MarkerSize',40,'HandleVisibility','off');

legend
xlabel('\alpha');
ylabel('Function value');
title('Transcendental Equation');
xlim([0 3]);
ylim([0 6]);


%% RIGHT: Temperature profiles
subplot(1,2,2);

hold on;
x_mesh = linspace(0,1,500);
u = @(a,x) 2*log(cosh(a)./cosh(a*(1-2*x)));

plot(x_mesh,u(as(1,1),x_mesh), 'Color',rose,'LineWidth',3,'DisplayName','r=2 (lower)');
plot(x_mesh,u(as(1,2),x_mesh),'--', 'Color',rose,'LineWidth',3,'DisplayName','r=2 (upper)');
plot(x_mesh,u(as(2,1),x_mesh),'Color',sage,'LineWidth',3,'DisplayName','r=3.51');

xlabel('x');
ylabel('u(x)');
title('Steady-State Temperature Profiles')
legend
xlim([0 1]);



