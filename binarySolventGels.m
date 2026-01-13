% clc;clear;close all
syms lambda CA CB Lg

%% parameters
% phiAext = [0.1:0.1:0.9];
% phiBext = 1-phiAext;
chiAP = 0.2;
chiBP = 0.2;
chiAB = -0.9;
kT = 4e-21;
nu = 1e-28;
N = 1e-3/nu;

i = 1;
for phiAext = [0.01 0.1:0.05:0.9 0.99]
    phiBext = 1-phiAext;

    %% force balance
    eq1 = -3*Lg*lambda^2 + 0.5*N*kT*(6*lambda - 6/lambda) == 0;
    %% chemical balance
    eq2 = Lg*nu + kT*(nu*log(nu*CA/(CA*nu + CB*nu + 1)) + (nu/(CA*nu + CB*nu + 1) ...
        - nu^2*CA/(CA*nu + CB*nu + 1)^2)*(CA*nu + CB*nu + 1) - nu^2*CB/(CA*nu + CB*nu + 1) ...
        + chiAP*nu/(CA*nu + CB*nu + 1) - chiAP*nu^2*CA/(CA*nu + CB*nu + 1)^2  ...
        - chiBP*nu^2*CB/(CA*nu + CB*nu + 1)^2 + chiAB*nu^2*CB/(CA*nu + CB*nu + 1) ...
        - chiAB*nu^3*CB*CA/(CA*nu + CB*nu + 1)^2)/nu == kT*(log(phiAext) + chiAB*(1 - phiAext)^2);
    eq3 = Lg*nu + kT*(-nu^2*CA/(CA*nu + CB*nu + 1) + nu*log(nu*CB/(CA*nu + CB*nu + 1)) ...
        + (nu/(CA*nu + CB*nu + 1) - nu^2*CB/(CA*nu + CB*nu + 1)^2)*(CA*nu + CB*nu + 1) ...
        - chiAP*nu^2*CA/(CA*nu + CB*nu + 1)^2 + chiBP*nu/(CA*nu + CB*nu + 1) ...
        - chiBP*nu^2*CB/(CA*nu + CB*nu + 1)^2 + chiAB*nu^2*CA/(CA*nu + CB*nu + 1) ...
        - chiAB*nu^3*CB*CA/(CA*nu + CB*nu + 1)^2)/nu == kT*(log(phiBext) + chiAB*(1 - phiBext)^2);
    %% incompressibility
    eq4 = CA*nu + CB*nu + 1 == lambda^3;

    %% solve eqns
    eqs = [eq1, eq2, eq3, eq4];
    var = [lambda CA CB Lg];
    sol = solve(eqs,var);
    JA(i) = double(nu*sol.CA);
    JB(i) = double(nu*sol.CB);
    J(i) = double(sol.lambda^3);

    i = i+1
end

phiAext = [0.01 0.1:0.05:0.9 0.99];
plot(phiAext,JA,'LineWidth',2);hold on
plot(phiAext,JB,'LineWidth',2);hold on
plot(phiAext,J,'LineWidth',2);hold on

legend('Solvent A','Solvent B','Gel')
xlabel('Volume fraction of solvent A in external binary solvent');
ylabel('Volume ratio, \itJ')
set(gca,'fontsize',14)
title('\chi_{AP} = 0.2, \chi_{BP} = 0.2, \chi_{AB} = -0.9')