function [el2, eh1, einf] = ABTI_ODE(alp, q, Nt)

%-------------------------
opt.startup = 1;
% 0: using exact solution 
% 1: Newton iteration

%---------------- setting 
opt.ode = 2;
% 1:linear stability test
% 2:Allen-Cahn ODE
% 3:right-hand side 

opt.potential = 1;
% 1:double well
% 2:Florry-Hugins

T = 1;
kappa = 0; fprintf('stabilization parametter:%d \n', kappa)
tht = 2*pi*linspace(0, 1, q+1)'; tht = tht(2:end);


[A, Sa, F, S0] = Time_Matrix(alp, q);
B0 = S0*F;
Ba = Sa*F;

dt = 1/Nt; r  = dt/alp;
Nt = ceil(T/dt);
t = 0:dt:Nt*dt;

epss  = .5;

switch opt.ode
    case 1
        lmd  = - 12; % (q-1)^2;
        rl = r*lmd;  % r * \lamda
        u0 = 1;
        u = @(t) u0*exp(lmd*t);
    case 2
        % u0 = (2*rand - 1)*2;
        u0 = .01;
        u = @(t) u0./sqrt(exp(-2*t/epss^2) + u0^2*(1-exp(-2*t/epss^2)));
    case 3
        u   = @(t)   cos(t);
        rhs = @(t) - sin(t);
        RHS = rhs(t + r*exp(1i*tht));
    case 5
        k = 1.3;
        u = @(t) sin(t.^k);
        rhs = @(t) cos(t.^k).*t.^(k-1)*k;
        RHS = rhs(t + r*exp(1i*tht));
end

switch opt.potential
    case 1
        disp('double-well')
        F = @(u) (u.^2-1).^2/4/epss^2;
        f = @(u) (u.^3 - u)/epss^2;
    case 2
        tht0 = 5.3;
        F = @(u) (1+u).*log(1+u) + (1-u).*log(1-u) - tht0/2*u.^2;
        f = @(u) log((1+u)./(1-u)) - tht0*u;
        fprintf('Flory–Huggins Potential with \theta_0: %f\n', tht0)
        % A Positivity-Preserving, Energy Stable BDF2 Scheme with Variable 
        % Steps for the Cahn–Hilliard Equation with Logarithmic Potential
    case 3
        tht0 = 3.;
        F = @(u) u.*log(u) - (1-u).*log(1-u) + tht0*(u-u.^2);
        f = @(u) log(u.*(1-u)) + 2 + tht0*(1-2*u);
        fprintf('Flory–Huggins 2 Potential with \theta_0: %f\n', tht0)
        % Stabilized Energy Factorization Approach for Allen–Cahn Equation 
        % with Logarithmic Flory–Huggins Potential
end

uu = u(t); u0 = u(0);
vh = zeros(q, Nt+1);

switch opt.ode
    case 1
        disp('linear stability test')
        vh(:,1) = (eye(q)-rl*B0)\ones(q,1)*u0;
        if opt.startup == 0; vh(:,1) = u(r*exp(1i*tht)); end
        for n=1:Nt
            vh(:,n+1) = (A + rl*Ba)*vh(:,n);
        end
    case 2
        disp('Allen-Cahn ODE')
        vh(:,1) = iterator(u0, f, epss, r*B0, opt.potential);
        % vh(:,1) = u(r*exp(1i*tht));
        tn = t + r*exp(1i*tht);
        for n = 1:Nt
            vh(:,n+1) = A*vh(:,n) + r*Ba*( kappa*vh(:,n) - ...
                exp(kappa*tn(:,n)).*f(exp(-kappa*tn(:,n)).*vh(:,n)));
        end
        vh = vh.*exp(-kappa*tn);
    case {3,5}
        disp('right-hand side')
        vh(:,1) = u0*ones(q,1) + r*B0*rhs(r*exp(1i*tht));
        if opt.startup == 0; vh(:,1) =  u(r*exp(1i*tht)); end
        for n = 1:Nt
            vh(:,n+1) = A*vh(:,n) + r*Ba*RHS(:,n);
        end
end

uh  = mean(vh);

%% 

uhat = zeros(size(vh));
for j=0:Nt
    uhat(:,j+1) = fft(vh(:,j+1));
end

%% numerical solution & show
if norm(imag(mean(vh)), inf) > 1.e-7; warning('numerical solution is not real'); end
abse = abs(uh - uu);
rele = abs((uh-uu)./uu);

[el2, eh1, einf] = deal(abse);

% figure('Name','check numerical solution'); clf
figure(1);
if max(abse) > 1.e-15
    subplot(1,3,1)
    plot(t, real(uh), 'r.-');  hold on
    plot(t, uu, 'g');    hold off
    title('exact and numerical solutions')
    % title(['\kappa=', num2str(kappa)])

    subplot(1,3,2)
    plot(t, abse, 'r.');
    title('absorlute error')

    subplot(1,3,3)
    plot(t,rele, 'r.')
    title('relative error')
end
end