

close all
clc

a = 1;

for k = 0:2
    z = -exp(-1)/2^k;
    % [f,z] = meshgrid(linspace(0,             2*pi,       1000), ...
    %                  linspace(-exp(-1)- eps, -exp(-1)*0, 1000));
    phi = linspace(0, 2*pi, 10000);
    t = exp(1i*phi);

    P = (1+t)./(exp(-z*t) - t) - 1*exp(- z*t/a);

    figure(1)
    plot(phi, real(P), 'LineWidth', 1.5); hold on
    xlim([0, 2*pi])
    xlabel('$0 \le \varphi \le 2 \pi$',Interpreter='latex',fontsize = 15, fontweight = 'bold')
    ylabel('$\mathtt{Re}(\tilde{\mathcal{P}}(\varphi; \zeta))$', Interpreter='latex', fontsize = 15, fontweight = 'bold')

    figure(2)
    plot(phi, imag(P), 'LineWidth', 1.5); hold on
    xlim([0, 2*pi])
    xlabel('$0 \le \varphi \le 2 \pi$',Interpreter='latex',fontsize = 15, fontweight = 'bold')
    ylabel('$\mathtt{Im}(\tilde{\mathcal{P}}(\varphi; \zeta))$', Interpreter='latex', fontsize = 15, fontweight = 'bold')

    figure(3)
    semilogy(phi, abs(P), 'LineWidth', 1.5); hold on
    xlim([0, 2*pi])
    xlabel('$0 \le \varphi \le 2 \pi$',Interpreter='latex',fontsize = 15, fontweight = 'bold')
    ylabel('$\log(|\tilde{\mathcal{P}}(\varphi; \zeta) |)$', Interpreter='latex', fontsize = 15, fontweight = 'bold')

end

%%

figure(1)
legend('$\zeta = - \frac{1}{e}$', ...
    '$\zeta = - \frac{1}{2e}$', ...
    '$\zeta = - \frac{1}{4e}$', 'Interpreter', 'latex', ...
    Location='north', fontsize = 20, fontweight = 'bold')

figure(2)
legend('$\zeta = - \frac{1}{e}$', ...
    '$\zeta = - \frac{1}{2e}$', ...
    '$\zeta = - \frac{1}{4e}$', 'Interpreter', 'latex', ...
    Location='north', fontsize = 20, fontweight = 'bold')

figure(3)
legend('$\zeta = - \frac{1}{e}$', ...
    '$\zeta = - \frac{1}{2e}$', ...
    '$\zeta = - \frac{1}{4e}$', 'Interpreter', 'latex', ...
    Location='north', fontsize = 20, fontweight = 'bold')
