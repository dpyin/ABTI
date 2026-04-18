
close all
alp = 1;

for q = 4 
    J1=0:q;
    J2=0:q-1;

    f1    = (J1+1).^(q  -J1)./factorial(q - J1);
    f1(1) = f1(1) - (-1/alp).^q/factorial(q);
    
    f2 = (J2+1).^(q-1-J2)./factorial(q-1-J2);

    for tht = linspace( -pi, pi, 2^5)
        p = f1 -exp(-1i*tht)*[0,f2];
        zt = roots(p);
        z  = - exp(1i*tht)*zt;

        if -pi/2 < tht && tht < pi/2
            subplot(1,2,1)
            scatter(real(zt), imag(zt), 'b.'); hold on
            axis equal
            grid on

            subplot(1,2,2)
            scatter(real(z), imag(z), 'b.'); hold on
            axis equal
            grid on

        else
            subplot(1,2,1)
            scatter(real(zt), imag(zt), 'r.'); hold on
            axis equal
            grid on

            subplot(1,2,2)
            scatter(real(z), imag(z), 'r.'); hold on
            axis equal
            grid on

        end
    end
end


