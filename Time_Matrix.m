
function [out1, out2, out3, out4] = Time_Matrix(alp, q)

tht = 2*pi*linspace(0, 1, q+1); tht = tht(2:end);
A  = ones(q,q)/q;
nu = 1:q;
Salpha = (alp + exp(1i*tht')).^nu./nu; 
S0     = (      exp(1i*tht')).^nu./nu;
F      = exp(1i*(1-nu')*tht)/q; % Fourier matrix 

if nargout == 4
    [out1, out2, out3, out4] = deal(A, Salpha, F, S0);
elseif nargout == 3
    [out1, out2, out3      ] = deal(A, Salpha, F);
end