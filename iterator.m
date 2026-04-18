
function uh0 = iterator(u0, f, e, rB0, opt, tol)

if nargin < 6; tol = 1.e-15; end
% tol = 1.e-12;
% opt = 1;

q = length(rB0);
switch opt
    case 1
        % uu = u(r*exp(1i*tht));
        % u0 = u(0);
        Fun = @(u) rB0*f(u) + u - u0*ones(q,1);
        Jac = @(u) rB0*diag((3*u.^2-1)/e^2) + eye(q);
    case 99
        uu = (1:q)';
        b = Ba*(uu.^3 - uu);
        Fun = @(u)     Ba*(  u.^3 - u) - b;
        Jac = @(u) Ba*diag(3*u.^2 - 1);
end

% FF = (Fun(uu))

%% 
s = 1;
v0 = u0*zeros(q,1);
it = 0;
V = [];
V = [V, v0];

while norm(s, "inf") > tol && it < 50
    s = Jac(v0)\Fun(v0);
    % s = gmres(Jac(v0), Fun(v0));
    v1 = v0 - s;
    v0 = v1;
    it = 1 + it;
    V = [V, v0];
    fprintf('iteration %d, residual %d \n', it, norm(s, "inf"))
end

uh0 = v0;

if norm(Fun(uh0), 'inf') > 1.e-7; error('wrong!');  end 


% figure(2)
% plot(abs(v0 - uu))

% for i=1:q
%     plot(abs(V(i,:)), '.-'); hold on
% end
% x = fsolve(f,x0)

