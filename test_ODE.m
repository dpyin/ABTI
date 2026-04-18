
close all; clear; clc

alp = 1;
Nt = 2.^(7:10);
Q = 2:4;

N  = length(Nt);

Etable = zeros(N,7,6);
Etable(:,1,:)=repmat(Nt',[1,1,6]); % error table

tic
for q = 1:length(Q)
    for n = 1:N
        [el2, eh1, einf] = ABTI_ODE(alp, Q(q), Nt(n));
        Etable(n,2*q,1) = eh1(2);
        Etable(n,2*q,2) = eh1(end);
        Etable(n,2*q,3) = el2(2);
        Etable(n,2*q,4) = el2(end);
        Etable(n,2*q,5) = einf(2);
        Etable(n,2*q,6) = einf(end);
    end
end
toc

%% show table 
for i = 1:6
    for q = 1:length(Q)
        for n = 2:N
            Etable(n,2*q+1,i) = - log(Etable(n,2*q,i)/Etable(n-1,2*q,i))...
                                 /log(Etable(n,  1,i)/Etable(n-1,  1,i));
        end
        if i == 1
        fprintf( '[iCo: %2.3f/%2.3f]', Q(q), Q(q));
        end
    end
end
fprintf('\n')

clc

fprintf('\n ================= Inf-norm ============================== \n');
% for n=1:N
%     fprintf('%5d  &  %1.3e & %1.3f &  %1.3e & %1.3f &  %1.3e & %1.3f &  %1.3e & %1.3f \\\\ \n',...
%         Etable(n,:,5));
% end
fprintf( '\n -------------------------------------------------------- \n');
for n=1:N
    fprintf('%5d  &  %1.3e & %1.3f &  %1.3e & %1.3f &  %1.3e & %1.3f \\\\ \n',...
        Etable(n,:,6));
end
