% RoAS (Region of Absolute Stability)
% 1. 原始的矩阵
% 2. 等价的矩阵
% 3. 特征多项式
alp = 1; % setting parameter: \alpha; 
[x,y]=meshgrid(linspace(-1, 1) , linspace( -1, 1));

close all
for q = 3:16
    compare_fig(alp, q, q+0, x, y);
end

save_fig = 0;
if save_fig == 1
    print(fig1, strcat('stability_area_fig1'), '-depsc2');
    print(fig2, strcat('stability_area_fig2'), '-depsc2');
    print(fig3, strcat('stability_area_fig3'), '-depsc2');
    close all
end

function [sf, fs, rad, sf0] = compare_fig(alp, q, s, x, y)
[A, Sa, F] = Time_Matrix(alp, q);

SF = Sa*F;
FS = F*Sa;

z = x + 1i*y;
[sf, fs, rad, sf0] = deal(zeros(size(z)));
e12 = zeros(size(FS)); e12(1,1)=1;

% function: \gamma_{n}(z);
GM=@(n,z) z.^n./factorial(n); 

for i=1:length(z)
    for j=1:length(z)
        sf(i,j) = max(abs(eig(z(i,j)*SF/alp + A)));
        fs(i,j) = max(abs(eig(z(i,j)*FS/alp + e12)));

        J1 =   q:-1:0; % polyval 从高次系数到低次系数
        J2 = q-1:-1:0;
        p1 = (-1).^J1.*GM(q  -J1, (J1+1)*z(i,j));
        p2 = (-1).^J2.*GM(q-1-J2, (J2+1)*z(i,j));
        p = p1 + [0,p2];

        p(end) = p(end) - GM(q,-z(i,j)/alp); % eigen polynomial
        rad(i,j) = norm(roots(p), 'inf');
    end
end

subplot(1,3,1);
contour(x,y,sf, [1 1], 'b'); hold on
contour(x,y, abs(z),[exp(-1), exp(-1)],'r')
title('the original matrix')
grid on
axis equal
drawnow

subplot(1,3,2)
contour(x,y, fs, [1,1], 'b'); hold on
contour(x,y, abs(z),[exp(-1), exp(-1)],'r')
title('the equivalent matrix')
grid on
axis equal
drawnow

subplot(1,3,3)
contour(x,y, rad, [1,1], 'b'); hold on
contour(x,y, abs(z),[exp(-1), exp(-1)],'r')
title('characteristic polynomial')
grid on
axis equal
drawnow

end
