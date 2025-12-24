clc; clear; close all;
A=imread('colibri.jpg');
X=double(rgb2gray(A)); % Convert RBG->gray, 256 bit->double.
nx = size(X,1); ny = size(X,2);

% Take the SVD
[U,S,V] = svd(X,'econ');
sigma = diag(S);
figure, subplot(2,2,1)
imagesc(X), axis off, colormap gray
title('Imagen Original');
plotind = 2;

% Approximate matrix with truncated SVD for various ranks r
for r=[5 20 100] % Truncation value
Xapprox = U(:,1:r)*S(1:r,1:r)*V(:,1:r)'; % Approx. image
subplot(2,2,plotind), plotind = plotind + 1;
imagesc(Xapprox), axis off,  colormap gray
error = norm(X - Xapprox, 'fro');
title(['r=',num2str(r,'%d'),', ',num2str(100*r*(nx+ny)/(nx*ny),'%2.2f'),'% storage']);
fprintf('   r = %3d | Error = %.4f\n', r, error);
end
set(gcf,'Position',[50 100 550 500])

 

r_valores = 1:length(sigma); 
Error_Frobenius = zeros(size(r_valores)); 

% Calcular el error para cada rango 'r'
for r = r_valores
    Error_Frobenius(r) = sqrt(sum(sigma(r+1:end).^2));
end
figure, subplot(1,3,1)
semilogy(diag(S),'o','LineWidth',1.2), grid on
xlabel('r')
ylabel('Valor singular, (\sigma_r)')
xlim([-50 800])
subplot(1,3,2)
plot(cumsum(diag(S))/sum(diag(S)),'o','LineWidth',1.2), grid on
xlabel('r')
ylabel('Energia Cumulativa')
xlim([-50 800]); ylim([0 1.1])
subplot(1, 3, 3)
plot(r_valores, Error_Frobenius, '-*', 'LineWidth',1.2), grid on
xlabel('r')
ylabel('Erro de reconstrução ||A - A_r||_F')
xlim([-50 800])
set(gcf,'Position',[600 150 650 440])



