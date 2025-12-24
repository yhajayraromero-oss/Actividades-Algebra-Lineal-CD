clc; clear; close all;
ruta = 'COLIBRIES'; 
archivos = dir(fullfile(ruta, '*.jpg')); 
k = length(archivos);
ks = [5 20 100]; 

all_sigmas = []; 
errores_dataset = zeros(k, length(ks));
izq = []; 
der = []; 
tam_mosaico = 300;

fprintf('Iniciando procesamiento de %d imágenes...\n', k);

for i = 1:k
    A = imread(fullfile(ruta, archivos(i).name));
    if size(A, 3) == 3, X = double(rgb2gray(A)); else, X = double(A); end
    [nx, ny] = size(X);

    % SVD
    [U, S, V] = svd(X, 'econ');
    sigma = diag(S);
    all_sigmas(1:length(sigma), i) = sigma;
    
    figure('Name', ['Imagen ', num2str(i)], 'NumberTitle', 'off');
    subplot(2, 2, 1); imshow(uint8(X)); title('Original');
    
    plot_pos = [2 3 4];
    for j = 1:length(ks)
        r = ks(j);
        if r > length(sigma), r = length(sigma); end
        Xapprox = U(:,1:r) * S(1:r,1:r) * V(:,1:r)';
        errores_dataset(i, j) = norm(X - Xapprox, 'fro');
        
        subplot(2, 2, plot_pos(j));
        imshow(uint8(Xapprox));
        title(['r=',num2str(r),', ',num2str(100*r*(nx+ny)/(nx*ny),'%2.2f'),'% storage']);
    end
    
    X_res = imresize(X, [tam_mosaico, tam_mosaico]);
    [Ur, Sr, Vr] = svd(X_res, 'econ');
    fila_mosaico = [uint8(X_res)];
    for j = 1:length(ks)
        r = ks(j);
        Xa = Ur(:,1:r) * Sr(1:r,1:r) * Vr(:,1:r)';
        fila_mosaico = [fila_mosaico, uint8(Xa)];
    end
    fila_mosaico = [fila_mosaico, 255 * ones(tam_mosaico, 100, 'uint8')];
    
    if i <= 13
        izq = [izq; fila_mosaico];
    else
        der = [der; fila_mosaico];
    end

    drawnow; 
    if i < k, close(gcf); end
end

if size(der, 1) < size(izq, 1)
    blanco = 255 * ones(tam_mosaico, size(fila_mosaico, 2), 'uint8');
    der = [der; blanco];
end

% CÁLCULO DE PROMEDIOS
sigma_r = mean(all_sigmas, 2, 'omitnan'); 
energy = cumsum(sigma_r) / sum(sigma_r);
error_frob = zeros(length(sigma_r), 1);
for r = 1:length(sigma_r)
    error_frob(r) = sqrt(sum(sigma_r(r+1:end).^2));
end

% MOSTRAR  Gráficas
figure('Name', 'Mosaico Final del Dataset (13x12)', 'Units', 'normalized', 'Position', [0 0 1 1]);
imshow([izq, der]);
title('Muestra: Original | r=5 | r=20 | r=100');

% LAS GRÁFICAS DE PROMEDIO
figure('Name', 'Muestra', 'Position', [100, 100, 1200, 400]);
subplot(1, 3, 1); semilogy(sigma_r, 'o', 'LineWidth', 1.5); grid on;
xlabel('r'); ylabel('Valor singular, (\sigma_r)');
subplot(1, 3, 2); plot(energy, 'o', 'LineWidth', 1.5); grid on;
xlabel('r'); ylabel('Energia Cumulativa');
ylim([0 1.1]);
subplot(1, 3, 3); plot(error_frob, '*', 'LineWidth', 1.5); grid on;
xlabel('r'); ylabel('Erro ||A-A_r||_F');

errors_final = mean(errores_dataset, 1);
fprintf('\n--- RESUMEN FINAL DEL DATASET (Promedios) ---\n');
for j = 1:length(ks)
    fprintf('r = %3d | Error Promedio = %.2f\n', ks(j), errors_final(j));
end