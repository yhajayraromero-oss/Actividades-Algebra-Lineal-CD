
obs = readmatrix('breast-cancer_num.csv');
grp = readcell('breast-cancer_grp.csv');

% --- Normalización tipo z-score sin toolbox
mu = mean(obs);
sigma = std(obs);
obs = (obs - mu) ./ sigma;
[U,S,V] = svd(obs,'econ');

%Paso 1: Descomposición SVD (equivalente a PCA)

figure;
hold on;
grid on;

% Paso 2: Proyección de los pacientes en los 3 primeros componentes principales
for i=1:size(obs,1)
    x = V(:,1)' * obs(i,:)';  
    y = V(:,2)' * obs(i,:)';  
    %z = V(:,3)' * obs(i,:)'; 

    % Paso 3: Graficar según el grupo
    if strcmp(grp{i},'Maligno')
        hMaligno = plot(x,y,'rx','LineWidth',2,'MarkerSize',10); % Paciente con cáncer → rojo
    else
        hBenigno = plot(x,y,'bo','LineWidth',2,'MarkerSize',10); % Paciente control → azul
    end
end

xlabel('PC1');
ylabel('PC2');
%zlabel('PC3');
title('Visualização do câncer de mama ');
legend([hMaligno hBenigno], {'Maligno','Benigno'});

figure
subplot(1,2,1)
semilogy(diag(S), 'k-o', 'LineWidth', 1.5, 'MarkerFaceColor', 'k')
xlabel('Componentes Principales');
ylabel('Valor Singular (\sigma)');
grid on; axis tight;
set(gca, 'FontSize', 12)

subplot(1,2,2)
plot(cumsum(diag(S)) / sum(diag(S)), 'k-o', 'LineWidth', 1.5, 'MarkerFaceColor', 'k')
xlabel('Número de Componentes');
ylabel('Proporción de Varianza Acumulada');
grid on; axis tight;
ylim([0 1.05]); 
set(gca, 'FontSize', 12)
set(gcf, 'Position', [100 300 900 350])
































