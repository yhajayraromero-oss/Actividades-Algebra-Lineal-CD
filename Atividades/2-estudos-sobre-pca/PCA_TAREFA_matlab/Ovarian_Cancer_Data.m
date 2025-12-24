obs = readmatrix("ovariancancer_obs.csv");
grp = readcell("ovariancancer_grp.csv");
[U,S,V] = svd(obs,'econ');

%Paso 1: Descomposición SVD (equivalente a PCA)

figure;
hold on;
grid on;

% Paso 2: Proyección de los pacientes en los 3 primeros componentes principales
for i=1:size(obs,1)
    x = V(:,1)' * obs(i,:)';  
    y = V(:,2)' * obs(i,:)';  
    z = V(:,3)' * obs(i,:)'; 

    % Paso 3: Graficar según el grupo
    if strcmp(grp{i},'Cancer')
        hCancer = plot3(x,y,z,'rx','LineWidth',2,'MarkerSize',10); % Paciente con cáncer → rojo
    else
        hNormal = plot3(x,y,z,'bo','LineWidth',2,'MarkerSize',10); % Paciente control → azul
    end
end

xlabel('PC1');
ylabel('PC2');
zlabel('PC3');
title('Projeção 3D - Ovarian Cancer Dataset');
legend([hCancer hNormal], {'Cancer','Normal'});
view(75,25);

% subplot(1,2,1), semilogy(diag(S),'k-o') 
% subplot(1,2,2), plot(cumsum(diag(S))/sum(diag(S)),'k-o') 

figure
subplot(1,2,1)
semilogy(diag(S).^2, 'k-o', 'LineWidth', 1.5, 'MarkerFaceColor', 'k')
xlabel('Componentes Principales');
ylabel('Valor Singular (\sigma)');
grid on; axis tight;
set(gca, 'FontSize', 12)

subplot(1,2,2)
plot(cumsum(diag(S)) / sum(diag(S)), 'k-o', 'LineWidth', 1.5, 'MarkerFaceColor', 'k')
xlabel('Número de Componentes');
ylabel('Proporción de Varianza Acumulada');
grid on; axis tight;
ylim([0.4 1.03]); 
set(gca, 'FontSize', 12)
set(gcf, 'Position', [100 300 900 350])
