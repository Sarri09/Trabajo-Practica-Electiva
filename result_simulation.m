% result_simulation.m
% Generacion de Graficos Fig 2 y Fig 3

clear; clc; close all;

if isfile('simulation_results.mat')
    load('simulation_results.mat');
    fprintf('Graficando resultados para N=%d...\n', N);
else
    error('Falta simulation_results.mat');
end

x_flows = 1:max_flows_sim;

% Estilos Visuales (Aprox Paper)
colors = {'b', 'r', 'k'};           
markers_SP = {'s-', 'o-', '^-'};    
markers_MO = {'s--', 'o--', '^--'}; 

% --- FIGURA 2: OVERLAPS ---
figure('Name', 'Fig 2: Overlaps', 'Color', 'w');
hold on; grid on;
for i = 1:length(lambdas)
    plot(x_flows, res_overlaps_SP(i, :), markers_SP{i}, 'Color', colors{i}, 'LineWidth', 1.5, ...
        'DisplayName', sprintf('\\lambda=%d, SP', lambdas(i)));
    plot(x_flows, res_overlaps_MO(i, :), markers_MO{i}, 'Color', colors{i}, 'LineWidth', 1.5, ...
        'DisplayName', sprintf('\\lambda=%d, MO', lambdas(i)));
end
xlabel('# of flows (n)');
ylabel('# of overlaps (\Omega)');
xlim([2 max_flows_sim]);
title('Average number of overlaps');
legend('Location', 'NorthWest');

% --- FIGURA 3: ROUTES LENGTH ---
figure('Name', 'Fig 3: Route Length', 'Color', 'w');
hold on; grid on;
for i = 1:length(lambdas)
    plot(x_flows, res_hops_SP(i, :), markers_SP{i}, 'Color', colors{i}, 'LineWidth', 1.5, ...
        'DisplayName', sprintf('\\lambda=%d, SP', lambdas(i)));
    plot(x_flows, res_hops_MO(i, :), markers_MO{i}, 'Color', colors{i}, 'LineWidth', 1.5, ...
        'DisplayName', sprintf('\\lambda=%d, MO', lambdas(i)));
end
xlabel('# of flows (n)');
ylabel('# of hops');
xlim([2 max_flows_sim]);
title('Average length of routes');
legend('Location', 'Best');

disp('Graficos generados.');