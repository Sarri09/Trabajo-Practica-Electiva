clear; clc;

if isfile('dataset_topologies.dat')
    load('dataset_topologies.dat', '-mat');
else
    error('Falta dataset_topologies.dat');
end

k_max = 100;
max_flows_sim = 22;

res_overlaps_SP = zeros(length(lambdas), max_flows_sim);
res_overlaps_MO = zeros(length(lambdas), max_flows_sim);
res_hops_SP     = zeros(length(lambdas), max_flows_sim);
res_hops_MO     = zeros(length(lambdas), max_flows_sim);

for i = 1:length(lambdas)
    lambda_val = lambdas(i);
    density_Psi = lambda_val / N; % Psi = Lambda (Densidad) (se puede optimizar)
    
    fprintf('Procesando Lambda=%d (Psi=%.4f)...\n', lambda_val, density_Psi);
    
    sum_ov_SP = zeros(1, max_flows_sim); sum_ov_MO = zeros(1, max_flows_sim);
    sum_hp_SP = zeros(1, max_flows_sim); sum_hp_MO = zeros(1, max_flows_sim);
    
    for k = 1:K
        s = topologies_data{i, k};
        G_base = s.Graph;
        gw = s.Gateway;
        
        candidates = 1:N;
        candidates(candidates == gw) = []; 
        
        limit_n = min(max_flows_sim, numel(candidates));
        perm_sources = candidates(randperm(numel(candidates)));
        
        paths_SP = cell(1, limit_n);
        paths_MO = cell(1, limit_n);
        
        for n = 1:limit_n
            source_node = perm_sources(n);
            
            % SP 
            [p_sp, ~] = shortestpath(G_base, source_node, gw, 'Method', 'positive');
            paths_SP{n} = p_sp;
            
            [ov, hp] = calculate_metrics(paths_SP(1:n));
            sum_ov_SP(n) = sum_ov_SP(n) + ov;
            sum_hp_SP(n) = sum_hp_SP(n) + hp; % estoy contando el gateway? de n a gateway y des pues de otro n al mismo gateway cuenta gateway dos veces?
            
            % MO
            current_MO_set = paths_MO(1:n);
            [p_init, ~] = shortestpath(G_base, source_node, gw, 'Method', 'positive');
            current_MO_set{n} = p_init;
            
            min_Omega = inf;
            best_paths = current_MO_set;
            
            A_w = spones(adjacency(G_base, 'weighted'));
            
            for iter = 1:k_max
                current_Omega = count_overlaps(current_MO_set);
                if current_Omega < min_Omega
                    min_Omega = current_Omega;
                    best_paths = current_MO_set;
                    if min_Omega == 0, break; end
                end
                
                node_usage = zeros(1, N);
                for p_idx = 1:n
                    p_curr = current_MO_set{p_idx};
                    if numel(p_curr) > 2
                        mid_nodes = p_curr(2:end-1);
                        node_usage(mid_nodes) = node_usage(mid_nodes) + 1;
                    end
                end
                
                [u_idx, v_idx] = find(triu(A_w > 0));
                for e = 1:length(u_idx)
                    u = u_idx(e); v = v_idx(e);
                    
                    ov_u = max(0, node_usage(u) - 1);
                    ov_v = max(0, node_usage(v) - 1);
                    
                    new_W = 1 + (ov_u + ov_v) * density_Psi;
                    A_w(u, v) = new_W; A_w(v, u) = new_W;
                end
                
                G_w = graph(A_w);
                for f = 1:n
                    src = current_MO_set{f}(1);
                    [new_p, ~] = shortestpath(G_w, src, gw, 'Method', 'positive');
                    current_MO_set{f} = new_p;
                end %% estar seguro de que actualiza la ruta al calcular el peso para cada iteracion, verificar que genera nuevas rutas
            end
            paths_MO(1:n) = best_paths;
            
            [ov, hp] = calculate_metrics(paths_MO(1:n));
            sum_ov_MO(n) = sum_ov_MO(n) + ov;
            sum_hp_MO(n) = sum_hp_MO(n) + hp;
        end
        if mod(k, 25) == 0, fprintf('.'); end
    end
    fprintf('\n');
    
    res_overlaps_SP(i,:) = sum_ov_SP / K;
    res_overlaps_MO(i,:) = sum_ov_MO / K;
    res_hops_SP(i,:)     = sum_hp_SP / K;
    res_hops_MO(i,:)     = sum_hp_MO / K;
end

save('simulation_results.mat', 'res_overlaps_SP', 'res_overlaps_MO', 'res_hops_SP', 'res_hops_MO', 'lambdas', 'max_flows_sim', 'N');
fprintf('Calculo completado. Resultados guardados.\n');


function [omega, avg_hops] = calculate_metrics(paths)
    hops_tot = 0;
    for k=1:length(paths)
        hops_tot = hops_tot + (length(paths{k}) - 1);
    end
    avg_hops = hops_tot / length(paths);
    omega = count_overlaps(paths);
end

function omega = count_overlaps(paths)
    nodes_to_count = [];
    for k = 1:length(paths)
        p = paths{k};
        if numel(p) > 2
            nodes_to_count = [nodes_to_count, p(2:end-1)];
        end
    end
    
    if isempty(nodes_to_count)
        omega = 0;
        return;
    end
    
    max_id = max(nodes_to_count);
    counts = histcounts(nodes_to_count, 1:(max_id+1));
    valid = counts(counts > 1);
    omega = sum(valid .* (valid - 1) / 2);
end