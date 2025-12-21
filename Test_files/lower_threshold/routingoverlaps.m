% routingoverlaps.m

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

base_cost = 0.01; % costo base reducido (AGREGADO creativo, NO paper)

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
        
        for n = 1:limit_n
            sources_n = candidates(randperm(numel(candidates), n));
            
            paths_SP = cell(1, n);
            paths_MO = cell(1, n);
            
            % SP 
            for f = 1:n
                source_node = sources_n(f);
                [p_sp, ~] = shortestpath(G_base, source_node, gw, 'Method', 'unweighted');
                paths_SP{f} = p_sp;
            end
            
            [ov, hp] = calculate_metrics(paths_SP(1:n));
            sum_ov_SP(n) = sum_ov_SP(n) + ov;
            sum_hp_SP(n) = sum_hp_SP(n) + hp; % estoy contando el gateway? de n a gateway y despues de otro n al mismo gateway cuenta gateway dos veces?
            
            % MO
            current_set = paths_SP(1:n);   % Φ^0
            best_paths = current_set;
            min_Omega = count_overlaps(current_set);
            
            for iter = 1:k_max
                W = build_weight_matrix(G_base, current_set, density_Psi, base_cost); 
                G_w = graph(W);
                
                new_set = cell(1, n);
                for f = 1:n
                    src = current_set{f}(1);
                    [new_p, ~] = shortestpath(G_w, src, gw, 'Method', 'positive');
                    new_set{f} = new_p;
                end
                
                current_Omega = count_overlaps(new_set);
                if current_Omega < min_Omega
                    min_Omega = current_Omega;
                    best_paths = new_set;
                    if min_Omega == 0, break; end
                end
                
                current_set = new_set; % Φ^(k) -> Φ^(k+1)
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

function W = build_weight_matrix(G_base, paths, psi, base_cost)
    A = full(adjacency(G_base));
    W = A;
    W(W ~= 0) = base_cost;
    
    n = length(paths);
    internal_nodes = cell(1, n);
    for i = 1:n
        p = paths{i};
        if numel(p) > 2
            internal_nodes{i} = p(2:end-1);
        else
            internal_nodes{i} = [];
        end
    end
    
    for i = 1:(n-1)
        for j = (i+1):n
            common = intersect(internal_nodes{i}, internal_nodes{j});
            delta_ij = numel(common);
            if delta_ij == 0
                continue;
            end
            
            nodes_ij = union(internal_nodes{i}, internal_nodes{j});
            if numel(nodes_ij) < 2
                continue;
            end
            
            w_new = base_cost + delta_ij * psi; 
            subA = A(nodes_ij, nodes_ij);
            [r, c] = find(subA);
            if isempty(r)
                continue;
            end
            
            u = nodes_ij(r);
            v = nodes_ij(c);
            for e = 1:length(u)
                if W(u(e), v(e)) ~= 0
                    if W(u(e), v(e)) < w_new
                        W(u(e), v(e)) = w_new;
                    end
                end
            end
        end
    end
end
