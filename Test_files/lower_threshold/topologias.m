% topologias.m

clear; clc;

N = 66;                 
K = 100;                
lambdas = [4, 8, 12];                 

topologies_data = cell(length(lambdas), K);
rng(123); 

for i = 1:length(lambdas)
    lambda = lambdas(i);
    density = lambda / N; 
    
    for k = 1:K
        A = sprand(N, N, density);
        A = spones(A);      
        A = triu(A, 1); 
        A = A + A'; 
        
        G = graph(A);
        
        bins = conncomp(G);
        while max(bins) > 1
            comp_ids = unique(bins);
            main_comp_nodes = find(bins == comp_ids(1));
            
            for c = 2:length(comp_ids)
                disconnected_nodes = find(bins == comp_ids(c));
                
                u = main_comp_nodes(randi(numel(main_comp_nodes)));
                v = disconnected_nodes(randi(numel(disconnected_nodes)));
                
                G = addedge(G, u, v, 1);
            end
            bins = conncomp(G);
        end
        
        % Betweenness Centrality
        bc = centrality(G, 'betweenness');
        [~, gateway_idx] = max(bc);
        
        s.Graph = G;
        s.Gateway = gateway_idx;
        s.Lambda = lambda;
        
        topologies_data{i, k} = s;
    end
    fprintf('  Set Lambda=%d Listo.\n', lambda);
end

save('dataset_topologies.dat', 'topologies_data', 'N', 'K', 'lambdas', '-mat');
fprintf('Archivo dataset_topologies.dat generado.\n');
