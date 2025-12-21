load('dataset_topologies.dat','-mat');

i = 1; k = 1;        % lambda index, topology index
s = topologies_data{i,k};
G_base = s.Graph;
gw = s.Gateway;

N = numnodes(G_base);
lambda_val = s.Lambda;
psi = lambda_val / N; % Psi = Lambda (Densidad) (se puede optimizar)

k_max = 100;
n = 22;

candidates = 1:N;
candidates(candidates==gw) = [];
sources_n = candidates(randperm(numel(candidates), n));

% --- SP (hop-count) ---
paths_SP = cell(1,n);
for f=1:n
    paths_SP{f} = shortestpath(G_base, sources_n(f), gw, 'Method','unweighted');
end

% --- MO (mismo MO que en tu routingoverlaps.m corregido) ---
current_set = paths_SP;
best_paths = current_set;
min_Omega = count_overlaps(current_set);

for iter = 1:k_max
    W = build_weight_matrix(G_base, current_set, psi);
    G_w = graph(W);

    new_set = cell(1,n);
    for f = 1:n
        src = current_set{f}(1);
        new_set{f} = shortestpath(G_w, src, gw, 'Method', 'positive');
    end

    current_Omega = count_overlaps(new_set);
    if current_Omega < min_Omega
        min_Omega = current_Omega;
        best_paths = new_set;
        if min_Omega == 0, break; end
    end

    current_set = new_set;
end

paths_MO = best_paths;

% --- Comparaciones ---
hopSP = cellfun(@(p) numel(p)-1, paths_SP);
hopMO = cellfun(@(p) numel(p)-1, paths_MO);

fprintf('Rutas que cambian hops: %d de %d\n', sum(hopSP ~= hopMO), n);
fprintf('Rutas que cambian el camino (aunque hops igual): %d de %d\n', sum(~cellfun(@isequal, paths_SP, paths_MO)), n);

Omega_SP = count_overlaps(paths_SP);
Omega_MO = count_overlaps(paths_MO);
fprintf('Omega SP = %d, Omega MO = %d\n', Omega_SP, Omega_MO);

% ---- funciones (copiadas tal cual de tu routingoverlaps.m corregido) ----
function omega = count_overlaps(paths)
    nodes_to_count = [];
    for kk = 1:length(paths)
        p = paths{kk};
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

function W = build_weight_matrix(G_base, paths, psi)
    A = full(adjacency(G_base));
    W = A;
    W(W ~= 0) = 1;

    n = length(paths);
    internal_nodes = cell(1, n);
    for ii = 1:n
        p = paths{ii};
        if numel(p) > 2
            internal_nodes{ii} = p(2:end-1);
        else
            internal_nodes{ii} = [];
        end
    end

    for ii = 1:(n-1)
        for jj = (ii+1):n
            common = intersect(internal_nodes{ii}, internal_nodes{jj});
            delta_ij = numel(common);
            if delta_ij == 0
                continue;
            end

            nodes_ij = union(internal_nodes{ii}, internal_nodes{jj});
            if numel(nodes_ij) < 2
                continue;
            end

            w_new = 1 + delta_ij * psi;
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
