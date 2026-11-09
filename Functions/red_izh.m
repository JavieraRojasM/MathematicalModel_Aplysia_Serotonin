function R = red_izh(p)
% Usage:
%   R = red_izh(p);
% Conventions:
%   - The catalog always contains the same characterized neurons.
%   - p.seed_permutacion changes the position of each catalog entry.
%   - The same seed_permutacion must be maintained during G1-G4.
%   - Can use the original rhombus or experimental x-y positions.
%   - W(post,pre) represents the connection pre -> post.
%   - W > 0 is excitatory and W < 0 is inhibitory.
%   - p.seed_catalogo sets type, heterogeneity, and individual parameters.
%   - p.seed_dinamica sets initial conditions and noise.
%   - p.seed_conectividad sets the binary topology for all seeds.
%   - p.max_spikes_total stops an explosive simulation before memory runs out.

    %% ====================================================================
    %  0. PARAMETER COMPLETION & VALIDATION
    %  ====================================================================
    if nargin == 0 || isempty(p)
        p = struct();
    end
    
    % Default parameters definition
    def.seed_catalogo = 12;            def.seed_permutacion = 1;
    def.seed_conectividad = 1;         def.seed_dinamica = 12;
    def.topologia_variable = true;     def.Ne = 35;
    def.Ni = 15;                       def.usar_posiciones_experimentales = false;
    def.posiciones_experimentales = [];def.dt = 1;
    def.T = 120000;                    def.escala_tiempo = 0.002;
    def.sigma_x = 0.055;               def.umbral_peso = 0.05;
    def.J_E = 23;                      def.J_I = 12;
    def.J_topologia = 23;              def.retroceso_E = 0.025;
    def.grado_min_salida = 1;          def.grado_min_entrada = 1;
    def.tau_E = 8000;                  def.tau_I = 4000;
    def.delay_E_min = 120;             def.delay_E_distancia = 500;
    def.delay_I_min = 80;              def.delay_I_distancia = 350;
    def.cv_parametros = 0.16;          def.a_E = 0.020;
    def.b_E = 0.205;                   def.c_E = -56;
    def.d_E = 2.0;                     def.a_I = 0.080;
    def.b_I = 0.200;                   def.c_I = -65;
    def.d_I = 2.0;                     def.sd_b_E = 0.018;
    def.sd_b_I = 0.008;                def.sd_c_E = 3.5;
    def.sd_c_I = 1.5;
    def.limites_b = [0.16 0.26];       def.limites_c = [-70 -48];
    def.limites_d = [0.5 10];          def.I_base_E = 2.7;
    def.sd_I_base_E = 0.75;            def.I_base_I = 1.0;
    def.sd_I_base_I = 0.35;            def.sigma_ruido = 0.55;
    def.max_spikes_total = Inf;        def.t_estimulo = [5000 6500];
    def.neuronas_estimulo = [1 2];     def.I_estimulo = 24;

    % Backward compatibility with previous model names
    if isfield(p,'seed') && ~isfield(p,'seed_dinamica'), p.seed_dinamica = p.seed; end
    if isfield(p,'seed_identidad') && ~isfield(p,'seed_permutacion'), p.seed_permutacion = p.seed_identidad; end
    
    campos = fieldnames(def);
    for k = 1:numel(campos)
        if ~isfield(p, campos{k}) || isempty(p.(campos{k}))
            p.(campos{k}) = def.(campos{k});
        end
    end
    
    if isfield(p,'delay_E_vuelta') && ~isfield(p,'delay_E_distancia'), p.delay_E_distancia = p.delay_E_vuelta; end
    if isfield(p,'delay_I_vuelta') && ~isfield(p,'delay_I_distancia'), p.delay_I_distancia = p.delay_I_vuelta; end
    if isfield(p,'n_estimulo') && ~isfield(p,'neuronas_estimulo'), p.neuronas_estimulo = 1:p.n_estimulo; end

    % Validations
    if ~isscalar(p.Ne) || ~isscalar(p.Ni) || p.Ne < 1 || p.Ni < 1 || mod(p.Ne,1) ~= 0 || mod(p.Ni,1) ~= 0
        error('red_izh_catalogo_permutado:InvalidPopulations', 'Ne and Ni must be positive integers.');
    end
    
    N = p.Ne + p.Ni;
    if p.usar_posiciones_experimentales
        if ~isnumeric(p.posiciones_experimentales) || size(p.posiciones_experimentales,2) ~= 2 || size(p.posiciones_experimentales,1) ~= N
            error('red_izh_catalogo_permutado:InvalidPositions', 'posiciones_experimentales must be an N x 2 matrix, where N = Ne + Ni.');
        end
        if any(~isfinite(p.posiciones_experimentales(:)))
            error('red_izh_catalogo_permutado:NonFinitePositions', 'Experimental positions contain NaN or Inf.');
        end
    end
    
    if p.dt <= 0 || p.T <= 0, error('red_izh_catalogo_permutado:InvalidTime', 'dt and T must be positive.'); end
    if ~isscalar(p.max_spikes_total) || isnan(p.max_spikes_total) || p.max_spikes_total <= 0
        error('red_izh_catalogo_permutado:InvalidSpikeLimit', 'max_spikes_total must be a positive scalar or Inf.');
    end
    if p.sigma_x <= 0, error('red_izh_catalogo_permutado:InvalidSigma', 'sigma_x must be positive.'); end
    if numel(p.t_estimulo) ~= 2 || p.t_estimulo(2) <= p.t_estimulo(1)
        error('red_izh_catalogo_permutado:InvalidStimulus', 't_estimulo must be [start end], with end > start.');
    end
    if any(p.neuronas_estimulo < 1) || any(p.neuronas_estimulo > N) || any(mod(p.neuronas_estimulo,1) ~= 0)
        error('red_izh_catalogo_permutado:InvalidStimulusNeurons', 'neuronas_estimulo must contain indices between 1 and N.');
    end
    
    % Inline Seed Validations
    seeds_to_check = [p.seed_catalogo, p.seed_permutacion, p.seed_conectividad, p.seed_dinamica];
    for s_idx = 1:4
        if ~isscalar(seeds_to_check(s_idx)) || ~isfinite(seeds_to_check(s_idx)) || seeds_to_check(s_idx) < 0 || mod(seeds_to_check(s_idx),1) ~= 0
            error('red_izh_catalogo_permutado:InvalidSeed', 'Seeds must be non-negative integers.');
        end
    end
    
    % Inline Limits Validations
    lims = {p.limites_b, p.limites_c, p.limites_d};
    exigir_pos = [false, false, true];
    for l_idx = 1:3
        val = lims{l_idx};
        if ~isnumeric(val) || numel(val) ~= 2 || any(~isfinite(val)) || val(2) <= val(1)
            error('red_izh_catalogo_permutado:InvalidLimits', 'Limits must be [minimum maximum], with maximum > minimum.');
        end
        if exigir_pos(l_idx) && val(1) <= 0
            error('red_izh_catalogo_permutado:InvalidLimits', 'The lower limit must be positive.');
        end
    end
    
    if ~isscalar(p.J_topologia) || p.J_topologia <= 0
        error('red_izh_catalogo_permutado:InvalidJTopology', 'J_topologia must be a positive scalar.');
    end
    if ~isscalar(p.grado_min_salida) || p.grado_min_salida < 0 || mod(p.grado_min_salida,1) ~= 0 || p.grado_min_salida > N-1
        error('red_izh_catalogo_permutado:InvalidMinOutDegree', 'grado_min_salida must be an integer between 0 and N-1.');
    end
    if ~isscalar(p.grado_min_entrada) || p.grado_min_entrada < 0 || mod(p.grado_min_entrada,1) ~= 0 || p.grado_min_entrada > N-1
        error('red_izh_catalogo_permutado:InvalidMinInDegree', 'grado_min_entrada must be an integer between 0 and N-1.');
    end

    rng(p.seed_dinamica, 'twister');

    %% ====================================================================
    %  1. POPULATIONS & GEOMETRY
    %  ====================================================================
    Ne = p.Ne;
    Ni = p.Ni;
    
    if p.usar_posiciones_experimentales
        % Rows preserve the original spatial identity 1:N
        posicionesGrilla = double(p.posiciones_experimentales);
        neuronasPorFila = [];
    else
        neuronasPorFila = [2 4 6 8 10 8 6 4 2];
        if sum(neuronasPorFila) ~= N
            error('red_izh_catalogo_permutado:IncompatibleRhombusSize', ...
                'The original rhombus contains 50 positions. For a different number of neurons, experimental positions must be used.');
        end
        
        % Inline Rhombus Construction
        nFilas = numel(neuronasPorFila);
        anchoMaximo = max(neuronasPorFila);
        posicionesGrilla = zeros(N, 2);
        contador = 0;
        for fila = 1:nFilas
            nFila = neuronasPorFila(fila);
            xFila = linspace(0.5 - (nFila-1)/(2*(anchoMaximo-1)), 0.5 + (nFila-1)/(2*(anchoMaximo-1)), nFila);
            yFila = (fila-1)/(nFilas-1);
            indices = contador + (1:nFila);
            posicionesGrilla(indices,:) = [xFila(:), repmat(yFila, nFila, 1)];
            contador = contador + nFila;
        end
    end
    
    % Fixed catalog: identities do not change between seeds.
    tipoCatalogo = repmat('E', N, 1);
    tipoCatalogo(Ne+1:N) = 'I';
    idxE_catalogo = (1:Ne)';
    idxI_catalogo = (Ne+1:N)';
    
    % The seed exclusively changes the catalog -> position assignment.
    streamPermutacion = RandStream('mt19937ar', 'Seed', p.seed_permutacion);
    catalogoEnPosicion = randperm(streamPermutacion, N)';
    posicionPorCatalogo = zeros(N, 1);
    posicionPorCatalogo(catalogoEnPosicion) = (1:N)';
    
    esI = tipoCatalogo(catalogoEnPosicion) == 'I';
    esE = ~esI;
    idxE = find(esE);
    idxI = find(esI);
    
    % Strict identity-position correspondence: neuron i -> [x_i, y_i].
    pos = posicionesGrilla;
    posE = pos(idxE,:);
    posI = pos(idxI,:);
    sitioPorNeurona = (1:N)';
    
    % Spatial order from top to bottom and left to right. Assumes image
    % convention used by the data: y increases downwards.
    [~, ordenEspacial] = sortrows([pos(:,2), pos(:,1)], [1 2]);
    rangoEspacial = zeros(N, 1);
    rangoEspacial(ordenEspacial) = 1:N;

    %% ====================================================================
    %  2. HETEROGENEOUS NEURONAL PARAMETER CATALOG
    %  ====================================================================
    % Random numbers are generated in catalog order, not spatial order.
    % Thus, each neuron preserves its parameter package.
    streamCatalogo = RandStream('mt19937ar', 'Seed', p.seed_catalogo);
    z_a = randn(streamCatalogo, N, 1);
    z_b = randn(streamCatalogo, N, 1);
    z_c = randn(streamCatalogo, N, 1);
    z_d = randn(streamCatalogo, N, 1);
    z_Ibase = randn(streamCatalogo, N, 1);
    
    esE_catalogo = tipoCatalogo == 'E';
    esI_catalogo = ~esE_catalogo;
    
    a_catalogo = zeros(N, 1); b_catalogo = zeros(N, 1);
    c_catalogo = zeros(N, 1); d_catalogo = zeros(N, 1);
    Ibase_catalogo = zeros(N, 1);
    
    a_catalogo(esE_catalogo) = p.a_E * exp(p.cv_parametros * z_a(esE_catalogo));
    a_catalogo(esI_catalogo) = p.a_I * exp(0.5 * p.cv_parametros * z_a(esI_catalogo));
    
    b_catalogo(esE_catalogo) = p.b_E + p.sd_b_E * z_b(esE_catalogo);
    b_catalogo(esI_catalogo) = p.b_I + p.sd_b_I * z_b(esI_catalogo);
    
    c_catalogo(esE_catalogo) = p.c_E + p.sd_c_E * z_c(esE_catalogo);
    c_catalogo(esI_catalogo) = p.c_I + p.sd_c_I * z_c(esI_catalogo);
    
    d_catalogo(esE_catalogo) = p.d_E * exp(p.cv_parametros * z_d(esE_catalogo));
    d_catalogo(esI_catalogo) = p.d_I * exp(0.5 * p.cv_parametros * z_d(esI_catalogo));
    
    Ibase_catalogo(esE_catalogo) = p.I_base_E + p.sd_I_base_E * z_Ibase(esE_catalogo);
    Ibase_catalogo(esI_catalogo) = p.I_base_I + p.sd_I_base_I * z_Ibase(esI_catalogo);
    
    b_catalogo = min(p.limites_b(2), max(p.limites_b(1), b_catalogo));
    c_catalogo = min(p.limites_c(2), max(p.limites_c(1), c_catalogo));
    d_catalogo = min(p.limites_d(2), max(p.limites_d(1), d_catalogo));
    
    % Assign complete catalogs to experimental positions
    a = a_catalogo(catalogoEnPosicion);
    b = b_catalogo(catalogoEnPosicion);
    c = c_catalogo(catalogoEnPosicion);
    d = d_catalogo(catalogoEnPosicion);
    Ibase = Ibase_catalogo(catalogoEnPosicion);

    %% ====================================================================
    %  3. DISTANCES & FIXED BINARY TOPOLOGY
    %  ====================================================================
    DX = pos(:,1) - pos(:,1)';
    DY = pos(:,2) - pos(:,2)';
    D  = hypot(DX, DY);
    G = exp(-(D.^2) / (2 * p.sigma_x^2));
    G(1:N+1:end) = 0; % No self connections
    
    % The mask depends only on geometry. Changing the permutation does not
    % create or destroy connected pairs, but changes the presynaptic type.
    Aref = p.J_topologia * G >= p.umbral_peso;
    Aref(1:N+1:end) = false;

    %% ====================================================================
    %  4. FIXED REALIZATION OF LOCAL TOPOLOGY
    %  ====================================================================
    if p.topologia_variable
        streamCon = RandStream('mt19937ar', 'Seed', p.seed_conectividad);
        A = false(N, N);
        % Inline rewiring (reconectar_mascara_local)
        for pre = 1:N
            referencia = Aref(:, pre);
            pesoEspacial = G(:, pre);
            K = nnz(referencia);
            if K > 0
                candidatos = setdiff((1:N)', pre, 'stable');
                if K > numel(candidatos)
                    error('red_izh_catalogo_permutado:InvalidConnectivity', 'Not enough targets for neuron %d.', pre);
                end
                probabilidades = max(pesoEspacial(candidatos), realmin);
                % Gumbel-top-k: weighted sampling without replacement
                U = max(rand(streamCon, numel(candidatos), 1), realmin);
                prioridad = log(probabilidades) - log(-log(U));
                [~, orden] = sort(prioridad, 'descend');
                destinos = candidatos(orden(1:K));
                A(destinos, pre) = true;
            end
        end
    else
        A = Aref;
    end
    
    A(1:N+1:end) = false; 
    % Guarantee minimum outgoing connections
    for pre = 1:N
        faltan = p.grado_min_salida - nnz(A(:, pre));
        if faltan > 0
            candidatos = find(~A(:, pre));
            candidatos(candidatos == pre) = [];
            pesos = G(candidatos, pre);
            if faltan > numel(candidatos)
                error('red_izh_catalogo_permutado:MinDegreeUnreachable', 'Not enough candidates to guarantee out-degree.');
            end
            % Inline elegir_por_proximidad
            [~, orden] = sortrows([-pesos(:), candidatos(:)], [1 2]);
            elegidos = candidatos(orden(1:faltan));
            A(elegidos, pre) = true;
        end
    end
    % Guarantee minimum incoming connections
    for post = 1:N
        faltan = p.grado_min_entrada - nnz(A(post, :));
        if faltan > 0
            candidatos = find(~A(post, :))';
            candidatos(candidatos == post) = [];
            pesos = G(post, candidatos)';
            if faltan > numel(candidatos)
                error('red_izh_catalogo_permutado:MinDegreeUnreachable', 'Not enough candidates to guarantee in-degree.');
            end

            [~, orden] = sortrows([-pesos(:), candidatos(:)], [1 2]);
            elegidos = candidatos(orden(1:faltan));
            A(post, elegidos) = true;
        end
    end
    A(1:N+1:end) = false;
    
    if any(sum(A,1) < p.grado_min_salida) || any(sum(A,2) < p.grado_min_entrada) || any(diag(A))
        error('red_izh_catalogo_permutado:TopologicalGuaranteeFailed', 'It was not possible to satisfy the requested minimum degrees.');
    end
    
    % Pattern A is fixed. The presynaptic identity determines only
    % the sign, intensity, and neuronal dynamics associated with the type.
    gananciaDireccion = ones(N, N);
    gananciaDireccion(DY < 0) = p.retroceso_E;
    WE = zeros(N, N);
    WI = zeros(N, N);
    WE(:, idxE) = A(:, idxE) .* (p.J_E * G(:, idxE) .* gananciaDireccion(:, idxE));
    WI(:, idxI) = A(:, idxI) .* (p.J_I * G(:, idxI));
    W = WE - WI;
    
    WEref = zeros(N, N);
    WIref = zeros(N, N);
    WEref(:, idxE) = Aref(:, idxE) .* (p.J_E * G(:, idxE) .* gananciaDireccion(:, idxE));
    WIref(:, idxI) = Aref(:, idxI) .* (p.J_I * G(:, idxI));
    
    if ~any(WE(:) > 0) || ~any(WI(:) > 0)
        error('red_izh_catalogo_permutado:NoConnections', 'Network left with no E or I connections. Increase sigma_x, increase J_E/J_I, or decrease umbral_peso.');
    end

    %% ====================================================================
    %  5. DELAYS ACCORDING TO EUCLIDEAN DISTANCE
    %  ====================================================================
    delayE = p.delay_E_min + p.delay_E_distancia * D;
    delayI = p.delay_I_min + p.delay_I_distancia * D;
    delayStepsE = max(1, round(delayE / p.dt));
    delayStepsI = max(1, round(delayI / p.dt));
    maxDelay = max([delayStepsE(WE > 0); delayStepsI(WI > 0)]);
    
    Lbuffer = maxDelay + 1;
    bufferE = zeros(N, Lbuffer);
    bufferI = zeros(N, Lbuffer);
    colBuffer = 1;
    
    decaeE = exp(-p.dt / p.tau_E);
    decaeI = exp(-p.dt / p.tau_I);
    sE = zeros(N, 1);
    sI = zeros(N, 1);

    %% ====================================================================
    %  6. STATE & INTEGRATION
    %  ====================================================================
    Nt = floor(p.T / p.dt);
    v = -65 + 2 * randn(N, 1);
    u = b .* v;
    
    spikeTimes = zeros(10000, 1);
    spikeNeuron = zeros(10000, 1);
    nSpikes = 0;
    
    for k = 1:Nt
        tiempo = (k - 1) * p.dt;
        sE = sE * decaeE + bufferE(:, colBuffer);
        sI = sI * decaeI + bufferI(:, colBuffer);
        
        bufferE(:, colBuffer) = 0;
        bufferI(:, colBuffer) = 0;
        
        I = Ibase + p.sigma_ruido * randn(N, 1) + sE - sI;
        
        if tiempo >= p.t_estimulo(1) && tiempo < p.t_estimulo(2)
            estimuladas = p.neuronas_estimulo(:);
            I(estimuladas) = I(estimuladas) + p.I_estimulo;
        end
        
        % Explicit Euler. escala_tiempo allows slowing down the entire system.
        dv = 0.04 * v.^2 + 5 * v + 140 - u + I;
        v = v + p.dt * p.escala_tiempo * dv;
        u = u + p.dt * p.escala_tiempo * a .* (b .* v - u);
        
        fired = find(v >= 30);
        if ~isempty(fired)
            nf = numel(fired);
            if nSpikes + nf > p.max_spikes_total
                error('red_izh:ExcessSpikes', ...
                    'Simulation exceeded the limit of %d spikes at t = %.3f ms and was stopped to protect memory.', p.max_spikes_total, tiempo);
            end
            
            while nSpikes + nf > numel(spikeTimes)
                spikeTimes(end+10000, 1) = 0;
                spikeNeuron(end+10000, 1) = 0;
            end
            
            nuevos = nSpikes + (1:nf);
            spikeTimes(nuevos) = tiempo;
            spikeNeuron(nuevos) = fired;
            nSpikes = nSpikes + nf;
            
            for jj = 1:nf
                pre = fired(jj);
                if esE(pre)
                    posts = find(WE(:, pre) > 0);
                    for ii = 1:numel(posts)
                        post = posts(ii);
                        llegada = mod(colBuffer - 1 + delayStepsE(post, pre), Lbuffer) + 1;
                        bufferE(post, llegada) = bufferE(post, llegada) + WE(post, pre);
                    end
                else
                    posts = find(WI(:, pre) > 0);
                    for ii = 1:numel(posts)
                        post = posts(ii);
                        llegada = mod(colBuffer - 1 + delayStepsI(post, pre), Lbuffer) + 1;
                        bufferI(post, llegada) = bufferI(post, llegada) + WI(post, pre);
                    end
                end
            end
            
            v(fired) = c(fired);
            u(fired) = u(fired) + d(fired);
        end
        colBuffer = mod(colBuffer, Lbuffer) + 1;
    end
    
    spikeTimes = spikeTimes(1:nSpikes);
    spikeNeuron = spikeNeuron(1:nSpikes);

    %% ====================================================================
    %  7. ISI PER NEURON
    %  ====================================================================
    ISI_E = zeros(0, 1);
    for n = idxE'
        tiempos_n = spikeTimes(spikeNeuron == n);
        if numel(tiempos_n) >= 2
            ISI_E = [ISI_E; diff(tiempos_n)]; %#ok<AGROW>
        end
    end

    %% ====================================================================
    %  8. OUTPUTS
    %  ====================================================================
    R = struct();
    R.Ne = Ne;
    R.Ni = Ni;
    R.N  = N;
    R.idxE = idxE;
    R.idxI = idxI;
    R.esE = esE;
    R.esI = esI;
    R.tipoNeurona = repmat('E', N, 1);
    R.tipoNeurona(esI) = 'I';
    R.tipoCatalogo = tipoCatalogo;
    R.idxE_catalogo = idxE_catalogo;
    R.idxI_catalogo = idxI_catalogo;
    R.catalogoEnPosicion = catalogoEnPosicion;
    R.posicionPorCatalogo = posicionPorCatalogo;
    R.pos = pos;
    R.posE = posE;
    R.posI = posI;
    R.x = pos(:, 1);
    R.y = pos(:, 2);
    R.xE = posE(:, 1);
    R.yE = posE(:, 2);
    R.xI = posI(:, 1);
    R.yI = posI(:, 2);
    R.posicionesGrilla = posicionesGrilla;
    R.usarPosicionesExperimentales = p.usar_posiciones_experimentales;
    
    if p.usar_posiciones_experimentales && isfield(p, 'posiciones_experimentales_originales')
        R.posicionesExperimentalesOriginales = p.posiciones_experimentales_originales;
    else
        R.posicionesExperimentalesOriginales = [];
    end
    
    R.sitiosE = idxE;
    R.sitiosI = idxI;
    R.sitioPorNeurona = sitioPorNeurona;
    R.neuronasPorFila = neuronasPorFila;
    R.ordenEspacial = ordenEspacial;
    R.rangoEspacial = rangoEspacial;
    R.D = D;
    R.G = G;
    R.A = A;
    R.A_referencia = Aref;
    R.WE = WE;
    R.WI = WI;
    R.W = W;
    R.W_referencia = WEref - WIref;
    R.grado_entrada = sum(A, 2);
    R.grado_salida = sum(A, 1)';
    R.spikeTimes = spikeTimes;
    R.spikeNeuron = spikeNeuron;
    R.ISI_E = ISI_E;
    R.a = a;
    R.b = b;
    R.c = c;
    R.d = d;
    R.Ibase = Ibase;
    R.catalogo = struct('tipo', tipoCatalogo, 'a', a_catalogo, ...
        'b', b_catalogo, 'c', c_catalogo, 'd', d_catalogo, ...
        'Ibase', Ibase_catalogo);
    R.parametros = p;
end