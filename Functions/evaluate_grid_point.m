function results = evaluate_grid_point(theta, seed, conds_to_evaluate, pos, pos_original, targets, cfg, save_details)
% EVALUATE_GRID_POINT Simulates and evaluates parameter combinations for network optimization.
    
    results = cell(1, 4);
    
    % Initialize all conditions with empty templates
    empty_res = struct('Valid_Simulation', false, 'Freq_Hz', NaN, 'Error_Freq_Norm', NaN, 'Error_Activity', NaN, ...
                       'Failed_Filters', 1, 'Passes_Filters', false, 'Classified', false, 'Start_Class_s', NaN, ...
                       'End_Class_s', NaN, 'Error_L1_pp', NaN, 'Score', 9999, 'Target_Reached', false, ...
                       'Status', "pending", 'Message', "", 'Counts_Class', nan(4,1), 'Pct_Class', nan(4,1), ...
                       'spks', zeros(0,2), 'R', struct(), 'p', struct(), 'neuron_counts', [], 'neuron_freqs', []);
    for g = 1:4, results{g} = empty_res; end
    
    try
        % Build base simulation parameters
        p = crear_parametros_base(pos, pos_original, size(pos, 1), seed, cfg);
        p.J_E = theta(1); p.J_I = theta(2); p.a_E = theta(3); p.b_E = theta(4); p.d_E = theta(5);
        
        if save_details
            p.T = cfg.model.T_ms;
        else
            p.T = cfg.model.T_prefilters_ms;
        end
        
        % Run base model simulation
        R = red_izh_catalogo_permutado(p);
        
        % Extract spikes exactly as the original Spanish version to prevent Bruno algorithm crash
        spks = sortrows([double(R.spikeNeuron(:)), double(R.spikeTimes(:)) / 1000], [1 2]);
        
        window = cfg.model.metrics_window_s;
        dentro = spks(:,2) >= window(1) & spks(:,2) <= window(2);
        ids = spks(dentro, 1);
        
        if isempty(ids)
            neuron_counts = zeros(R.N, 1);
        else
            neuron_counts = accumarray(ids, ones(size(ids)), [R.N 1], @sum, 0);
        end
        
        neuron_freqs = neuron_counts / diff(window);
        freq_hz_val = median(neuron_freqs);
        
        any_passed = false;
        
        for g = conds_to_evaluate
            res = results{g};
            res.Valid_Simulation = true;
            res.Freq_Hz = freq_hz_val;
            res.neuron_counts = neuron_counts;
            res.neuron_freqs = neuron_freqs;
            
            % Check firing frequency tolerances
            tol_f = max(cfg.filters.abs_freq_tolerance_hz, abs(targets.freq_hz(g)) * cfg.filters.rel_freq_tolerance);
            res.Error_Freq_Norm = abs(res.Freq_Hz - targets.freq_hz(g)) / tol_f;
            res.Error_Activity = res.Error_Freq_Norm;
            res.Failed_Filters = sum(res.Error_Freq_Norm > 1);
            res.Passes_Filters = (res.Failed_Filters == 0);
            
            if res.Passes_Filters, any_passed = true; end
            results{g} = res;
        end
        
        % If frequency filters pass, proceed to spike classification
        if any_passed
            start_c = cfg.model.metrics_window_s(1);
            end_c = start_c + cfg.classification.duration_s;
            
            if save_details
                R_ext = R;
                spks_class = spks;
            else
                p.T = cfg.model.T_ms;
                R_ext = red_izh_catalogo_permutado(p);
                spks_class = sortrows([double(R_ext.spikeNeuron(:)), double(R_ext.spikeTimes(:)) / 1000], [1 2]);
            end
            
            for g = conds_to_evaluate
                res = results{g};
                if res.Passes_Filters
                    res.Start_Class_s = start_c;
                    res.End_Class_s = end_c;
                    try
                        [count, pct] = Class_Spks( ...
                            spks_class, theta, start_c, end_c, ...
                            cfg.classification.which_spks, seed, g, ...
                            cfg.classification.seed_bruno(g), ...
                            cfg.classification.types, sprintf('Catalogo_%03d_G%d', seed, g));
                            
                        res.Counts_Class = count(:);
                        res.Pct_Class = pct(:);
                        res.Error_L1_pp = sum(abs(pct(:) - targets.percentages(:,g)));
                        res.Classified = true;
                        res.Score = res.Error_L1_pp;
                        res.Target_Reached = res.Error_L1_pp <= cfg.filters.class_L1_tolerance_pp;
                        
                        if res.Target_Reached
                            res.Status = "target_reached"; 
                        else
                            res.Status = "classified"; 
                        end
                        
                        if save_details
                            res.spks = spks_class; res.R = R_ext; res.p = p; 
                        end
                        
                    catch ME_class
                        res.Score = 900 + min(res.Error_Activity, 99);
                        res.Status = "classification_error";
                        res.Message = string(ME_class.message);
                    end
                else
                    res.Score = 1000 + 100 * res.Failed_Filters + min(res.Error_Activity, 99);
                    res.Status = "failed_filters";
                    if save_details
                        res.spks = spks; res.R = R; res.p = p;
                    end
                end
                results{g} = res;
            end
        else
            for g = conds_to_evaluate
                res = results{g};
                res.Score = 1000 + 100 * res.Failed_Filters + min(res.Error_Activity, 99);
                res.Status = "failed_filters";
                if save_details
                    res.spks = spks; res.R = R; res.p = p;
                end
                results{g} = res;
            end
        end
        
    catch ME
        for g = conds_to_evaluate
            res = results{g};
            res.Valid_Simulation = false;
            res.Score = 9999;
            res.Status = "simulation_error";
            res.Message = string(ME.message);
            results{g} = res;
        end
    end
end

%% LOCAL FUNCTION: crear_parametros_base
function p = crear_parametros_base(pos, pos_original, N, seed, cfg)
    p.seed_catalogo = seed;
    p.seed_permutacion = cfg.model.seed_permutation;
    p.seed_conectividad = cfg.model.seed_connectivity;
    p.seed_dinamica = cfg.model.seed_dynamics;
    p.topologia_variable = true;
    p.usar_posiciones_experimentales = true;
    p.posiciones_experimentales = pos;
    p.posiciones_experimentales_originales = pos_original;
    p.Ne = 35; p.Ni = N - p.Ne;
    if p.Ni < 1, error('There must be at least one inhibitory neuron.'); end
    p.dt = 1; p.T = cfg.model.T_ms; p.escala_tiempo = 0.0020; p.sigma_x = 0.055; p.umbral_peso = 0.1;
    p.J_E = 25; p.J_I = 10; p.J_topologia = 26; p.retroceso_E = 0.04; p.grado_min_salida = 1; p.grado_min_entrada = 1;
    p.tau_E = 8000; p.tau_I = 4000; p.delay_E_min = 120; p.delay_E_distancia = 500; p.delay_I_min = 80;
    p.delay_I_distancia = 350; p.a_E = 0.020; p.b_E = 0.220; p.c_E = -56; p.d_E = 1.5; p.a_I = 0.080;
    p.b_I = 0.250; p.c_I = -65; p.d_I = 2.0; p.cv_parametros = 0.16; p.sd_b_E = 0.018; p.sd_b_I = 0.008;
    p.sd_c_E = 3.5; p.sd_c_I = 1.5; p.limites_b = [0.001 0.35]; p.limites_c = [-70 -48]; p.limites_d = [0.05 10];
    p.I_base_E = cfg.model.I_base_E; p.sd_I_base_E = 0.75; p.I_base_I = 1.0; p.sd_I_base_I = 0.35;
    p.sigma_ruido = cfg.model.sigma_noise; p.t_estimulo = [10000 11500]; p.neuronas_estimulo = [17 19 23];
    p.I_estimulo = 24; p.max_spikes_total = cfg.model.max_total_spikes; p.calcular_ISI = false;
end