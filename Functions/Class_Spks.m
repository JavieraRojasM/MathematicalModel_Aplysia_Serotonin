function [count, percentage] = Class_Spks( ...
        spks, parametros, tmin, tmax, which_spks, seed_identidad, ...
        indice, seed_bruno, tipos, etiqueta)
% CLASIFICAR_SPIKES_BRUNO_MULTIFILTRO Runs Bruno Toolbox classification safely.
% Evaluates a single run without leaving temporary files or open figures.
% All auxiliary logic (data extraction, type alignment, cleanup) is inlined.

    %% 1. DEFAULT ARGUMENTS & PATH VALIDATION
    if nargin < 10 || strlength(string(etiqueta)) == 0
        etiqueta = sprintf('point_%05d', indice);
    end
    if nargin < 9 || isempty(tipos)
        tipos = ["Non_oscillatory"; "Oscillator"; "Burster"; "Pauser"];
    end
    if exist('ReduceDataFx', 'file') ~= 2
        error('CLASIFICAR_SPIKES:MissingFunction', 'ReduceDataFx.m was not found in the path.');
    end
    if exist('RunBrunoAnalysis', 'file') ~= 2
        error('CLASIFICAR_SPIKES:MissingFunction', 'RunBrunoAnalysis.m was not found in the path.');
    end

    %% 2. SPIKE FORMATTING & VALIDATION
    spks = double(spks);
    % Ensure N_spikes x 2 format
    if size(spks, 2) ~= 2 && size(spks, 1) == 2, spks = spks.'; end
    
    if isempty(spks) || size(spks, 2) ~= 2 || any(~isfinite(spks(:)))
        error('CLASIFICAR_SPIKES:InvalidSpikes', 'spks must be N_spikes x 2 without NaN or Inf.');
    end
    
    spks = sortrows(spks, [1 2]);
    if tmax <= tmin
        error('CLASIFICAR_SPIKES:InvalidWindow', 'The classification time window is invalid (tmax <= tmin).'); 
    end

    %% 3. SAFE TEMPORARY ENVIRONMENT SETUP
    carpeta_tmp = tempname;
    mkdir(carpeta_tmp);
    carpeta_anterior = pwd;
    figuras_antes = findall(groot, 'Type', 'figure');
    estado_rng = rng;
    
    % Safe cleanup triggered automatically when the function ends or fails.
    % Uses a nested function defined at the bottom of this block.
    limpiar = onCleanup(@() cleanup_temp_env(carpeta_anterior, carpeta_tmp, figuras_antes, estado_rng));
    
    cd(carpeta_tmp);

    %% 4. REDUCE DATA & RUN BRUNO TOOLBOX
    reducido = ReduceDataFx(spks, tmin, tmax, which_spks, ...
        carpeta_tmp, seed_identidad, indice, char(etiqueta));
        
    if isempty(reducido)
        error('CLASIFICAR_SPIKES:EmptyWindow', 'No spikes remained in the classification window.');
    end
    
    if numel(parametros) == 3 && all(isfinite(parametros))
        nombre = sprintf('a=%.5f | b=%.5f | d=%.4f', parametros);
    else
        nombre = char(string(etiqueta));
    end
    
    dato = struct('spikes', reducido, 'nombre', nombre);
    
    % Run Bruno analysis with a fixed seed for reproducibility
    rng(seed_bruno, 'twister');
    C = RunBrunoAnalysis(dato, carpeta_tmp, carpeta_tmp, 1, 'Clasificacion_temporal.mat');
    
    if ~isstruct(C) || ~isfield(C, 'Summary')
        error('CLASIFICAR_SPIKES:BrunoFailed', 'RunBrunoAnalysis did not return Classification.Summary.');
    end

    %% 5. INLINED DATA EXTRACTION (Formerly extraer_valores)
    Summary = C.Summary;
    if istable(Summary)
        tipos_origen = string(Summary.Properties.RowNames);
        if isempty(tipos_origen)
            primera = Summary{:, 1};
            if iscellstr(primera) || isstring(primera) || iscategorical(primera)
                tipos_origen = string(primera);
                Summary(:, 1) = [];
            else
                tipos_origen = "Type_" + string((1:height(Summary)).');
            end
        end
        valores = table2array(Summary);
    elseif isnumeric(Summary)
        valores = double(Summary);
        tipos_origen = "Type_" + string((1:size(valores, 1)).');
    elseif iscell(Summary)
        tipos_origen = string(Summary(:, 1));
        valores = cell2mat(Summary(:, 2:end));
    else
        error('CLASIFICAR_SPIKES:UnknownFormat', 'Unrecognized Bruno Summary format.');
    end
    tipos_origen = string(tipos_origen(:));
    valores = double(valores);

    %% 6. INLINED TYPE ALIGNMENT (Formerly alinear_tipos & clave_tipo)
    objetivo = string(tipos(:));
    
    if all(startsWith(tipos_origen, "Type_"))
        if numel(tipos_origen) ~= numel(objetivo)
            error('CLASIFICAR_SPIKES:TypeMismatch', 'Unexpected number of neuronal types returned.');
        end
        valores_alineados = valores;
    else
        % Parse origin keys using regex
        claves_origen = strings(size(tipos_origen));
        for k = 1:numel(tipos_origen)
            texto = lower(regexprep(char(tipos_origen(k)), '[^a-zA-Z]', ''));
            if contains(texto, 'nonosc') || contains(texto, 'noosc')
                claves_origen(k) = "nonoscillatory";
            elseif contains(texto, 'oscill')
                claves_origen(k) = "oscillator";
            elseif contains(texto, 'burst')
                claves_origen(k) = "burster";
            elseif contains(texto, 'paus')
                claves_origen(k) = "pauser";
            else
                claves_origen(k) = string(texto);
            end
        end
        
        % Match with target keys
        orden = zeros(numel(objetivo), 1);
        for k = 1:numel(objetivo)
            texto_obj = lower(regexprep(char(objetivo(k)), '[^a-zA-Z]', ''));
            if contains(texto_obj, 'nonosc') || contains(texto_obj, 'noosc')
                clave_obj = "nonoscillatory";
            elseif contains(texto_obj, 'oscill')
                clave_obj = "oscillator";
            elseif contains(texto_obj, 'burst')
                clave_obj = "burster";
            elseif contains(texto_obj, 'paus')
                clave_obj = "pauser";
            else
                clave_obj = string(texto_obj);
            end
            
            pos = find(claves_origen == clave_obj);
            if numel(pos) ~= 1
                error('CLASIFICAR_SPIKES:AlignmentFailed', 'Could not align neuronal type: %s.', objetivo(k));
            end
            orden(k) = pos;
        end
        valores_alineados = double(valores(orden, :));
    end

    %% 7. FINAL CALCULATIONS
    if size(valores_alineados, 2) ~= 1
        error('CLASIFICAR_SPIKES:MultipleColumns', 'Bruno must return exactly one classification column.');
    end
    
    count = double(valores_alineados(:, 1));
    total = sum(count);
    
    if ~isfinite(total) || total <= 0
        error('CLASIFICAR_SPIKES:NoNeurons', 'Bruno did not classify any neurons.');
    end
    
    percentage = 100 * count / total;
    
    % Trigger the cleanup manually before exiting
    clear limpiar;

    %% ====================================================================
    %  NESTED CLEANUP FUNCTION (Executes automatically via onCleanup)
    %  ====================================================================
    function cleanup_temp_env(old_dir, tmp_dir, old_figs, old_rng)
        % 1. Restore original directory
        try cd(old_dir); catch, end
        
        % 2. Close any hidden figures opened by Bruno
        try
            current_figs = findall(groot, 'Type', 'figure');
            new_figs = setdiff(current_figs, old_figs);
            if ~isempty(new_figs), close(new_figs); end
        catch
        end
        
        % 3. Restore random number generator state
        try rng(old_rng); catch, end
        
        % 4. Silently delete the temporary folder and its contents
        if isfolder(tmp_dir)
            try rmdir(tmp_dir, 's'); catch, end
        end
    end

end