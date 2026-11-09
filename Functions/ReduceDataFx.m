function [spks,of_name] = ReduceDataFx(data_spks,min_plottime,max_plottime, ...
    which_spks,TestData_Path,seed,intento,output_name)
%REDUCEDATAFX Recorta spikes y devuelve la matriz filtrada para Bruno.
%
%   reducido = ReduceDataFx(data_spks,min_plottime,max_plottime, ...
%       which_spks,TestData_Path,seed,intento,output_name);
%
% Salida principal: matriz N x 2 [neurona, tiempo en segundos].
% Salida opcional: nombre del archivo MAT generado, incluida su extension.
% Se conserva el guardado de los spikes y sus metadatos.
% Los tiempos se conservan sin desplazar ni comprimir la ventana.

    if nargin ~= 8
        error('ReduceDataFx:NumeroEntradas', ...
            ['Se esperan 8 entradas: data_spks, min_plottime, ' ...
             'max_plottime, which_spks, TestData_Path, seed, ' ...
             'intento y output_name.']);
    end

    validarVentana(min_plottime,max_plottime);

    if ~isnumeric(which_spks) || ~isreal(which_spks) || ...
            ~isscalar(which_spks) || ~ismember(which_spks,1:5)
        error('ReduceDataFx:WhichSpks', ...
            'which_spks debe ser un entero entre 1 y 5.');
    end

    if isstring(TestData_Path) && isscalar(TestData_Path)
        TestData_Path = char(TestData_Path);
    end
    if ~ischar(TestData_Path) || ~isrow(TestData_Path) || ...
            isempty(TestData_Path)
        error('ReduceDataFx:CarpetaInvalida', ...
            'TestData_Path debe ser una ruta valida.');
    end

    if exist(TestData_Path,'dir') ~= 7
        [creada,mensaje] = mkdir(TestData_Path);
        if ~creada
            error('ReduceDataFx:Carpeta', ...
                'No se pudo crear %s: %s',TestData_Path,mensaje);
        end
    end

    if which_spks == 5
        % Datos simulados con Izhikevich.
        title_extra = 'Izh';
        spks = validarSpks(data_spks);
        spks = recortarVentana(spks,min_plottime,max_plottime);

        if isstring(output_name) && isscalar(output_name)
            output_name = char(output_name);
        end
        if ~ischar(output_name) || ~isrow(output_name) || isempty(output_name)
            output_name = sprintf('intento%d_seed%d',intento,seed);
        end

        % Evita caracteres que Windows no permite en nombres de archivo.
        output_name = regexprep(output_name,'[<>:"/\\|?*]','_');

        of_name = sprintf('red_%s.mat',output_name);
        save(fullfile(TestData_Path,of_name), ...
            'spks','max_plottime','min_plottime','title_extra');
        return;
    end

    % Datos experimentales guardados en una estructura.
    if ~isstruct(data_spks) || ~isscalar(data_spks)
        error('ReduceDataFx:DatosExperimentales', ...
            ['Para which_spks entre 1 y 4, data_spks debe ser ' ...
             'la estructura escalar cargada desde los datos experimentales.']);
    end

    nombres = {'spks_1','spks_2','spks_3','spks_4'};
    titulos = { ...
        'Sin Serotonina', ...
        'Serotonina inyectada durante grabacion', ...
        'Con Serotonina', ...
        'Sin Serotonina, lavada antes de grabacion'};

    campo = nombres{which_spks};
    if ~isfield(data_spks,campo)
        error('ReduceDataFx:CampoAusente', ...
            '%s no existe en los datos.',campo);
    end

    spks = validarSpks(data_spks.(campo));
    spks = recortarVentana(spks,min_plottime,max_plottime);
    title_extra = titulos{which_spks};

    if ~isfield(data_spks,'stim_time')
        error('ReduceDataFx:StimTime', ...
            'Los datos experimentales no contienen stim_time.');
    end
    stim_app = sscanf(char(data_spks.stim_time),'%d')*60;

    of_name = sprintf('spks_%d_from%d_to%d.mat', ...
        which_spks,min_plottime,max_plottime);
    save(fullfile(TestData_Path,of_name), ...
        'spks','stim_app','max_plottime','min_plottime','title_extra');
end

function validarVentana(min_plottime,max_plottime)
    if ~isnumeric(min_plottime) || ~isreal(min_plottime) || ...
            ~isscalar(min_plottime) || ~isfinite(min_plottime)
        error('ReduceDataFx:MinimoInvalido', ...
            'min_plottime debe ser un escalar numerico finito.');
    end

    if ~isnumeric(max_plottime) || ~isreal(max_plottime) || ...
            ~isscalar(max_plottime) || ~isfinite(max_plottime) || ...
            max_plottime <= min_plottime
        error('ReduceDataFx:MaximoInvalido', ...
            'max_plottime debe ser mayor que min_plottime.');
    end
end

function spks = validarSpks(spks)
    if ~isnumeric(spks) || ~isreal(spks) || ...
            ~ismatrix(spks) || size(spks,2) ~= 2
        error('ReduceDataFx:FormatoSpks', ...
            'spks debe ser una matriz numerica real N x 2.');
    end

    spks = double(spks);
    if any(~isfinite(spks(:)))
        error('ReduceDataFx:SpksNoFinitos', ...
            'spks contiene valores NaN o Inf.');
    end
end

function spks = recortarVentana(spks,min_plottime,max_plottime)
    dentro = spks(:,2) >= min_plottime & spks(:,2) <= max_plottime;
    spks = spks(dentro,:);
end
