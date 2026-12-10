%% -------------------- Reduce Data --------------------
% Filters spike data within a specified time window, saves the reduced
% dataset and metadata for Bruno Toolbox, and returns the filtered matrix.
% Compatible with both experimental .mat file paths/structs (5 inputs) and
% simulated Izhikevich spike matrices (5 to 8 inputs).
%
% INPUTS:
%   data_input    : Char/String (file path to .mat), Struct (loaded data),
%                   or Numeric N x 2 matrix [neuron_id, time_s] (for which_spks == 5).
%   min_plottime  : Scalar. Start of the time window [s].
%   max_plottime  : Scalar. End of the time window [s].
%   which_spks    : Scalar integer (1 to 5). Recording/model identifier.
%   TestData_Path : Char/String. Output directory for the reduced .mat file.
%   seed          : (Optional) Scalar. Simulation seed (used if which_spks == 5).
%   attempt       : (Optional) Scalar. Attempt/index number (used if which_spks == 5).
%   output_name   : (Optional) Char/String. Custom base name for the output file.
%
% OUTPUTS:
%   spks          : Numeric N x 2 matrix [neuron_id, time_s] within the window.
%   of_name       : Char. Name of the generated .mat file (including extension).
% -------------------------------------------------------------------------

function [of_name, spks] = ReduceDataFx(data_input, min_plottime, max_plottime, ...
    which_spks, TestData_Path, seed, attempt, output_name)

    %% 1. VALIDATE INPUTS & DEFAULTS
    if nargin < 5 || nargin > 8
        error('ReduceDataFx:InvalidNumInputs', ...
            'Expected between 5 and 8 inputs.');
    end
    if nargin < 6 || isempty(seed), seed = 0; end
    if nargin < 7 || isempty(attempt), attempt = 0; end
    if nargin < 8 || isempty(output_name), output_name = ''; end

    % Validate time window
    if ~isnumeric(min_plottime) || ~isreal(min_plottime) || ~isscalar(min_plottime) || ~isfinite(min_plottime)
        error('ReduceDataFx:InvalidMinTime', 'min_plottime must be a finite numeric scalar.');
    end
    if ~isnumeric(max_plottime) || ~isreal(max_plottime) || ~isscalar(max_plottime) || ~isfinite(max_plottime) || max_plottime <= min_plottime
        error('ReduceDataFx:InvalidMaxTime', 'max_plottime must be greater than min_plottime.');
    end

    % Validate recording identifier
    if ~isnumeric(which_spks) || ~isreal(which_spks) || ~isscalar(which_spks) || ~ismember(which_spks, 1:5)
        error('ReduceDataFx:InvalidWhichSpks', 'which_spks must be an integer between 1 and 5.');
    end

    % Validate and create output directory
    if isstring(TestData_Path) && isscalar(TestData_Path)
        TestData_Path = char(TestData_Path);
    end
    if ~ischar(TestData_Path) || ~isrow(TestData_Path) || isempty(TestData_Path)
        error('ReduceDataFx:InvalidFolder', 'TestData_Path must be a valid folder path.');
    end
    if ~isfolder(TestData_Path)
        [created, msg] = mkdir(TestData_Path);
        if ~created
            error('ReduceDataFx:FolderCreationFailed', 'Could not create %s: %s', TestData_Path, msg);
        end
    end

    %% 2. LOAD DATA IF FILE PATH WAS PROVIDED
    if ischar(data_input) || (isstring(data_input) && isscalar(data_input))
        file_path = char(data_input);
        if ~isfile(file_path)
            error('ReduceDataFx:FileNotFound', 'Data file not found: %s', file_path);
        end
        data_input = load(file_path);
    end

    %% 3. EXTRACT & FILTER SPIKES
    if which_spks == 5
        % Simulated Izhikevich data
        title_extra = 'Izh';
        if isstruct(data_input)
            if isfield(data_input, 'spks')
                raw_spks = data_input.spks;
            else
                error('ReduceDataFx:MissingField', 'Variable spks not found in file.');
            end
        else
            raw_spks = data_input;
        end

        % Validate spike matrix
        if ~isnumeric(raw_spks) || ~isreal(raw_spks) || ~ismatrix(raw_spks) || size(raw_spks, 2) ~= 2
            error('ReduceDataFx:InvalidSpksFormat', 'spks must be a real numeric N x 2 matrix.');
        end
        raw_spks = double(raw_spks);
        if any(~isfinite(raw_spks(:)))
            error('ReduceDataFx:NonFiniteSpks', 'spks contains NaN or Inf values.');
        end

        % Trim to time window without shifting timestamps
        in_window = raw_spks(:, 2) >= min_plottime & raw_spks(:, 2) <= max_plottime;
        spks = raw_spks(in_window, :);

        % Format output filename
        if isstring(output_name) && isscalar(output_name)
            output_name = char(output_name);
        end
        if ~ischar(output_name) || ~isrow(output_name) || isempty(output_name)
            output_name = sprintf('attempt%d_seed%d', attempt, seed);
        end
        output_name = regexprep(output_name, '[<>:"/\\|?*]', '_');

        of_name = sprintf('red_%s.mat', output_name);
        save(fullfile(TestData_Path, of_name), 'spks', 'max_plottime', 'min_plottime', 'title_extra');
        return;
    end

    % Experimental data (which_spks 1 to 4)
    if ~isstruct(data_input) || ~isscalar(data_input)
        error('ReduceDataFx:InvalidExperimentalData', ...
            'For which_spks 1 to 4, data_input must be a valid .mat file path or scalar struct.');
    end

    field_names = {'spks_1', 'spks_2', 'spks_3', 'spks_4'};
    titles = { ...
        'Without Serotonin', ...
        'Serotonin injected during recording', ...
        'With Serotonin', ...
        'Without Serotonin, washed out before recording'};

    field = field_names{which_spks};
    if ~isfield(data_input, field)
        error('ReduceDataFx:MissingField', '%s does not exist in the data.', field);
    end

    raw_spks = data_input.(field);
    if ~isnumeric(raw_spks) || ~isreal(raw_spks) || ~ismatrix(raw_spks) || size(raw_spks, 2) ~= 2
        error('ReduceDataFx:InvalidSpksFormat', 'spks must be a real numeric N x 2 matrix.');
    end
    raw_spks = double(raw_spks);
    if any(~isfinite(raw_spks(:)))
        error('ReduceDataFx:NonFiniteSpks', 'spks contains NaN or Inf values.');
    end

    in_window = raw_spks(:, 2) >= min_plottime & raw_spks(:, 2) <= max_plottime;
    spks = raw_spks(in_window, :);
    title_extra = titles{which_spks};

    if ~isfield(data_input, 'stim_time')
        error('ReduceDataFx:MissingStimTime', 'Experimental data does not contain stim_time.');
    end
    stim_app = sscanf(char(data_input.stim_time), '%d') * 60;

    of_name = sprintf('spks_%d_from%d_to%d.mat', which_spks, min_plottime, max_plottime);
    save(fullfile(TestData_Path, of_name), 'spks', 'stim_app', 'max_plottime', 'min_plottime', 'title_extra');
end