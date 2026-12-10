%% -------------------- Plot Settings --------------------
% Creates an structure with the plot settings used based in the number of
% the recording. If the recording does not exist, returns an error.
%
% INPUTS:
%   which_spks  : Scalar. Identifier for the recording/experiment.
%   data        : .mat . All recording data.
%   language    : String. "ES" for Spanish, otherwise defaults to English.
%
% OUTPUT:
%   PS           : Structure containing plot settings
% .pca_cmap     : String. Color map selected for the plot.
% .color_raster : String. Color selected for the dots in the plot.
% .tittle_extra : String. Tittle added of the number and characteristics of the recording

function [PS, spks] = Plot_Settings(which_spks, data, language)

color_orange = [0.8, 0.4, 0.2];
color_blue =[0.2, 0.6, 0.8] ;
color_p = [0.65, 0.45, 0.85];

if which_spks == 1
    PS.pca_cmap = 'parula';
    PS.color_raster = color_blue;

    if language == "ES"
        PS.title_extra = 'Sin Serotonina';
    else
        PS.title_extra = 'Without Serotonin';
    end

    if isfield(data,'spks_1')
        spks = data.spks_1;
    else
        error('spks_1 no existe en el archivo.');
    end

elseif which_spks == 2
    PS.pca_cmap = 'spring';
    PS.color_raster = color_orange;

    if language == "ES"
        PS.title_extra = 'Inyección de Serotonina';
    else
        PS.title_extra = 'Serotonin injected during recording';
    end

    if isfield(data,'spks_2')
        spks = data.spks_2;
    else
        error('spks_2 no existe en el archivo.');
    end

elseif which_spks == 3
    PS.pca_cmap = 'spring';
    PS.color_raster = color_orange;

    if language == "ES"
        PS.title_extra = 'Serotonina mantenida';
    else
        PS.title_extra = 'With Serotonin';
    end

    if isfield(data,'spks_2')
        spks = data.spks_3;
    else
        error('spks_3 no existe en el archivo.');
    end

elseif which_spks == 4
    PS.pca_cmap = 'parula';
    PS.color_raster = color_blue;
    if language == "ES"
        PS.title_extra = 'Lavado, Sin Serotonina';
    else
        PS.title_extra = 'Without Serotonin, washed out before the recording';
    end

    if isfield(data,'spks_2')
        spks = data.spks_4;
    else
        error('spks_4 no existe en el archivo.');
    end



elseif which_spks == 5
    PS.pca_cmap = 'parula';
    PS.color_raster = color_p;
    if language == "ES"
        PS.title_extra = '';
    else
        PS.title_extra = 'Without Serotonin, washed out before the recording';
    end
    spks = data.spks;

else
    error(fprintf('spks_%d no existe en el archivo.', which_spks));
end

end
% elseif which_spks == 6
%     pca_cmap_name = 'cool';
%     color_puntito = 'r';
%     color_raster = [0.8, 0.4, 1];
%     title_extra = 'Ejemplar Joven';
%     %title_extra = 'serotonin washed out.';
%     data2 = data.SpikeData(1);
%     spks = data2{1,1}.spks; 
%     min_plottime = 30; %320
%     %max_plottime = 840;
%     max_plottime = 120; %700
%     stim_app = 30;
%     ser_app = 0;
