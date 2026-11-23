
function [param] = load_parameters_Geneva(lakename,date,general_data_folder,direction,instrument)
%LOAD_PARAMETERS Give parameters specific to a field campaign.
%
%   INPUTS:
%   lakename (str): name of the lake (options: "Geneva", "Zug", "default")
%   date (str): date of the campaign with the format "yyyymmdd"
%   general_data_folder (str): path to the data folder
%   direction (str) [optional]: profile direction (options: "up", "down")
%   instrument (str) [optional]: name of the instrument (options: "microCTD", "VMP")
%
%   OUTPUTS:
%   param (structure): parameters specific to the campaign
%
% T. Doda, 06.12.2024
% L. Noël du Payrat 17.08.2026 - Modification, param.info.minKS and param.info.maxKS
% L. Noël du Payrat 27.08.2026 - Decreased Minimim duration of a profile (30 to 10) and Minimum speed for profile detection (0.1 to 0.05), otherwise the profiles from 2026082526 were not detected.

%% Default values

param.info.mindur_detect = 10; %30% Minimim duration of a profile [s]
param.info.minvel_detect=0.05; %0.1; % Minimum speed for profile detection [m/s]
param.info.minKT = 1;
param.info.fAA = 90; % ~90%*f_AA, where f_AA = 98 Hz
%param.info.Tmethod = 'B'; % Options: 'B'=Batchelor; 'K'=Kraichnan
param.info.Tspec = 'K';% Options: 'B'=Batchelor; 'K'=Kraichnan
param.info.q = 5.26; %3.7; %5.26; %5.26; %2; %1.5; %3.9; %%% q turbulent parameter
param.info.num_fft = 3; % number of fft lengths (with 50% overlapping): typically 3 or 5
param.info.int_range = 'L'; % integration range, options: 'S'=Steinbuck 2009; 'L'=Luketina and Imberger 2001
param.info.time_corr = 'NAS'; % Options: 'RSI'; 'KOC'= Kocsis (tau=tau0*W^{-0.5}), 'NAS'=Nash et al., 1999 (tau=tau0*W^{-0.12})
param.info.time_res = 0.0058; %0.0035;  0.0058   %%% 0.0-> no time response correction. Used only if time_corr='KOC' or 'NAS'
param.info.Nasmyth_spec = 'EPFL';% Options: 'ODAS'=default by RSI; 'EPFL'=Bieito's version
param.info.noise_corr = 'Goodman'; % Options: none or 'Goodman'
param.info.npoles = 'single';% Options: 'single' or 'double' -> single-pole or double-pole time response correction of FP07
param.info.kmax_factor = 1/1.66;
param.info.despike_sh  = [ 8  0.5 0.04]; % Parameters to remove spikes in shear data (see odas function "despike")
param.info.despike_A = [8 0.5000 0.0400]; % Parameters to remove spikes in accelerometer data (see odas function "despike")
param.info.ksfact=0.04; % Upper bound of the inertial-convective subrange, as in Steinbuck et al. (2009)
param.info.Snfact=1.55; % Maximum acceptable signal to noise ratio 1.55, as in Goto et al. (2016)

param.info.minKS = 0.1; % TODO: L. Noël du Payrat: this is the defaut from the old method, should be updated with real value!!
param.info.maxKS = 14;% TODO: L. Noël du Payrat: this is the defaut from the old method, should be updated with real value!!


%% Campaign-specific values (can overwrite default values)
if strcmp(lakename,"Geneva")
    param=load_campaign_Geneva(param,date,general_data_folder);
elseif strcmp(lakename,"default")
    if nargin<4 % Direction was not specified
        direction='down'; % Downward profile by default
        warning('Direction was not specified: use downward direction as default.')
    end
    if nargin<5 % Instrument was not specified
        param.instrument='microCTD';
        param.SNname='310';
        warning('Instrument was not specified: use microCTD SN310 as default.')
    else
        param.instrument=instrument;
        if strcmp(param.instrument,'microCTD')
            param.SNname='310';
        else
            param.SNname='028'; % VMP
        end
    end
    param=load_campaign_manual(param,direction,general_data_folder);
else
    error("Invalid lake name")
end

%% Instrument-specific values

% About k_HP_cut: low-frequency motions of the free-falling profiler 
% (fluctuations with the scales corresponding
% to half of the instrument length) can be a source of low-frequency noise in the microstructure
% shear signal (see DOI: 10.1016/j.pocean.2006.07.003). 
% MicroCTD length = 1 m --> k_HP_cut = 0.5 cpm (or m-1)
% VMP length = 1.7 m --> k_HP_cut = 0.85 cpm (or m-1)

if strcmp(param.instrument,'VMP')
    param.CTD_T='SBT';
    param.CTD_C='SBC';
    param.CTD_Chl='FL';
    param.CTD_Turb='NTU';
    param.unit_Chl='ppb';
    param.unit_Turb='FTU';
    param.info.k_HP_cut = 0.85;
elseif strcmp(param.instrument,'microCTD') 
    param.CTD_T='JAC_T';
    param.CTD_C='JAC_C';
    param.CTD_Chl='Chlorophyll';
    param.CTD_Turb='Turbidity';
    param.unit_Chl='ppb';
    param.unit_Turb='FTU';
    param.info.k_HP_cut = 0.5;
else
    error('Wrong instrument name')
end

%% Sensor configuration
if strcmp(param.instrument,'VMP')
    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=true;
    param.config.uC1=true;
    param.config.uC2=true;
elseif strcmp(param.instrument,'microCTD')
    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;
else
    error('Wrong instrument name')
end

%% T1, T2 parameters
if param.config.T1
    param.info.peak_rem_T1 = [0,0];
    param.info.noisep_T1 = [-10.24,-0.89,param.info.fAA];
    %add some more noise
    info.noisep_T1 = param.info.noisep_T1 + [0.25,0,0];
end

if param.config.T2
    param.info.peak_rem_T2 = [0,0];
    param.info.noisep_T2 = [-10.08,-0.97,param.info.fAA];
    %add some more noise
    info.noisep_T2 = param.info.noisep_T2 + [0.25,0,0];
end
    
    

end


function [param] = load_campaign_manual(param,direction,general_data_folder)
%LOAD_CAMPAIGN_MANUAL Select the data files manually.
%
%   INPUTS:
%   param (structure): default parameters 
%   direction (str): profile direction (options: "up", "down")
%   general_data_folder (str): path to the data folder
%
%   OUTPUTS:
%   param (structure): default parameters 
%
% T. Doda, 29.11.2024

%% Open file selection dialog
[filename, data_folder] = uigetfile('*.P', 'Select a data file',general_data_folder,'MultiSelect','on');
                              
% Check if user selected a file (not canceled)
if data_folder == 0
    error('No file was selected.');
end

% Store file names in a structure without .P extension
if ischar(filename)
    filename=filename(1:strfind(lower(filename),'.p')-1);
    param.filename_list={filename};
else
    for kf=1:length(filename)
        filename{kf}=filename{kf}(1:strfind(lower(filename{kf}),'.p')-1);
    end
    param.filename_list=filename;
end

%param.offset_P=; % Pressure offset (coef 0) if not specified in the configuration file
%param.S_sh1=; % Sensitivity of the shear probe if not specified in the configuration file
%param.S_sh2=; % Sensitivity of the shear probe if not specified in the configuration file
%param.cfgfile = ''; 
param.folder = data_folder;
param.info.system = 'default';

if strcmp(direction,'up')
    param.info.pmin= 0; % Minimum depth [m]
    param.info.pmax = 30; % Maximum depth [m]
    param.info.dp = 0.5; % Bin overlap = bin interval [m]
    param.info.dpD = 1; % Bin size [m]
elseif strcmp(direction,'down')
    param.info.pmin = 1;
    param.info.pmax = 100;
    param.info.dp = 0.5;
    param.info.dpD = 1;
else
    error("Invalid direction")
end

param.info.prof_dir = direction;

%% Sensor configuration:
if strcmp(param.instrument,'VMP')
    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=true;
    param.config.uC1=true;
    param.config.uC2=true;
elseif strcmp(param.instrument,'microCTD')
    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;
else
    error('Wrong instrument name')
end

end

function [param] = load_campaign_Geneva(param,date,general_data_folder)
%LOAD_CAMPAIGN_Geneva Give parameters specific to field campaigns in Lake Geneva (microCTD).
%
%   INPUTS:
%   param (structure): default parameters 
%   date (str): date of the campaign with the format "yyyymmdd"
%   direction (str): profile direction (options: "up", "down")
%   general_data_folder (str): path to the data folder
%
%   OUTPUTS:
%   param (structure): parameters specific to the campaign
%
% T. Doda, 29.11.2024
% Modified - L.Noël du Payrat, 17.08.2026
%% Values for all campaigns
param.info.system = 'Geneva';
param.instrument='microCTD';
param.info.prof_dir = 'down';
param.info.pmin = 1; % Minimum depth [m] to start profiles (used in function get_profile). It is only used to perform a first detection of the profiles; a more accurate detection is done in correct_pressure().
param.info.pmax = 100; % Maximum depth [m] of the bin-profiles (not used to detect the profiles, only velocity criterion)
param.info.dp = 0.5; % Bin overlap [m]
param.info.dpD = 1; % Bin size [m]

%% Campaign-specific values
%**************************************************************************
if strcmp(date,'20190826') % 24h experiment
    param.folder = [general_data_folder,'20190826\Level0\'];
    %param.filename_list={'VMP_005','VMP_009','VMP_012','VMP_017','VMP_018','VMP_020','VMP_023'}; % Several files can be listed here
    param.filename_list={'VMP_009','VMP_018','VMP_023'};

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = '';

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=false;
    param.config.uC2=false;
    
    param.SNname='158';
    param.info.prof_dir = 'up';
%**************************************************************************
elseif strcmp(date,'20250822_up') 
    param.folder = [general_data_folder,'20250822\Level0\'];
    param.filename_list={'DAT_046'};

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = '';

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=true;
    param.config.uC1=false;
    param.config.uC2=false;
    
    param.SNname='310';
    param.info.prof_dir = 'up';

%**************************************************************************
%**************************************************************************
% 2026 07 31
%**************************************************************************
%**************************************************************************

elseif strcmp(date,'20250822_down') 
    param.folder = [general_data_folder,'20250822\Level0\'];
    param.filename_list={'DAT_047'};

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = '';

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=true;
    param.config.uC1=false;
    param.config.uC2=false;
    
    param.SNname='310';
    param.info.prof_dir = 'down';
%**************************************************************************
%**************************************************************************
% 2026 0731
%**************************************************************************
%**************************************************************************

elseif strcmp(date,'20260731_DAT_005_D') 
    param.folder = fullfile(general_data_folder,'20260731', 'Level0');
    param.filename_list={'DAT_005'};

    param.logbook = 'Logbook_20260731' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_DAT_005'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=true;
    param.config.uC1=false;
    param.config.uC2=false;
    
    param.SNname='310';
    param.info.prof_dir = 'down';
    %**************************************************************************


elseif strcmp(date,'20260731_DAT_006_U') 
    param.folder = fullfile(general_data_folder,'20260731', 'Level0');
    param.filename_list={'DAT_006'};

    param.logbook = 'Logbook_20260731' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_DAT_006'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=true;
    param.config.uC1=false;
    param.config.uC2=false;
    
    param.SNname='310';
    param.info.prof_dir = 'up';


%**************************************************************************
%**************************************************************************
% 2026 08 05
%**************************************************************************
%**************************************************************************

elseif strcmp(date,'20260805_down_group1') 
    param.folder = fullfile(general_data_folder,'20260805', 'Level0');
    param.filename_list={'DAT_008'};

    param.logbook = 'Logbook_20260805' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_DAT_008'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=true;
    param.config.uC1=false;
    param.config.uC2=false;
    
    param.SNname='310';
    param.info.prof_dir = 'down';
    %**************************************************************************


elseif strcmp(date,'20260805_down_group2') 
    param.folder = fullfile(general_data_folder,'20260805', 'Level0');
    param.filename_list={'DAT_009'};

    param.logbook = 'Logbook_20260805' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_DAT_009'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=true;
    param.config.uC1=false;
    param.config.uC2=false;
    
    param.SNname='310';
    param.info.prof_dir = 'down';


%**************************************************************************
%**************************************************************************
% 24hrs, 12 13 august 2026

% profiles UP: SETUP_UP
% profiles down: SETUP_DOWN
%**************************************************************************
%**************************************************************************

elseif strcmp(date,'2026081213_DAT_020_D') 
    param.folder = fullfile(general_data_folder,'2026081213', 'Level0');
    param.filename_list={'DAT_020'};

    param.logbook = 'Logbook_2026081213' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_DOWN'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'down';
    param.atm_press_method= 'offset';


    %**************************************************************************

elseif strcmp(date,'2026081213_DAT_023_U') 
    param.folder = fullfile(general_data_folder,'2026081213', 'Level0');
    param.filename_list={'DAT_023'};

    param.logbook = 'Logbook_2026081213' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_UP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';


    %**************************************************************************

elseif strcmp(date,'2026081213_DAT_024_U') 
    param.folder = fullfile(general_data_folder,'2026081213', 'Level0');
    param.filename_list={'DAT_024'};

    param.logbook = 'Logbook_2026081213' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_UP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';


    %**************************************************************************
elseif strcmp(date,'2026081213_DAT_026_U') 
    param.folder = fullfile(general_data_folder,'2026081213', 'Level0');
    param.filename_list={'DAT_026'};

    param.logbook = 'Logbook_2026081213' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_UP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';


    %**************************************************************************
elseif strcmp(date,'2026081213_DAT_027_U') 
    param.folder = fullfile(general_data_folder,'2026081213', 'Level0');
    param.filename_list={'DAT_027'};

    param.logbook = 'Logbook_2026081213' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_UP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';


    %**************************************************************************

elseif strcmp(date,'2026081213_DAT_028_U') 
    param.folder = fullfile(general_data_folder,'2026081213', 'Level0');
    param.filename_list={'DAT_028'};

    param.logbook = 'Logbook_2026081213' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_UP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';


    %**************************************************************************

elseif strcmp(date,'2026081213_DAT_029_U') 
    param.folder = fullfile(general_data_folder,'2026081213', 'Level0');
    param.filename_list={'DAT_029'};

    param.logbook = 'Logbook_2026081213' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_UP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';


    %**************************************************************************


elseif strcmp(date,'2026081213_DAT_030_D') 
    param.folder = fullfile(general_data_folder,'2026081213', 'Level0');
    param.filename_list={'DAT_030'};

    param.logbook = 'Logbook_2026081213' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_DOWN'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'down';
    param.atm_press_method= 'offset';


    %**************************************************************************

elseif strcmp(date,'2026081213_DAT_031_D') 
    param.folder = fullfile(general_data_folder,'2026081213', 'Level0');
    param.filename_list={'DAT_031'};

    param.logbook = 'Logbook_2026081213' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_DOWN'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'down';
    param.atm_press_method= 'offset';


    %**************************************************************************

elseif strcmp(date,'2026081213_DAT_032_D') 
    param.folder = fullfile(general_data_folder,'2026081213', 'Level0');
    param.filename_list={'DAT_032'};

    param.logbook = 'Logbook_2026081213' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_DOWN'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'down';
    param.atm_press_method= 'offset';


    %**************************************************************************

elseif strcmp(date,'2026081213_DAT_033_U') 
    param.folder = fullfile(general_data_folder,'2026081213', 'Level0');
    param.filename_list={'DAT_033'};

    param.logbook = 'Logbook_2026081213' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_UP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';

    %**************************************************************************

elseif strcmp(date,'2026081213_DAT_034_U') 
    param.folder = fullfile(general_data_folder,'2026081213', 'Level0');
    param.filename_list={'DAT_034'};

    param.logbook = 'Logbook_2026081213' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_UP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';

    %**************************************************************************

elseif strcmp(date,'2026081213_DAT_035_D') 
    param.folder = fullfile(general_data_folder,'2026081213', 'Level0');
    param.filename_list={'DAT_035'};

    param.logbook = 'Logbook_2026081213' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_DOWN'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'down';
    param.atm_press_method= 'offset';
%**************************************************************************
%**************************************************************************
% 20260819, morning with easterly wind, only down
%**************************************************************************
%**************************************************************************

elseif strcmp(date,'20260819_DAT_036_D') 
    param.folder = fullfile(general_data_folder,'20260819', 'Level0');
    param.filename_list={'DAT_036'};

    param.logbook = 'Logbook_20260819' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP_DOWN'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'down';
    param.atm_press_method= 'offset';

%**************************************************************************
%**************************************************************************
% 2026082526
%**************************************************************************
%**************************************************************************
elseif strcmp(date,'2026082526_DAT_039_U') 
    param.folder = fullfile(general_data_folder,'2026082526', 'Level0');
    param.filename_list={'DAT_039'};

    param.logbook = 'Logbook_2026082526' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';

%**************************************************************************
%**************************************************************************
elseif strcmp(date,'2026082526_DAT_040_U') 
    param.folder = fullfile(general_data_folder,'2026082526', 'Level0');
    param.filename_list={'DAT_040'};

    param.logbook = 'Logbook_2026082526' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';

%**************************************************************************
%**************************************************************************
elseif strcmp(date,'2026082526_DAT_041_U') 
    param.folder = fullfile(general_data_folder,'2026082526', 'Level0');
    param.filename_list={'DAT_041'};

    param.logbook = 'Logbook_2026082526' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';

%**************************************************************************
%**************************************************************************
elseif strcmp(date,'2026082526_DAT_042_U') 
    param.folder = fullfile(general_data_folder,'2026082526', 'Level0');
    param.filename_list={'DAT_042'};

    param.logbook = 'Logbook_2026082526' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';

%**************************************************************************
%**************************************************************************
elseif strcmp(date,'2026082526_DAT_043_U') 
    param.folder = fullfile(general_data_folder,'2026082526', 'Level0');
    param.filename_list={'DAT_043'};

    param.logbook = 'Logbook_2026082526' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';

%**************************************************************************
%**************************************************************************
elseif strcmp(date,'2026082526_DAT_044_U') 
    param.folder = fullfile(general_data_folder,'2026082526', 'Level0');
    param.filename_list={'DAT_044'};

    param.logbook = 'Logbook_2026082526' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';

%**************************************************************************
%**************************************************************************
elseif strcmp(date,'2026082526_DAT_045_U') 
    param.folder = fullfile(general_data_folder,'2026082526', 'Level0');
    param.filename_list={'DAT_045'};

    param.logbook = 'Logbook_2026082526' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';

%**************************************************************************
%**************************************************************************
elseif strcmp(date,'2026082526_DAT_046_U') 
    param.folder = fullfile(general_data_folder,'2026082526', 'Level0');
    param.filename_list={'DAT_046'};

    param.logbook = 'Logbook_2026082526' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';

%**************************************************************************
%**************************************************************************

%**** 14 octobre 2026 - Louise Noël du Payrat

%**************************************************************************
%**************************************************************************
%
elseif strcmp(date,'20261014_DAT_053_U') 
    param.folder = fullfile(general_data_folder,'20261014', 'Level0');
    param.filename_list={'DAT_053'};

    param.logbook = 'Logbook_20261014' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';

%**************************************************************************
%**************************************************************************

elseif strcmp(date,'20261014_DAT_054_U') 
    param.folder = fullfile(general_data_folder,'20261014', 'Level0');
    param.filename_list={'DAT_054'};

    param.logbook = 'Logbook_20261014' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'up';
    param.atm_press_method= 'cond';
%**************************************************************************
%**************************************************************************

%**** 27 octobre 2026 - Louise Noël du Payrat

%**************************************************************************
%**************************************************************************
%
elseif strcmp(date,'20261027_DAT_057_U') 
    param.folder = fullfile(general_data_folder,'20261027', 'Level0');
    param.filename_list={'DAT_057'};

    param.logbook = 'Logbook_20261027' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'down';
    param.atm_press_method= 'offset';

%**************************************************************************
%**************************************************************************

elseif strcmp(date,'20261027_DAT_058_U') 
    param.folder = fullfile(general_data_folder,'20261027', 'Level0');
    param.filename_list={'DAT_058'};

    param.logbook = 'Logbook_20261027' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'down';
    param.atm_press_method= 'offset';

%**************************************************************************
%**************************************************************************

%**** 5 Novembre 2026 - Louise Noël du Payrat

%**************************************************************************
%**************************************************************************
%
elseif strcmp(date,'20261105_DAT_060_U') 
    param.folder = fullfile(general_data_folder,'20261105', 'Level0');
    param.filename_list={'DAT_060'};

    param.logbook = 'Logbook_20261105' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'down';
    param.atm_press_method= 'offset';

%**************************************************************************
%**************************************************************************
%
elseif strcmp(date,'20261105_DAT_061_U') 
    param.folder = fullfile(general_data_folder,'20261105', 'Level0');
    param.filename_list={'DAT_061'};

    param.logbook = 'Logbook_20261105' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'down';
    param.atm_press_method= 'offset';

%**************************************************************************
%**************************************************************************
%
elseif strcmp(date,'20261105_DAT_062_U') 
    param.folder = fullfile(general_data_folder,'20261105', 'Level0');
    param.filename_list={'DAT_062'};

    param.logbook = 'Logbook_20261105' ;

    % Set P offset and sh probe sensitivity
    % param.offset_P=-0.33;
    % Use shear sensitivities specified in config file: 
    param.cfgfile = 'SETUP'; % without the extension .cfg

    param.config.T1=true;
    param.config.T2=true;
    param.config.S1=true;
    param.config.S2=false;
    param.config.uC1=true;
    param.config.uC2=false;

    param.SNname='310';
    param.info.prof_dir = 'down';
    param.atm_press_method= 'offset';
%**************************************************************************
%**************************************************************************


end

end

