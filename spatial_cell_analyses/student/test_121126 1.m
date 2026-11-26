function si_saoirse_analysis
% si_saoirse_analysis Spatial information analysis
%
% This function ...
%
% USAGE
%
% si_saoirse_analysis
%
% INPUT
%
% None (self contained)
%
% OUTPUT
%
% None (generates figures)
%
% NOTES
% 1. 
%
% 2.

% HISTORY
%
% version 1.0.0, Release 13/11/26 Initial release
%
% AUTHOR 
% Saoirse Clarges

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% INPUTS
%%%%%%%%%%%%%%%% ARGUMENT CHECK
    % directories where we want to save data
    config.dir = 'Z:\Data\Student projects\2026 Saoirse';
    config.outputs = fullfile(config.dir,'outputs');
    config.overwrite_results = true; % set to true to force recreation of results table
    
    % DEFINE number of place cells and noise cells to simulate per loop
    nhpc = 100; % number of place cells, 100 for final output
    ngrid = 0; % no grid cells
    nhd = 0; % no HD cells
    nnoise = 100; % number of noise cells, 100 for final output
    
    % DEFINE session duration for get_synth_neurons
    % DEFINE trial duration for get_spatial_bootshuff
    session_duration = 600; % seconds, 600 = 10 min
    epoch_duration = 60; % seconds, 60 = 1 min
    
    % DEFINE an array of noise levels to test
    % DEFINE an array of overdispersion levels to test
    noise_level = [0 1 2 4 8 16 32]; % levels of noise, range can be expanded for final output if necessary
    overdispersion = [0 0.25 0.5 0.75 1]; % levels of overdispersion
    
    n_noiselev = numel(noise_level);    
    n_overlev = numel(overdispersion);
    
    % DEFINE a structure containing the settings we want for generating firing rate maps 
    rmset = struct();
    rmset.method = 'histogram';
    rmset.binsize = 2; % now in cm
    rmset.ssigma = 3; % now in cm 
    rmset.padding = 1;
    rmset.mindwell = 0.01;
    
    % get_spatial_bootshuff settings
    eval_types = ["observed", "shuffle", "bootstrap"];
    metrics_to_run = {'spatial', 'anova'};
    shuffle_iti = [100 100];    % shuffling iterations [bootstrap shuffle], should be changed for final output
    n_cells = nhpc + nnoise;
    total_iterations = n_noiselev * n_overlev * n_cells;    % total rows = cells at each noise and overdispersion combination

    % results table settings
    varNames = {'noise', 'overdispersion', 'cell_type', ...    % names of columns for results table 
        'si_observed', 'si_bootstrapped', 'si_z_shuffle', 'si_z_bootshuff', ...
        'F_observed', 'F_bootstrapped', 'F_z_shuffle', 'F_z_bootshuff'};
    results = array2table(NaN(total_iterations,length(varNames),'single'), ...
        'VariableNames', varNames);
    
    % CREATE a vector of trial start and end times by chopping the session duration into 60s blocks 
    epoch_starts = 0:epoch_duration:(session_duration - epoch_duration);
    epoch_ends = epoch_starts + epoch_duration;
    epoch_matrix = [epoch_starts(:) epoch_ends(:)];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% FUNCTION BODY
% only recreate the results table if it was not previously saved OR if
% the user set config.overwrite_results to true (i.e. they want to
% overwrite the results table)
    fname = fullfile(config.outputs, 'bootshuff_results.mat');

    if ~exist(fname,'file') || config.overwrite_results
        % FOR each overdispersion level (i from 1 to length of overdispersion array)
        % FOR each noise level (j from 1 to length of noise array)
        row_counter = 1;
        
        for n_idx = 1:n_noiselev
            for o_idx = 1:n_overlev
                current_noise = noise_level(n_idx);
                current_od = overdispersion(o_idx);
                fprintf('Processing OverD: %.2f, Noise: %.2f\n', current_od, current_noise);
        
                % CALL get_synth_neurons to generate Place Cells and Noise Cells
                % USING the current overdispersion(i) and noise(j) parameters 
                [traj, cells] = get_synth_neurons(nhpc, ngrid, nhd, nnoise, ...
                    'duration', session_duration, ...
                    'noise_level', current_noise, ...
                    'overdispersion', current_od);
        
                rmset.maplims = [min(traj.epoly,[],1,'omitmissing'), ...
                    max(traj.epoly,[],1,'omitmissing')];
        
                for cc = 1:2    % place cells = 1, noise cells = 2
                    if cc == 1
                        n_cells_now = nhpc;
                    elseif cc == 2
                        n_cells_now = nnoise;
                    end
        
                    for c_idx = 1:n_cells_now
                        if cc == 1
                            spt_now = cells.PC(c_idx).t;
                        elseif cc == 2
                            spt_now = cells.Noise(c_idx).t;
                        end
                        
                    % FOR each generated Place Cell: 
                    % CALL get_spatial_bootshuff
                    [res, ~] = get_spatial_bootshuff(traj.x(:), traj.y(:), traj.t(:), rmset, ... 
                        'spt', spt_now, ...
                        'scores', metrics_to_run, ...
                        'trial', epoch_matrix, ...
                        'eval_type', eval_types, ...
                        'iti', shuffle_iti);
        
                    res_si_row = find(ismember(res.Properties.RowNames,'XY_si_spike'));
                    res_F_row = find(ismember(res.Properties.RowNames,'ANOVA_F'));
                    res_Fp_row = find(ismember(res.Properties.RowNames,'ANOVA_p'));
        
                    results.noise(row_counter,1) = current_noise;
                    results.overdispersion(row_counter,1) = current_od;
                    results.cell_type(row_counter,1) = cc;    % 1 for place, 2 for noise cells
        
                    results.si_observed(row_counter,1) = res.Observed(res_si_row); 
                    results.si_bootstrapped(row_counter,1) = res.Boot_mean(res_si_row); 
                    results.si_z_shuffle(row_counter,1) = res.z_score_obs(res_si_row); 
                    results.si_z_bootshuff(row_counter,1) = res.z_score(res_si_row); 
                    results.F_observed(row_counter,1) = res.Observed(res_F_row);
                    results.Fp_observed(row_counter,1) = res.Observed(res_Fp_row);
                    results.F_bootstrapped(row_counter,1) = res.Boot_mean(res_F_row);
                    results.F_z_shuffle(row_counter,1) = res.z_score_obs(res_F_row);
                    results.F_z_bootshuff(row_counter,1) = res.z_score(res_F_row);
        
                    row_counter = row_counter + 1; 
                    end 
                end
            end
        end

        % Save
        disp(sprintf('\t...saving results to %s',fname));
        [~,~,~] = mkdir(config.outputs); % make folder to save data in
        save(fname, 'results', 'noise_level', 'overdispersion', '-v7.3');
        disp(sprintf('\t...main loops complete'));

    else
        % load results table for analysis
        disp(sprintf('\t...loading results from %s',fname));
        load(fname, "-mat", 'results');   
        disp(sprintf('\t...main loops complete'));
    end

%%%%%%%%%%%%%%%% ANALYSIS
% Now the results table has been created or loaded we can run our
% analyses
    figure
    tiledlayout(3,4)
    
    % spatial info
    fun_now = @(x) mean(x); % this is called an "anonymous function" - it defines which operation/function we want to apply in each loop
    val_now = results.si_observed; % we extract the column of the results table we want to analyse here
    mat_now = NaN(n_overlev, n_noiselev,2); % preallocate an empty array
    for n_idx = 1:n_noiselev % for every noise level
        for o_idx = 1:n_overlev % for every overdispersion value
            current_noise = noise_level(n_idx); % get the noise level relevant for this loop
            current_od = overdispersion(o_idx); % get the overdispersion level relevant for this loop
            current_idx = (results.noise == current_noise) & (results.overdispersion == current_od); % index into results table for this noise x overdispersion pair
            for ii = 1:2 % do this loop twice, once for place cells, once for noise cells
                mat_now(o_idx, n_idx, ii) = fun_now( val_now(current_idx & results.cell_type==ii) ); % run our anonymous function on our column of data where the noise x overdispersion values match
            end
        end
    end
    
    nmes = {'place','noise'};
    for ii = 1:2
        nexttile
        m = mat_now(:,:,ii);
        % [xx,yy] = meshgrid(noise_level, overdispersion);
        % zz = zeros(size(mat_now(:,:,ii)));
        % surf(xx, yy, zz, mat_now(:,:,ii), 'EdgeColor','none')
        imagesc(noise_level,overdispersion,m);
        view(0,90)
        xlabel('Noise Level');
        ylabel('Overdispersion');
        title(sprintf('Raw spatial Info (%s cells)',nmes{ii})); 
        clim([0 max(mat_now,[],"all",'omitmissing')])
        colorbar
        axis tight square
        % xscale('log')
    end
    
    scale_factor = 10;
    for ii = 1:2
        nexttile
        m = imresize(mat_now(:,:,ii),scale_factor,"bilinear");
        n_scaled = interp1(1:length(noise_level),noise_level,linspace(1,length(noise_level),size(m,2)));
        o_scaled = interp1(1:length(overdispersion),overdispersion,linspace(1,length(overdispersion),size(m,1)));
        % [xx,yy] = meshgrid(n_scaled, o_scaled);
        % zz = zeros(size(m));
        % surf(xx, yy, zz, m, 'EdgeColor','none')
        imagesc(n_scaled, o_scaled, m);
        view(0,90)
        xlabel('Noise Level');
        ylabel('Overdispersion');
        title(sprintf('Raw spatial Info (%s cells) upscaled',nmes{ii})); 
        clim([0 max(mat_now,[],"all",'omitmissing')])
        colorbar
        axis tight square
        % xscale('log')
    end
    
    % spatial info + shuffle
    fun_now = @(x) mean(x); % this is called an "anonymous function" - it defines which operation/function we want to apply in each loop
    val_now = results.si_z_shuffle; % we extract the column of the results table we want to analyse here
    mat_now = NaN(n_overlev, n_noiselev,2); % preallocate an empty array
    for n_idx = 1:n_noiselev % for every noise level
        for o_idx = 1:n_overlev % for every overdispersion value
            current_noise = noise_level(n_idx); % get the noise level relevant for this loop
            current_od = overdispersion(o_idx); % get the overdispersion level relevant for this loop
            current_idx = (results.noise == current_noise) & (results.overdispersion == current_od); % index into results table for this noise x overdispersion pair
            for ii = 1:2 % do this loop twice, once for place cells, once for noise cells
                mat_now(o_idx, n_idx, ii) = fun_now( val_now(current_idx & results.cell_type==ii) ); % run our anonymous function on our column of data where the noise x overdispersion values match
            end
        end
    end
    
    nmes = {'place','noise'};
    for ii = 1:2
        nexttile
        m = mat_now(:,:,ii);
        % [xx,yy] = meshgrid(noise_level, overdispersion);
        % zz = zeros(size(mat_now(:,:,ii)));
        % surf(xx, yy, zz, mat_now(:,:,ii), 'EdgeColor','none')
        imagesc(noise_level,overdispersion,m);
        view(0,90)
        xlabel('Noise Level');
        ylabel('Overdispersion');
        title(sprintf('Spatial Info + shuffle (%s cells)',nmes{ii})); 
        clim([0 max(mat_now,[],"all",'omitmissing')])
        colorbar
        axis tight square
        % xscale('log')
    end
    
    scale_factor = 10;
    for ii = 1:2
        nexttile
        m = imresize(mat_now(:,:,ii),scale_factor,"bilinear");
        n_scaled = interp1(1:length(noise_level),noise_level,linspace(1,length(noise_level),size(m,2)));
        o_scaled = interp1(1:length(overdispersion),overdispersion,linspace(1,length(overdispersion),size(m,1)));
        % [xx,yy] = meshgrid(n_scaled, o_scaled);
        % zz = zeros(size(m));
        % surf(xx, yy, zz, m, 'EdgeColor','none')
        imagesc(n_scaled, o_scaled, m);
        view(0,90)
        xlabel('Noise Level');
        ylabel('Overdispersion');
        title(sprintf('Spatial Info + shuffle (%s cells) upscaled',nmes{ii})); 
        clim([0 max(mat_now,[],"all",'omitmissing')])
        colorbar
        axis tight square
        % xscale('log')
    end
    
    % ANOVA F
    fun_now = @(x) mean(x); % this is called an "anonymous function" - it defines which operation/function we want to apply in each loop
    val_now = results.F_observed; % we extract the column of the results table we want to analyse here
    mat_now = NaN(n_overlev, n_noiselev,2); % preallocate an empty array
    for n_idx = 1:n_noiselev % for every noise level
        for o_idx = 1:n_overlev % for every overdispersion value
            current_noise = noise_level(n_idx); % get the noise level relevant for this loop
            current_od = overdispersion(o_idx); % get the overdispersion level relevant for this loop
            current_idx = (results.noise == current_noise) & (results.overdispersion == current_od); % index into results table for this noise x overdispersion pair
            for ii = 1:2 % do this loop twice, once for place cells, once for noise cells
                mat_now(o_idx, n_idx, ii) = fun_now( val_now(current_idx & results.cell_type==ii) ); % run our anonymous function on our column of data where the noise x overdispersion values match
            end
        end
    end
    
    nmes = {'place','noise'};
    for ii = 1:2
        nexttile
        m = mat_now(:,:,ii);
        % [xx,yy] = meshgrid(noise_level, overdispersion);
        % zz = zeros(size(mat_now(:,:,ii)));
        % surf(xx, yy, zz, mat_now(:,:,ii), 'EdgeColor','none')
        imagesc(noise_level,overdispersion,m);
        view(0,90)
        xlabel('Noise Level');
        ylabel('Overdispersion');
        title(sprintf('Raw F score (%s cells)',nmes{ii})); 
        clim([0 max(mat_now,[],"all",'omitmissing')])
        colorbar
        axis tight square
        % xscale('log')
    end
    
    scale_factor = 10;
    for ii = 1:2
        nexttile
        m = imresize(mat_now(:,:,ii),scale_factor,"bilinear");
        n_scaled = interp1(1:length(noise_level),noise_level,linspace(1,length(noise_level),size(m,2)));
        o_scaled = interp1(1:length(overdispersion),overdispersion,linspace(1,length(overdispersion),size(m,1)));
        % [xx,yy] = meshgrid(n_scaled, o_scaled);
        % zz = zeros(size(m));
        % surf(xx, yy, zz, m, 'EdgeColor','none')
        imagesc(n_scaled, o_scaled, m);
        view(0,90)
        xlabel('Noise Level');
        ylabel('Overdispersion');
        title(sprintf('Raw F score (%s cells) upscaled',nmes{ii})); 
        clim([0 max(mat_now,[],"all",'omitmissing')])
        colorbar
        axis tight square
        % xscale('log')
    end


keyboard






    % FN for place cells, FP for noise cells
    si_thresh = 0.25;
    z_thresh = 1.645;    % approx = p 0.05
    
    pc_data = results(results.cell_type == 1, :);
    noise_data = results(results.cell_type == 2, :);
    
    % CREATE 4 empty matrices for True Positive Rates
    % CREATE 4 empty matrices for False Positive Rates 
    fn_si_thresh_pct = NaN(n_overlev, n_noiselev);
    fn_si_shuffle_pct = NaN(n_overlev, n_noiselev);
    fn_si_bootstrap_pct = NaN(n_overlev, n_noiselev);
    % complete for ANOVA
    
    fp_si_thresh_pct = NaN(n_overlev, n_noiselev);
    fp_si_shuffle_pct = NaN(n_overlev, n_noiselev);
    fp_si_bootstrap_pct = NaN(n_overlev, n_noiselev);
    % complete for ANOVA
    
    for n_idx = 1:n_noiselev
        for o_idx = 1:n_overlev
            current_noise = noise_level(n_idx);
            current_od = overdispersion(o_idx);
            
            pc_mask = (pc_data.noise == current_noise) & (pc_data.overdispersion == current_od);
            noise_mask = (noise_data.noise == current_noise) & (noise_data.overdispersion == current_od);
    
            % DIVIDE the Place Cell counters by the total number of Place Cells
            % STORE these fractions in the False Negative matrices you made before at row i, column j
            if any(pc_mask)
                fn_si_thresh_pct(o_idx, n_idx) = sum(pc_data.si_observed(pc_mask) <= si_thresh, 'omitnan') * 100;
                fn_si_shuffle_pct(o_idx, n_idx) = sum(pc_data.si_z_shuffle(pc_mask) < z_thresh, 'omitnan') * 100;
                fn_si_bootstrap_pct(o_idx, n_idx) = sum(pc_data.si_z_bootshuff(pc_mask) < z_thresh, 'omitnan') * 100;
                % complete for ANOVA
            end
    
            % DIVIDE the Noise Cell counters by the total number of Noise Cells
            % STORE these fractions in the False Positive matrices at row i, column j
            if any(noise_mask)
                fp_si_thresh_pct(o_idx, n_idx) = mean(noise_data.si_observed(noise_mask) > si_thresh, 'omitnan') * 100;
                fp_si_shuffle_pct(o_idx, n_idx) = mean(noise_data.si_z_shuffle(noise_mask) > z_thresh, 'omitnan') * 100;
                fp_si_bootstrap_pct(o_idx, n_idx) = mean(noise_data.si_z_bootshuff(noise_mask) > z_thresh, 'omitnan') * 100;
                % complete for ANOVA
            end
        end
    end
    
    fn_si_obsTable = array2table(fn_si_thresh_pct, ...
        'VariableNames', compose('Noise_%g', noise_level), ...
        'RowNames', compose('OD_%g', overdispersion));
    
    fn_si_shuffleTable = array2table(fn_si_shuffle_pct, ...
        'VariableNames', compose('Noise_%g', noise_level), ...
        'RowNames', compose('OD_%g', overdispersion));
    
    fn_si_bootstrapTable = array2table(fn_si_bootstrap_pct, ...
        'VariableNames', compose('Noise_%g', noise_level), ...
        'RowNames', compose('OD_%g', overdispersion));
    
    % complete for ANOVA
    
    fp_si_obsTable = array2table(fp_si_thresh_pct, ...
        'VariableNames', compose('Noise_%g', noise_level), ...
        'RowNames', compose('OD_%g', overdispersion));
    
    fp_si_shuffleTable = array2table(fp_si_shuffle_pct, ...
        'VariableNames', compose('Noise_%g', noise_level), ...
        'RowNames', compose('OD_%g', overdispersion));
    
    fp_si_bootstrapTable = array2table(fp_si_bootstrap_pct, ...
        'VariableNames', compose('Noise_%g', noise_level), ...
        'RowNames', compose('OD_%g', overdispersion));
    
    % complete for ANOVA
    
    figure('Color', 'w', 'Position', [100, 100, 500, 400]);
    imagesc(noise_level, overdispersion, 100 * fn_si_thresh_pct);
    axis xy;    % flips the Y-axis so 0 is at the bottom
    colorbar;
    clim([0 1]);    % locks the colorbar limits from 0% to 100%
    xlabel('Noise Level');
    ylabel('Overdispersion');
    title('False Negative Rate (Threshold SI)');
    
    figure('Color', 'w', 'Position', [100, 100, 500, 400]);
    imagesc(noise_level, overdispersion, 100 * fn_si_shuffle_pct);
    axis xy;    % flips the Y-axis so 0 is at the bottom
    colorbar;
    clim([0 1]);    % locks the colorbar limits from 0% to 100%
    xlabel('Noise Level');
    ylabel('Overdispersion');
    title('False Negative Rate (Shuffled SI)'); 
    
    figure('Color', 'w', 'Position', [100, 100, 500, 400]);
    imagesc(noise_level, overdispersion, 100 * fn_si_bootstrap_pct);
    axis xy;    % flips the Y-axis so 0 is at the bottom
    colorbar;
    clim([0 1]);    % locks the colorbar limits from 0% to 100%
    xlabel('Noise Level');
    ylabel('Overdispersion');
    title('False Negative Rate (Bootstrapped SI)');
    
    % figure('Color', 'w', 'Position', [100, 100, 500, 400]);
    % imagesc(noise_levels, overdispersions, 100 * fn_anova_pct);
    % axis xy;    % flips the Y-axis so 0 is at the bottom
    % colorbar;
    % clim([0 1]);    % locks the colorbar limits from 0% to 100%
    % xlabel('Noise Level');
    % ylabel('Overdispersion');
    % title('False Negative Rate (ANOVA)');
    
    figure('Color', 'w', 'Position', [100, 100, 500, 400]);
    imagesc(noise_level, overdispersion, 100 * fp_si_thresh_pct);
    axis xy;    % flips the Y-axis so 0 is at the bottom
    colorbar;
    clim([0 1]);    % locks the colorbar limits from 0% to 100%
    xlabel('Noise Level');
    ylabel('Overdispersion');
    title('False Positive Rate (Threshold SI)');
    
    figure('Color', 'w', 'Position', [100, 100, 500, 400]);
    imagesc(noise_level, overdispersion, 100 * fp_si_shuffle_pct);
    axis xy;    % flips the Y-axis so 0 is at the bottom
    colorbar;
    clim([0 1]);    % locks the colorbar limits from 0% to 100%
    xlabel('Noise Level');
    ylabel('Overdispersion');
    title('False Positive Rate (Shuffled SI)');
    
    figure('Color', 'w', 'Position', [100, 100, 500, 400]);
    imagesc(noise_level, overdispersion, 100 * fp_si_bootstrap_pct);
    axis xy;    % flips the Y-axis so 0 is at the bottom
    colorbar;
    clim([0 1]);    % locks the colorbar limits from 0% to 100%
    xlabel('Noise Level');
    ylabel('Overdispersion');
    title('False Positive Rate (Bootstrapped SI)');
    
    % figure('Color', 'w', 'Position', [100, 100, 500, 400]);
    % imagesc(noise_level, overdispersion, 100 * fp_anova_pct);
    % axis xy;    % flips the Y-axis so 0 is at the bottom
    % colorbar;
    % clim([0 1]);    % locks the colorbar limits from 0% to 100%
    % xlabel('Noise Level');
    % ylabel('Overdispersion');
    % title('False Positive Rate (ANOVA)');