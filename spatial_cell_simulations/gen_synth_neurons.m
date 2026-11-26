function [trajectory, cells] = gen_synth_neurons(nhpc, ngrid, nhd, nnoise, opts)
% gen_synth_neurons Simulates animal trajectory and spatial cells in an arbitrary environment
%
% Generates a realistic, obstacle-aware exploratory trajectory inside an arbitrary 
% 2D binary environment matrix using gen_random_walk (or accepts a precomputed 
% trajectory), along with synthetic spike data for place cells (2D Gaussians), 
% grid cells (oscillatory interference model), head direction cells (von Mises 
% tuning), and non-spatial overdispersed noise cells. Spike times are sampled via 
% an inhomogeneous Poisson process tied to the simulated trajectory.
%
% USAGE
%
% [trajectory, cells] = gen_synth_neurons(nhpc, ngrid, nhd) process with default settings
%
% [trajectory, cells] = gen_synth_neurons(nhpc, ngrid, nhd, nnoise) include noise cells
%
% [trajectory, cells] = gen_synth_neurons(__, Name, Value) process with Name-Value pairs
%
% INPUT
%
% 'nhpc'      - Scalar, non-negative integer that specifies the number of Place Cells 
%               to generate.
%               Default value is 1.
%
% 'ngrid'     - Scalar, non-negative integer that specifies the number of Grid Cells 
%               to generate.
%               Default value is 1.
%
% 'nhd'       - Scalar, non-negative integer that specifies the number of Head Direction 
%               Cells to generate.
%               Default value is 1.
%
% 'nnoise'    - Scalar, non-negative integer that specifies the number of Noise Cells 
%               to generate.
%               Default value is 0.
%
% 'emap'      - (Name-Value) Logical matrix defining the environment geometry, where 
%               true = walkable space and false = walls/obstacles (1 pixel = 1 cm).
%               Default value is a 128x128 square (126x126 interior + 1-pixel wall).
%
% 'duration'  - (Name-Value) Scalar, positive double that specifies the total session 
%               time passed to gen_random_walk (converted to minutes internally).
%               Units are in seconds.
%               Default value is 600.
%
% 'walk_opts' - (Name-Value) 1xM cell array of additional Name-Value pairs forwarded 
%               directly to gen_random_walk (e.g., {'smoo', 4, 'central_attraction', 0}).
%               Default value is {}.
%
% 'trajectory'- (Name-Value) Precomputed trajectory struct returned by gen_random_walk.
%               If provided, skips trajectory generation and simulates neurons directly 
%               on the supplied walk.
%               Default value is struct().
%
% 'plot'      - (Name-Value) Scalar logical that specifies whether to plot the first 
%               cell of each generated type.
%               Default value is false.
%
% 'hpc_fields'     - (Name-Value) 1x2 double, [min max] number of place fields allowed.
%                    Default value is [1 2].
%
% 'hpc_widths'     - (Name-Value) 1x2 double, [min max] place field width (SD) in cm.
%                    Default value is [8 18].
%
% 'grid_spacing'   - (Name-Value) 1x2 double, [min max] grid field spacing in cm.
%                    Default value is [30 80].
%
% 'grid_max_angle' - (Name-Value) Scalar double, max grid orientation from x-axis in radians.
%                    Default value is pi/3 (60 degrees).
%
% 'hd_widths'      - (Name-Value) 1x2 double, [min max] von Mises kappa concentration 
%                    for head direction tuning width.
%                    Default value is [2 6].
%
% 'noise_level'    - (Name-Value) Scalar, non-negative double specifying the proportion 
%                    of expected signal spikes to add uniformly as background noise 
%                    across the session. A value of 1 adds an equal number of noise 
%                    spikes as expected signal spikes.
%                    Default value is 0.
%
% 'overdispersion' - (Name-Value) Scalar double between 0 and 1 specifying the magnitude 
%                    of a 1.5 Hz sinusoidal modulation applied to the instantaneous 
%                    firing rate to simulate trial-by-trial field dropout.
%                    Default value is 0.
%
% OUTPUT
%
% 'trajectory' - Structure returned by gen_random_walk containing fields:
%                't' (s), 'x' (cm), 'y' (cm), 'v' (cm/s), 'raw_x', 'raw_y', 
%                'hd' (degrees), 'config', 'srate' (Hz), plus 'epoly' (outer boundary 
%                polygon [x, y] extracted from emap).
%
% 'cells'      - Structure containing sub-structures 'PC', 'Grid', 'HD', and 'Noise'. 
%                Each element contains spike times ('t'), spike sample indices ('sindx'), 
%                spike locations ('x', 'y'), spike heading ('hd' in degrees, for HD cells), 
%                and ground-truth 'params' used to generate the synthetic neuron.
%
% NOTES
% 1. Trajectory generation is delegated to gen_random_walk, which runs at 50 Hz and 
%    outputs head direction in degrees with NaN endpoints. HD firing rates handle 
%    these NaN endpoints safely by assigning zero spike probability at NaN samples.
%
% 2. Place field centers are constrained strictly to walkable pixels in emap.
%
% 3. Ground-truth parameters (e.g., grid spacing, field widths, preferred directions) 
%    are drawn from random uniform distributions for each individual cell.
%
% EXAMPLE
% 
% % Simulate 5 Place, 3 Grid, 2 HD, and 1 Noise cell in a divided square with a doorway
% emap = padarray(ones(126, 'logical'), [1 1], false, 'both');
% emap(:, 63:66) = false;
% emap(58:70, 63:66) = true;
% [traj, pop] = gen_synth_neurons(5, 3, 2, 1, 'emap', emap, 'duration', 600, ...
%     'walk_opts', {'smoo', 4, 'central_attraction', 0}, 'plot', true);
% 
% SEE ALSO gen_random_walk

% HISTORY
%
% version 2.0.0, Release 19/11/26 Integrated gen_random_walk trajectory struct and emap support
% version 1.2.0, Release 15/10/26 Added noise cell type and comments for clarity
% version 1.1.0, Release 15/10/26 Added noise_level and overdispersion parameters
% version 1.0.0, Release 08/05/26 Initial release
%
% AUTHOR 
% Roddy Grieves
% University of Glasgow, Sir James Black Building
% Memory and Place Systems (MAPS) lab
% roddy.grieves@glasgow.ac.uk
% Copyright 2026 Roddy Grieves

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% INPUTS
%%%%%%%%%%%%%%%% ARGUMENT CHECK
    arguments
        nhpc (1,1) double {mustBeNonnegative, mustBeInteger} = 1
        ngrid (1,1) double {mustBeNonnegative, mustBeInteger} = 1
        nhd (1,1) double {mustBeNonnegative, mustBeInteger} = 1
        nnoise (1,1) double {mustBeNonnegative, mustBeInteger} = 0

        % environment and simulation options
        opts.emap (:,:) logical = padarray(ones(126, 'logical'), [1 1], false, 'both')
        opts.duration (1,1) double {mustBePositive} = 600      % sim duration in seconds
        opts.walk_opts (1,:) cell = {}                         % extra Name-Value args for gen_random_walk
        opts.trajectory (1,1) struct = struct()                % optional precomputed trajectory struct
        opts.plot (1,1) logical = false                        % plot first cell of each type?

        % cell limits and parameters
        opts.hpc_fields (1,2) double {mustBePositive} = [1 2]     % min, max place fields
        opts.hpc_widths (1,2) double {mustBePositive} = [8 18]    % min, max place field width (cm)
        opts.grid_spacing (1,2) double {mustBePositive} = [30 80] % min, max grid spacing (cm)
        opts.grid_max_angle (1,1) double {mustBePositive} = pi/3  % max grid orientation (rad)
        opts.hd_widths (1,2) double {mustBePositive} = [2 6]      % min, max HD kappa
        
        % noise and overdispersion parameters
        opts.noise_level (1,1) double {mustBeNonnegative} = 0     % proportion of signal spikes added as noise
        opts.overdispersion (1,1) double {mustBeInRange(opts.overdispersion, 0, 1)} = 0 % overdispersion (0 to 1)
    end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% FUNCTION BODY
%%%%%%%%%%%%%%%% Generate or Load Animal Trajectory
    if isempty(fieldnames(opts.trajectory))
        emap = opts.emap;
        trajectory = gen_random_walk('emap', emap, 'walk_length', opts.duration / 60, opts.walk_opts{:});
    else
        trajectory = opts.trajectory;
        if isfield(trajectory, 'config') && isfield(trajectory.config, 'emap')
            emap = trajectory.config.emap;
        else
            emap = opts.emap;
        end
    end

    % Unpack trajectory vectors (all Nx1 column vectors)
    t = trajectory.t(:);
    x = trajectory.x(:);
    y = trajectory.y(:);
    hd_deg = trajectory.hd(:);
    hd_rad = deg2rad(hd_deg);
    
    N = length(t);
    dt = 1 / trajectory.srate;
    actual_dur = N * dt;

    % Extract outer boundary polygon [x, y] from emap for downstream compatibility
    if ~isfield(trajectory, 'epoly')
        B = bwboundaries(emap, 'noholes');
        if ~isempty(B)
            trajectory.epoly = [B{1}(:, 2), B{1}(:, 1)];
        else
            trajectory.epoly = [];
        end
    end

    % Preallocate cell output struct arrays
    cells.PC    = struct('t', {}, 'sindx', {}, 'x', {}, 'y', {}, 'params', {});
    cells.Grid  = struct('t', {}, 'sindx', {}, 'x', {}, 'y', {}, 'params', {});
    cells.HD    = struct('t', {}, 'sindx', {}, 'x', {}, 'y', {}, 'hd', {}, 'params', {});
    cells.Noise = struct('t', {}, 'sindx', {}, 'x', {}, 'y', {}, 'params', {});

%%%%%%%%%%%%%%%% Generate Place Cells
% Place cells are modeled as 2D Gaussian tuning curves whose centers are drawn
% strictly from walkable coordinates inside emap. Multiple fields are summed,
% normalized to peak firing rate, optionally modulated by overdispersion and
% background noise, and sampled via an inhomogeneous Poisson process.
    [r_valid, c_valid] = find(emap);
    valid_coords = [c_valid, r_valid]; % [x, y] in emap coordinates

    for i = 1:nhpc
        num_fields = randi(opts.hpc_fields);
        rand_idx = randi(size(valid_coords, 1), num_fields, 1);
        centers = valid_coords(rand_idx, :);
        width = opts.hpc_widths(1) + rand() * range(opts.hpc_widths);
        max_rate = 10 + rand() * 20; % 10 to 30 Hz

        rate = zeros(N, 1);
        for f = 1:num_fields
            dist_sq = (x - centers(f, 1)).^2 + (y - centers(f, 2)).^2;
            rate = rate + exp(-dist_sq / (2 * width^2));
        end
        if max(rate) > 0
            rate = (rate / max(rate)) * max_rate;
        end

        if opts.overdispersion > 0
            rate = apply_overdispersion(rate, t, opts);
        end
        if opts.noise_level > 0
            rate = apply_noise(rate, dt, actual_dur, opts);
        end

        spikes = rand(N, 1) < (rate * dt);

        cells.PC(i).t = t(spikes);
        cells.PC(i).sindx = find(spikes);
        cells.PC(i).x = x(spikes);
        cells.PC(i).y = y(spikes);
        cells.PC(i).params = struct('centers', centers, 'width', width, ...
            'max_rate', max_rate, 'n_fields', num_fields);
    end

%%%%%%%%%%%%%%%% Generate Grid Cells
% Grid cells are modeled via spatial oscillatory interference of three 2D cosine
% gratings oriented 60 degrees apart, exponentiated to sharpen firing nodes.
    for i = 1:ngrid
        spacing = opts.grid_spacing(1) + rand() * range(opts.grid_spacing);
        orientation = rand() * opts.grid_max_angle;
        x0 = rand() * spacing;
        y0 = rand() * spacing;
        max_rate = 10 + rand() * 15; % 10 to 25 Hz

        angles = orientation + [0, pi/3, 2*pi/3];
        k = 4 * pi / (spacing * sqrt(3));
        rate = zeros(N, 1);
        for w = 1:3
            rate = rate + cos(k * (cos(angles(w)) .* (x - x0) + sin(angles(w)) .* (y - y0)));
        end
        rate = exp(rate);
        if max(rate) > 0
            rate = (rate / max(rate)) * max_rate;
        end

        if opts.overdispersion > 0
            rate = apply_overdispersion(rate, t, opts);
        end
        if opts.noise_level > 0
            rate = apply_noise(rate, dt, actual_dur, opts);
        end

        spikes = rand(N, 1) < (rate * dt);

        cells.Grid(i).t = t(spikes);
        cells.Grid(i).sindx = find(spikes);
        cells.Grid(i).x = x(spikes);
        cells.Grid(i).y = y(spikes);
        cells.Grid(i).params = struct('spacing', spacing, 'orientation', orientation, ...
            'phase', [x0, y0], 'max_rate', max_rate);
    end

%%%%%%%%%%%%%%%% Generate Head Direction Cells
% Head direction cells are modeled using a von Mises distribution parameterized
% by preferred firing direction (pref_dir) and concentration (kappa). NaN heading
% endpoints from gen_random_walk are safely clamped to zero firing probability.
    for i = 1:nhd
        pref_dir = -pi + rand() * 2 * pi; % radians in [-pi, pi]
        kappa = opts.hd_widths(1) + rand() * range(opts.hd_widths);
        max_rate = 15 + rand() * 25; % 15 to 40 Hz

        rate = exp(kappa * cos(hd_rad - pref_dir));
        rate(isnan(rate)) = 0;
        if max(rate) > 0
            rate = (rate / max(rate)) * max_rate;
        end

        if opts.overdispersion > 0
            rate = apply_overdispersion(rate, t, opts);
        end
        if opts.noise_level > 0
            rate = apply_noise(rate, dt, actual_dur, opts);
        end
        rate(isnan(hd_rad)) = 0; % ensure no spikes occur on NaN heading endpoints

        spikes = rand(N, 1) < (rate * dt);

        cells.HD(i).t = t(spikes);
        cells.HD(i).sindx = find(spikes);
        cells.HD(i).x = x(spikes);
        cells.HD(i).y = y(spikes);
        cells.HD(i).hd = hd_deg(spikes); % stored in degrees to match trajectory.hd
        cells.HD(i).params = struct('pref_dir', pref_dir, 'pref_dir_deg', rad2deg(pref_dir), ...
            'kappa', kappa, 'max_rate', max_rate);
    end

%%%%%%%%%%%%%%%% Generate Noise Cells
% Non-spatial neurons with a constant baseline rate optionally modulated by a
% 1.5 Hz sinusoidal overdispersion wave to produce temporally clumped firing.
    for i = 1:nnoise
        base_rate = 1 + rand() * 10; % 1 to 11 Hz
        rate = ones(N, 1) * base_rate;

        if opts.overdispersion > 0
            rate = apply_overdispersion(rate, t, opts);
        end
        if opts.noise_level > 0
            rate = apply_noise(rate, dt, actual_dur, opts);
        end

        spikes = rand(N, 1) < (rate * dt);

        cells.Noise(i).t = t(spikes);
        cells.Noise(i).sindx = find(spikes);
        cells.Noise(i).x = x(spikes);
        cells.Noise(i).y = y(spikes);
        cells.Noise(i).params = struct('base_rate', base_rate);
    end

%%%%%%%%%%%%%%%% Optional Plotting
    if opts.plot
        figure('Position', [100, 100, 1200, 900], 'Color', 'w');
        tiledlayout('flow', 'TileSpacing', 'tight');
        traj_color = [0.65 0.65 0.65];
        sigma_cm = 5;
        spike_size = 25;

        % Build RGB truecolor background for emap so jet colormap only affects scatter points
        bg = double(emap);
        bg_rgb = cat(3, 0.22 + 0.78*bg, 0.22 + 0.78*bg, 0.22 + 0.78*bg);

        if nhpc > 0
            nexttile;
            plot_spatial_cell(bg_rgb, x, y, cells.PC(1).x, cells.PC(1).y, ...
                traj_color, sigma_cm, spike_size);
            title(sprintf('Place Cell 1 (Gaussian Density)\noverdispersion = %.2f | noise = %.2f', ...
                opts.overdispersion, opts.noise_level));
        end

        if ngrid > 0
            nexttile;
            plot_spatial_cell(bg_rgb, x, y, cells.Grid(1).x, cells.Grid(1).y, ...
                traj_color, sigma_cm, spike_size);
            title(sprintf('Grid Cell 1 (Spacing: %.0f cm)\noverdispersion = %.2f | noise = %.2f', ...
                cells.Grid(1).params.spacing, opts.overdispersion, opts.noise_level));
        end

        if nhd > 0
            nexttile;
            edges = linspace(-pi, pi, 31);
            occupancy = histcounts(hd_rad, edges) * dt;
            spike_counts = histcounts(deg2rad(cells.HD(1).hd), edges);
            tuning = spike_counts ./ (occupancy + 1e-3);
            centers = edges(1:end-1) + diff(edges)/2;
            polarplot([centers, centers(1)], [tuning, tuning(1)], 'LineWidth', 2, 'Color', 'k');
            title(sprintf('HD Cell 1 (PFD: %.1f°)\noverdispersion = %.2f | noise = %.2f', ...
                cells.HD(1).params.pref_dir_deg, opts.overdispersion, opts.noise_level));
        end

        if nnoise > 0
            nexttile;
            plot_spatial_cell(bg_rgb, x, y, cells.Noise(1).x, cells.Noise(1).y, ...
                traj_color, sigma_cm, spike_size);
            title(sprintf('Noise Cell 1 (Random Overdispersed)\noverdispersion = %.2f | noise = %.2f', ...
                opts.overdispersion, opts.noise_level));
        end
    end
end

%%%%%%%%%%%%%%%% SUB FUNCTIONS
function rate = apply_overdispersion(rate, t, opts)
    % 1.5 Hz sine wave with a random starting phase for each cell
    od_phase = rand() * 2 * pi;
    od_signal = 1 + opts.overdispersion * sin(2 * pi * 1.5 * t + od_phase);
    rate = rate .* od_signal;
end

function rate = apply_noise(rate, dt, actual_dur, opts)
    expected_signal_spikes = sum(rate * dt, 'omitnan');
    expected_noise_spikes = expected_signal_spikes * opts.noise_level;
    baseline_rate = expected_noise_spikes / actual_dur;
    rate = rate + baseline_rate;
end

function plot_spatial_cell(bg_rgb, x, y, sx, sy, traj_color, sigma_cm, spike_size)
    ax = gca;
    image(ax, bg_rgb);
    axis(ax, 'xy', 'equal', 'tight', 'off');
    hold(ax, 'on');
    plot(ax, x, y, 'Color', traj_color, 'LineWidth', 0.75);

    if ~isempty(sx)
        if length(sx) > 1
            D_sq = pdist2([sx(:), sy(:)], [sx(:), sy(:)]).^2;
            spike_density = sum(exp(-D_sq / (2 * sigma_cm^2)), 2);
        else
            spike_density = 1;
        end
        scatter(ax, sx, sy, spike_size, spike_density, 'filled');
        colormap(ax, jet);
        colorbar(ax);
    end
end