%% solve for Quarter five-spot with compressible flow
%  \farc{\partial(\phi \rho)}{\partial t} + \nabla \cdot (\rho v) = q,
%  v = -K/\mu (\nabla p -g\rho \nabla z)

% Original name (modified on 03/20/2026, for codes management): single_phase2D_heter_pattern_V2.m

clear all;
close all;

addpath(genpath('/Users/xuqizhang/Documents/MATLAB/mrst-2025a'));
run startup
% Add modules
mrstModule add ad-core ad-blackoil


load('/Users/xuqizhang/Library/CloudStorage/Box-Box/Data/Q5Spots/randomField/kmap_ix32_iz32_n20000_med2_pop1_nu100/kmap_32x32x20000.mat','kmap_3d');
n_step = 20000;
repeats = 50;
q_prod = zeros(n_step,10*repeats);
q_inj = zeros(n_step,10*repeats);

for n = 1:n_step
    perm = kmap_3d(:,:,n); 
    [G, rock,schedule, ws,states] = simulate_single_phase_2D(perm,repeats);
    filename = sprintf('/Users/xuqizhang/Library/CloudStorage/Box-Box/Data/Q5Spots/dataHeter/case_20k_Pattern50_0410/states_%d.mat', n);
    save(filename, "states","ws");
    for i = 1:numel(ws)
        for j = 1:numel(ws{i})
            if strcmp(ws{i}(j).name, 'Producer')
                q_prod(n,i) = ws{i}(j).qWs;
            end
            if strcmp(ws{i}(j).name, 'Injector')
                q_inj(n,i) = ws{i}(j).qWs;
            end
        end
    end
end
save('/Users/xuqizhang/Library/CloudStorage/Box-Box/Data/Q5Spots/dataHeter/case_20k_Pattern50_0410/QoI.mat','kmap_3d','q_inj','q_prod');

close all
figure
for i = 1:100
    plot(q_prod(i,1:100));
    hold on;
end

figure
hold on;
for i = 1:100
    plot(q_inj(i,:));
end


function [G, rock,schedule, ws,states] = simulate_single_phase_2D(perm,repeats)
    % Create grid and rock
    G = cartGrid([32, 32], [500, 500]); G = computeGeometry(G);
    rock = makeRock(G, perm(:)* milli * darcy, 0.2);
    
    % Fluid: Compressible water
    fluid = initSimpleADIFluid('phases', 'W', ...
                               'mu', [1 * centi * poise], ...
                               'rho', [1014 * kilogram/meter^3], ...
                               'c', [1e-5 / barsa]);  % compressibility
    
    % Set up model
    model = WaterModel(G, rock, fluid);
    
    % Set initial state
    state0 = initResSol(G, 100 * barsa, [1]);  % 100 bar and 100% water
    
    % Define wells
    %  --- Wells: injector BHP-controlled; producer BHP as before ---
    W = [];
    % Start with injector BHP = 108 barsa (slightly above reservoir 100 bar)
    W = addWell(W, G, rock, 1, 'Type', 'bhp', 'Val', 108*barsa, ...
                     'Name', 'Injector', 'Sign', 1, 'comp_i', 1);
    W = addWell(W, G, rock, G.cells.num, 'Type', 'bhp', 'Val', 90*barsa, ...
                     'Name', 'Producer', 'Sign', -1, 'comp_i', 1);

    % Controls:
    ctrl = repmat(struct('W', []), 3, 1); 
    % BHP low
    Wb1 = W; Wb1(1).val = 108*barsa;      ctrl(1) = struct('W', Wb1);
    % BHP high
    Wb2 = W; Wb2(1).val = 118*barsa;      ctrl(2) = struct('W', Wb2);
    % Brief rate-burst (constraint flip)
    Wr  = W;  Wr(1).type = 'rate'; Wr(1).val = 320*meter^3/day;  ctrl(3) = struct('W', Wr);

    % Schedule: [BHP low 4d | BHP high 4d | Rate burst 2d] × N
    pat = [1 1 1 1, 2 2 2 2, 3 3];
    dt_block = [repmat(1*day, [1 4]), repmat(1*day, [1 4]), repmat(1*day, [1 2])];

    controlIdx = repmat(pat, [1 repeats]);
    dt = repmat(dt_block, [1 repeats]);

    % Add small random jitter to each step duration
    % jitter = 0.15;                           % ±15% random variation
    jitter = 0;
    dt = dt .* (1 + jitter*(2*rand(size(dt))-1));
    
    % (Optional) clamp to positive times
    dt(dt < 0.1*day) = 0.1*day;
    
    % Rebuild schedule with jittered dt
    schedule = struct('step', struct('val', dt(:), 'control', controlIdx(:)), ...
                      'control', ctrl);

    % Given jittered schedule, build uniform dt while keeping control changes
    dt_jit   = schedule.step.val(:);
    ctrl_jit = schedule.step.control(:);
    t_edges  = [0; cumsum(dt_jit)];
    T        = t_edges(end);
    
    dt_out      = 1*day;                                % your uniform step
    nU          = ceil(T/dt_out);
    t_uni_edges = (0:nU)*dt_out; t_uni_edges(end) = T;  % snap last edge to T
    dt_uni      = diff(t_uni_edges).';                  % uniform (last adjusted)
    t_uni_nodes = t_uni_edges(2:end);                   % step end times
    
    % Map each uniform step end to its active control (interval index 1..nSteps)
    idx = discretize(t_uni_nodes, t_edges);             % returns 1..nSteps
    % Guard against any numeric edge cases:
    idx = max(1, min(idx, numel(ctrl_jit)));
    
    ctrl_uni = ctrl_jit(idx);

    schedule_uni = struct( ...
      'step',    struct('val', dt_uni, 'control', ctrl_uni), ...
      'control', schedule.control);
    
    [ws, states, ~] = simulateScheduleAD(state0, model, schedule_uni);
end




