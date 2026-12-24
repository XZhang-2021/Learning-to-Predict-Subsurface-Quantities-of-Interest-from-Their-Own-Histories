%% solve for Quarter five-spot with compressible flow
%  \farc{\partial(\phi \rho)}{\partial t} + \nabla \cdot (\rho v) = q,
%  v = -K/\mu (\nabla p -g\rho \nabla z)

% Original name (modified on 03/20/2026, for codes management): single_phase2D_heter.m

clear all;
close all;

addpath(genpath('../mrst-2025a'));
run startup
% Add modules
mrstModule add ad-core ad-blackoil


load('/Users/xuqizhang/Library/CloudStorage/Box-Box/Data/Q5Spots/randomField/kmap_ix32_iz32_n20000_med2_pop1_nu100/kmap_32x32x20000.mat','kmap_3d');
n_step = 20000;
% q_inj = 100 + 100 *rand(n_step,1); % random injection rate [100, 200]

% repeats = 50;
% q_inj = -1e-3 + 5e-3*rand(n_step,10*repeats); % random injection rate [-1*10^{-3}, 4*10^{-3}]

q_inj = 100 + zeros(n_step,1); % constant injection rate [100]
q_prod = zeros(n_step,100);

for n = 1:n_step
    perm = kmap_3d(:,:,n);
    inj_rate = q_inj(n) * meter^3/day;  
    [G, rock,schedule, ws,states] = simulate_single_phase_2D(perm,inj_rate);
    filename = sprintf('/Users/xuqizhang/Library/CloudStorage/Box-Box/Data/Q5Spots/dataHeter/case_20k_ConstantInj100_0410/states_%d.mat', n);
    save(filename, "states","ws");
    for i = 1:numel(ws)
        for j = 1:numel(ws{i})
            if strcmp(ws{i}(j).name, 'Producer')
                q_prod(n,i) = ws{i}(j).qWs;
            end
        end
    end
end
save('/Users/xuqizhang/Library/CloudStorage/Box-Box/Data/Q5Spots/dataHeter/case_20k_ConstantInj100_0410/QoI.mat','kmap_3d','q_inj','q_prod');


figure;
plotCellData(G, rock.perm);
title('permeability');
axis equal tight; colorbar;

% Plot final pressure
figure;
plotCellData(G, states{end}.pressure);
title('Final Pressure with Wells');
axis equal tight; colorbar;

% Extract injection/production rate over time
prod_rates = zeros(numel(ws), 1);
inj_rates = zeros(numel(ws), 1);
for i = 1:numel(ws)
    for j = 1:numel(ws{i})
        if strcmp(ws{i}(j).name, 'Injector')
            inj_rates(i) = ws{i}(j).qWs;
        end
        if strcmp(ws{i}(j).name, 'Producer')
            prod_rates(i) = ws{i}(j).qWs;
        end
    end
end
% Plot injection rate
figure;
plot(cumsum(schedule.step.val)/day, inj_rates * day);
xlabel('Time [days]');
ylabel('Injection Rate [m^3/day]');
title('SW Producer Water Rate');
grid on;


% Plot production rate
figure;
plot(cumsum(schedule.step.val)/day, prod_rates * day);
xlabel('Time [days]');
ylabel('Production Rate [m^3/day]');
title('NE Producer Water Rate');
grid on;




function [G, rock,schedule, ws,states] = simulate_single_phase_2D(perm,inj_rate)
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
    W = [];
    % Injector at SW corner (cell 1) with specified rate (input)
    W = addWell(W, G, rock, 1, 'Type', 'rate', ...
                     'Val', inj_rate, ...
                     'Name', 'Injector', ...
                     'Sign', 1, ...
                     'comp_i', [1]);
    
    % % Injector at SW corner (cell 1) with BHP control
    % inj_bhp = 110 * barsa;   % bottom-hole pressure
    % W = addWell(W, G, rock, 1, 'Type', 'bhp', ...
    %                  'Val', inj_bhp, ...
    %                  'Name', 'Injector', ...
    %                  'Sign', 1, ...
    %                  'comp_i', [1]);
    
    
    % Producer at NE corner (last cell) with BHP control
    prod_bhp = 90 * barsa;  % bottom-hole pressure
    W = addWell(W, G, rock, G.cells.num, 'Type', 'bhp', ...
                     'Val', prod_bhp, ...
                     'Name', 'Producer', ...
                     'Sign', -1, ...
                     'comp_i', [1]);
    
    % Set schedule
    T = 30 * day;
    dt = repmat(T / 100, 100, 1);  % 100 uniform timesteps
    schedule = simpleSchedule(dt, 'W', W);
    
    % Simulate
    [ws, states, reports] = simulateScheduleAD(state0, model, schedule);
end




