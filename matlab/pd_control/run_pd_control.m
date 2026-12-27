function run_pd_control()
%% MAIN SCRIPT: PD Control Design and Performance Analysis
%
% Author: Dominic J. D'Aquin
% Description:
%   Headless entry point (no GUI interaction). Run from this folder:
%       matlab -batch "run_pd_control"
%   It includes five sections:
%      [1] Parameters (pd_params.m - the ONLY file to edit).
%      [2] Symbolic closed-loop transfer functions.
%      [3] Root-locus plots for all six gains.
%      [4] Gain selection + tf step check, Simulink unit steps.
%      [5] Simulink disturbance responses (disturbance pulse).
%   All outputs go to ./out (relative path).
%
% Conventions (IMPORTANT): psi = roll (x), theta = pitch (y), phi = yaw (z).
% Units: SI throughout (m, s, kg, kg*m^2, rad, N*m).

   close all;  format long g;
   here = fileparts(mfilename('fullpath'));
   if ~isempty(here), cd(here); end
   outdir = 'out';
   if ~exist(outdir,'dir'), mkdir(outdir); end
   diary(fullfile(outdir,'run_log.txt'));  diary on;
   cleanup = onCleanup(@() diary('off'));
   set(groot,'defaultFigureVisible','off');

   fprintf('\n=============================================================\n');
   fprintf('     PD CONTROL DESIGN & PERFORMANCE          \n');
   fprintf('=============================================================\n');
   fprintf('MATLAB %s\n', version);
   need = {'Control System Toolbox','Symbolic Math Toolbox','Simulink'};
   v = ver;  have = {v.Name};
   for k = 1:numel(need)
      assert(any(strcmp(have, need{k})), 'Missing required product: %s', need{k});
   end

   %% [1] PARAMETERS
   P = pd_params();
   g = pd_gain_values(P);
   fprintf('\n--- [1] Parameters ---\n');
   fprintf('Orbital rate n           : %.12e rad/s\n', P.n);
   fprintf('Inertia [roll pitch yaw] : [%g, %g, %g] kg*m^2\n', P.Iroll, P.Ipitch, P.Iyaw);
   fprintf('k1..k5                   : %s\n', mat2str([P.k1 P.k2 P.k3 P.k4 P.k5], 10));
   fprintf('Gains kpr kdr kpp kdp kpy kdy : %s\n', mat2str([g.kpr g.kdr g.kpp g.kdp g.kpy g.kdy], 6));

   %% [2] CLOSED-LOOP TRANSFER FUNCTIONS
   fprintf('\n--- [2] Closed-loop transfer functions ---\n');
   R = pd_closed_loop_tf(P, outdir);
   disp(R.tf.T);  disp(R.tf.Tp);
   fprintf('CL roll-yaw poles : %s\n', mat2str(R.num.poles_rollyaw.', 6));
   fprintf('CL pitch poles    : %s\n', mat2str(R.num.poles_pitch.', 6));
   assert(all(real(R.num.poles_rollyaw) < 0) && all(real(R.num.poles_pitch) < 0), ...
       'Closed loop is not asymptotically stable.');

   %% [3] ROOT LOCUS
   fprintf('\n--- [3] Root-locus plots ---\n');
   RL = pd_root_locus(P, R, outdir);

   %% [4] STEP PERFORMANCE
   fprintf('\n--- [4] Step performance (tf check, then SIMULINK) ---\n');
   S_tf = pd_step_tf(P, R, outdir);
   mdl  = build_pd_model(P, outdir);
   SIM  = pd_simulink_runs(P, mdl, outdir);

   %% [5] SAVE
   save(fullfile(outdir,'pd_control_results.mat'), 'P', 'g', 'R', 'RL', 'S_tf', 'SIM');
   close_system(mdl, 0);
   fprintf('\nAll outputs written to ./%s\n', outdir);
   fprintf('PASS: PD control run complete.\n');
end
