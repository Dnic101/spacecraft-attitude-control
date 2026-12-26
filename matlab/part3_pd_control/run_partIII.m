function run_partIII()
%% MAIN SCRIPT: AE 434 - Project Part III, Control Design and Performance Analysis
%
% Author: Dominic J. D'Aquin
% Description:
%   Headless entry point (no GUI interaction). Run from this folder:
%       matlab -batch "run_partIII"
%   It includes five sections:
%      [1] Parameters (partIII_params.m - the ONLY file to edit).
%      [2] Task 1: symbolic closed-loop transfer functions.
%      [3] Task 2: root-locus plots for all six gains.
%      [4] Task 3: gain selection + tf step check, Simulink unit steps.
%      [5] Task 4: Simulink disturbance responses (Part II pulse).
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
   fprintf('     AE 434: PART III - CONTROL DESIGN & PERFORMANCE          \n');
   fprintf('=============================================================\n');
   fprintf('MATLAB %s\n', version);
   need = {'Control System Toolbox','Symbolic Math Toolbox','Simulink'};
   v = ver;  have = {v.Name};
   for k = 1:numel(need)
      assert(any(strcmp(have, need{k})), 'Missing required product: %s', need{k});
   end

   %% [1] PARAMETERS
   P = partIII_params();
   g = partIII_gain_values(P);
   fprintf('\n--- [1] Parameters ---\n');
   fprintf('Orbital rate n           : %.12e rad/s\n', P.n);
   fprintf('Inertia [roll pitch yaw] : [%g, %g, %g] kg*m^2\n', P.Iroll, P.Ipitch, P.Iyaw);
   fprintf('k1..k5                   : %s\n', mat2str([P.k1 P.k2 P.k3 P.k4 P.k5], 10));
   fprintf('Gains kpr kdr kpp kdp kpy kdy : %s\n', mat2str([g.kpr g.kdr g.kpp g.kdp g.kpy g.kdy], 6));

   %% [2] TASK 1
   fprintf('\n--- [2] Task 1: Closed-loop transfer functions ---\n');
   R = partIII_cltf(P, outdir);
   disp(R.tf.T);  disp(R.tf.Tp);
   fprintf('CL roll-yaw poles : %s\n', mat2str(R.num.poles_rollyaw.', 6));
   fprintf('CL pitch poles    : %s\n', mat2str(R.num.poles_pitch.', 6));
   assert(all(real(R.num.poles_rollyaw) < 0) && all(real(R.num.poles_pitch) < 0), ...
       'Closed loop is not asymptotically stable.');

   %% [3] TASK 2
   fprintf('\n--- [3] Task 2: Root-locus plots ---\n');
   RL = partIII_rlocus(P, R, outdir);

   %% [4] TASK 3
   fprintf('\n--- [4] Task 3: Step performance (tf check, then SIMULINK) ---\n');
   S_tf = partIII_step_tf(P, R, outdir);
   mdl  = build_partIII_model(P, outdir);
   SIM  = partIII_simulink_runs(P, mdl, outdir);

   %% [5] SAVE
   save(fullfile(outdir,'partIII_results.mat'), 'P', 'g', 'R', 'RL', 'S_tf', 'SIM');
   close_system(mdl, 0);
   fprintf('\nAll outputs written to ./%s\n', outdir);
   fprintf('PASS: Part III run complete.\n');
end
