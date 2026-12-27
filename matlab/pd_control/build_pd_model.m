function mdl = build_pd_model(P, outdir)
%% SIMULINK MODEL BUILDER: PD-controlled coupled attitude model (no GUI needed)
%
% Author: Dominic J. D'Aquin
% Description:
%   Rebuilds the open-loop Simulink architecture programmatically and closes it with PD:
%     * Roll/Pitch/Yaw Dynamics subsystems from the open-loop model
%       (1/I gain, -k angle feedback, signed -k2*phi_dot / -k5*psi_dot rate
%       coupling inside the receiving subsystem, two cascaded integrators)
%     * Disturbance subsystems from the open-loop model (Step_Up + Step_Down)
%     * PD subsystems (parallel kp and kd paths)
%     * Disturbance added AFTER the controller, BEFORE the plant (closed-loop model)
%     * Unity negative feedback on each Euler angle
%   All numeric values are workspace variables set by Simulink.SimulationInput,
%   so the saved .slx contains no hard-coded numbers.
%   Derivative path: kd*Nf*s/(s+Nf) (filtered derivative, Nf in pd_params)
%   so that a step reference does not produce an unbounded numerical spike.

   mdl = 'gravity_gradient_pd_model';
   if bdIsLoaded(mdl), close_system(mdl, 0); end
   new_system(mdl);
   set_param(mdl, 'Solver','ode45', 'StopTime','Tstop', ...
       'RelTol',num2str(P.RelTol), 'AbsTol',num2str(P.AbsTol), ...
       'MaxStep',num2str(P.MaxStep), 'ReturnWorkspaceOutputs','on');

   axesList = {'Roll','Pitch','Yaw'};
   refVar   = {'psi_ref','theta_ref','phi_ref'};
   kpVar    = {'kpr','kpp','kpy'};
   kdVar    = {'kdr','kdp','kdy'};
   dVar     = {'d_roll','d_pitch','d_yaw'};
   outVar   = {'psi_out','theta_out','phi_out'};
   uVar     = {'u_roll_out','u_pitch_out','u_yaw_out'};

   %% ---------------- Coupled plant G(s) ----------------
   plant = [mdl '/Coupled_Plant'];
   add_block('built-in/Subsystem', plant, 'Position',[620 160 760 420]);
   AddPort(plant, 'Inport',  'u_roll',  1, [20  50 50  64]);
   AddPort(plant, 'Inport',  'u_pitch', 2, [20 200 50 214]);
   AddPort(plant, 'Inport',  'u_yaw',   3, [20 350 50 364]);
   AddPort(plant, 'Outport', 'psi',     1, [520  50 550  64]);
   AddPort(plant, 'Outport', 'theta',   2, [520 200 550 214]);
   AddPort(plant, 'Outport', 'phi',     3, [520 350 550 364]);
   % Roll: psi_ddot = u_roll/Iroll - k1*psi - k2*phi_dot   (linearized roll equation)
   AxisDynamics([plant '/Roll_Dynamics'], 'Iroll', 'k1', 'k2', 'psi', 'phi_dot', [200  30 360 110]);
   % Pitch: theta_ddot = u_pitch/Ipitch - k3*theta        (linearized pitch equation)
   AxisDynamics([plant '/Pitch_Dynamics'],'Ipitch','k3', '',   'theta', '',    [200 180 360 240]);
   % Yaw: phi_ddot = u_yaw/Iyaw - k4*phi - k5*psi_dot      (linearized yaw equation)
   AxisDynamics([plant '/Yaw_Dynamics'],  'Iyaw',  'k4', 'k5', 'phi', 'psi_dot', [200 330 360 410]);
   add_line(plant, 'u_roll/1',  'Roll_Dynamics/1');
   add_line(plant, 'u_pitch/1', 'Pitch_Dynamics/1');
   add_line(plant, 'u_yaw/1',   'Yaw_Dynamics/1');
   add_line(plant, 'Yaw_Dynamics/2',  'Roll_Dynamics/2', 'autorouting','on');  % phi_dot -> roll
   add_line(plant, 'Roll_Dynamics/2', 'Yaw_Dynamics/2',  'autorouting','on');  % psi_dot -> yaw
   add_line(plant, 'Roll_Dynamics/1',  'psi/1');
   add_line(plant, 'Pitch_Dynamics/1', 'theta/1');
   add_line(plant, 'Yaw_Dynamics/1',   'phi/1');

   %% ---------------- Three error / PD / disturbance channels ----------------
   for a = 1:3
      ax = axesList{a};  y0 = 60 + (a-1)*160;
      ref = [ax '_Reference'];  se = ['Sum_Error_' ax];  pd = ['PD_' ax];
      dist = ['Disturbance_' ax];  su = ['Sum_Torque_' ax];
      add_block('simulink/Sources/Step', [mdl '/' ref], 'Time','t_ref', ...
          'Before','0', 'After',refVar{a}, 'Position',[30 y0 70 y0+30]);
      add_block('simulink/Math Operations/Sum', [mdl '/' se], 'Inputs','+-', ...
          'Position',[120 y0 150 y0+30]);
      PDController([mdl '/' pd], kpVar{a}, kdVar{a}, [200 y0-5 320 y0+35]);
      PulseGenerator([mdl '/' dist], dVar{a}, [330 y0+60 430 y0+100]);
      add_block('simulink/Math Operations/Sum', [mdl '/' su], 'Inputs','++', ...
          'Position',[480 y0 510 y0+30]);
      add_block('simulink/Sinks/To Workspace', [mdl '/' uVar{a}], 'VariableName',uVar{a}, ...
          'SaveFormat','Timeseries', 'MaxDataPoints','inf', 'Position',[540 y0-45 620 y0-25]);
      add_block('simulink/Sinks/To Workspace', [mdl '/' outVar{a}], 'VariableName',outVar{a}, ...
          'SaveFormat','Timeseries', 'MaxDataPoints','inf', 'Position',[860 y0 940 y0+30]);
      add_line(mdl, [ref '/1'],  [se '/1']);
      add_line(mdl, [se '/1'],   [pd '/1']);
      add_line(mdl, [pd '/1'],   [su '/1']);
      add_line(mdl, [dist '/1'], [su '/2'], 'autorouting','on');
      add_line(mdl, [su '/1'],   sprintf('Coupled_Plant/%d', a), 'autorouting','on');
      add_line(mdl, [su '/1'],   [uVar{a} '/1'], 'autorouting','on');
      add_line(mdl, sprintf('Coupled_Plant/%d', a), [outVar{a} '/1'], 'autorouting','on');
      add_line(mdl, sprintf('Coupled_Plant/%d', a), [se '/2'], 'autorouting','on');  % feedback
   end
   % Scope on [psi; theta; phi] (attitude angle vector)
   add_block('simulink/Signal Routing/Mux', [mdl '/Mux_Angles'], 'Inputs','3', ...
       'Position',[860 300 865 380]);
   add_block('simulink/Sinks/Scope', [mdl '/Closed_Loop_Scope'], 'Position',[900 325 930 355]);
   for a = 1:3
      add_line(mdl, sprintf('Coupled_Plant/%d', a), sprintf('Mux_Angles/%d', a), 'autorouting','on');
   end
   add_line(mdl, 'Mux_Angles/1', 'Closed_Loop_Scope/1');

   try, Simulink.BlockDiagram.arrangeSystem(mdl); catch, end
   save_system(mdl, fullfile(outdir, [mdl '.slx']));
   addpath(fullfile(pwd, outdir));
   % Diagram exports (best effort in -batch mode)
   try
      print(['-s' mdl], '-dpng', '-r200', fullfile(outdir,'Simulink_PD_Model.png'));
      print(['-s' plant], '-dpng', '-r200', fullfile(outdir,'Simulink_Coupled_Plant.png'));
      print(['-s' mdl '/PD_Roll'], '-dpng', '-r200', fullfile(outdir,'Simulink_PD_Subsystem.png'));
      print(['-s' plant '/Roll_Dynamics'], '-dpng', '-r200', fullfile(outdir,'Simulink_Roll_Dynamics.png'));
   catch ME
      warning('Diagram export skipped: %s', ME.message);
   end
   fprintf('[Simulink] Model built and saved: %s\n', fullfile(outdir,[mdl '.slx']));
end

%% ========================================================================
%%                     BLOCK-BUILDING HELPERS
%% ========================================================================
function AddPort(sys, type, name, num, pos)
   add_block(['built-in/' type], [sys '/' name], 'Port',num2str(num), 'Position',pos);
end

function PDController(sys, kp, kd, pos)
   % PD subsystem: parallel proportional and derivative paths.
   add_block('built-in/Subsystem', sys, 'Position',pos);
   AddPort(sys, 'Inport',  'Error',          1, [20 70 50 84]);
   AddPort(sys, 'Outport', 'Control_Torque', 1, [380 70 410 84]);
   add_block('simulink/Math Operations/Gain', [sys '/kp'], 'Gain',kp, 'Position',[150 20 200 50]);
   add_block('simulink/Continuous/Transfer Fcn', [sys '/kd_Filtered_Derivative'], ...
       'Numerator',['[' kd '*Nf 0]'], 'Denominator','[1 Nf]', 'Position',[130 100 230 140]);
   add_block('simulink/Math Operations/Sum', [sys '/Sum_PD'], 'Inputs','++', 'Position',[300 62 330 92]);
   add_line(sys, 'Error/1', 'kp/1', 'autorouting','on');
   add_line(sys, 'Error/1', 'kd_Filtered_Derivative/1', 'autorouting','on');
   add_line(sys, 'kp/1', 'Sum_PD/1', 'autorouting','on');
   add_line(sys, 'kd_Filtered_Derivative/1', 'Sum_PD/2', 'autorouting','on');
   add_line(sys, 'Sum_PD/1', 'Control_Torque/1');
end

function PulseGenerator(sys, ampVar, pos)
   % Disturbance pulse: +amp step at t_up plus -amp step at t_down.
   add_block('built-in/Subsystem', sys, 'Position',pos);
   AddPort(sys, 'Outport', 'v', 1, [300 70 330 84]);
   add_block('simulink/Sources/Step', [sys '/Step_Up'], 'Time','t_up', ...
       'Before','0', 'After',ampVar, 'Position',[50 30 90 60]);
   add_block('simulink/Sources/Step', [sys '/Step_Down'], 'Time','t_down', ...
       'Before','0', 'After',['-' ampVar], 'Position',[50 100 90 130]);
   add_block('simulink/Math Operations/Sum', [sys '/Sum_Pulse'], 'Inputs','++', 'Position',[180 62 210 92]);
   add_line(sys, 'Step_Up/1',   'Sum_Pulse/1', 'autorouting','on');
   add_line(sys, 'Step_Down/1', 'Sum_Pulse/2', 'autorouting','on');
   add_line(sys, 'Sum_Pulse/1', 'v/1');
end

function AxisDynamics(sys, Ivar, kAng, kRate, ang, rateIn, pos)
   % Axis dynamics: acc = u/I - kAng*angle - kRate*(coupled rate)
   add_block('built-in/Subsystem', sys, 'Position',pos);
   AddPort(sys, 'Inport',  ['u_' ang], 1, [20 40 50 54]);
   AddPort(sys, 'Outport', ang,          1, [560 40 590 54]);
   AddPort(sys, 'Outport', [ang '_dot'], 2, [560 120 590 134]);
   add_block('simulink/Math Operations/Gain', [sys '/Inv_I'], 'Gain',['1/' Ivar], 'Position',[90 30 140 64]);
   add_block('simulink/Continuous/Integrator', [sys '/Int_' ang '_dot'], 'Position',[300 32 330 62]);
   add_block('simulink/Continuous/Integrator', [sys '/Int_' ang], 'Position',[420 32 450 62]);
   add_block('simulink/Math Operations/Gain', [sys '/Gain_' kAng], 'Gain',['-' kAng], ...
       'Orientation','left', 'Position',[300 180 350 210]);
   if isempty(kRate)
      add_block('simulink/Math Operations/Sum', [sys '/Sum_Acc'], 'Inputs','++', 'Position',[200 30 230 64]);
   else
      add_block('simulink/Math Operations/Sum', [sys '/Sum_Acc'], 'Inputs','+++', 'Position',[200 25 230 75]);
      AddPort(sys, 'Inport', rateIn, 2, [20 120 50 134]);
      add_block('simulink/Math Operations/Gain', [sys '/Gain_' kRate], 'Gain',['-' kRate], 'Position',[90 110 140 144]);
      add_line(sys, [rateIn '/1'], ['Gain_' kRate '/1']);
      add_line(sys, ['Gain_' kRate '/1'], 'Sum_Acc/3', 'autorouting','on');
   end
   add_line(sys, ['u_' ang '/1'], 'Inv_I/1');
   add_line(sys, 'Inv_I/1', 'Sum_Acc/1');
   add_line(sys, 'Sum_Acc/1', ['Int_' ang '_dot/1']);
   add_line(sys, ['Int_' ang '_dot/1'], ['Int_' ang '/1']);
   add_line(sys, ['Int_' ang '_dot/1'], [ang '_dot/1'], 'autorouting','on');
   add_line(sys, ['Int_' ang '/1'], [ang '/1']);
   add_line(sys, ['Int_' ang '/1'], ['Gain_' kAng '/1'], 'autorouting','on');
   add_line(sys, ['Gain_' kAng '/1'], 'Sum_Acc/2', 'autorouting','on');
end
