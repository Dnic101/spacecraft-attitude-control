function SIM = partIII_simulink_runs(P, mdl, outdir)
%% TASKS 3-4: SIMULINK UNIT-STEP AND DISTURBANCE RUNS (headless)
%
% Author: Dominic J. D'Aquin
% Description:
%   Task 3: unit step on psi_ref, theta_ref, phi_ref (one at a time), d = 0.
%   Task 4: Part II pulse (0.5 N*m, 1.0-1.1 s) on roll, pitch, yaw
%           (one at a time, Part II Problem 5 cases 1-3), r = 0.
%   stepinfo is computed from the logged Simulink data.

   g = partIII_gain_values(P);
   axesList = {'Roll','Pitch','Yaw'};
   lineSpec = {'r-','b--','k-.'};
   legTxt   = {'Roll \psi','Pitch \theta','Yaw \phi'};

   %% ---------------- Task 3: unit steps ----------------
   rows = {};  STEP = struct();
   fig = figure('Visible','off','Color','w','Position',[80 80 1400 430]);
   for a = 1:3
      ref = zeros(1,3);  ref(a) = 1;
      out = RunCase(P, g, mdl, ref, [0 0 0], P.Tstep);
      [t, Y, U] = GetSignals(out);
      STEP.(axesList{a}) = struct('t',t,'Y',Y,'U',U);
      si = stepinfo(Y(:,a), t, 1, 'SettlingTimeThreshold',0.02, 'RiseTimeLimits',[0.1 0.9]);
      cross = Y(:, setdiff(1:3,a));
      rows(end+1,:) = {[axesList{a} '_step'], si.RiseTime, si.SettlingTime, si.Overshoot, ...
          si.Peak, si.PeakTime, Y(end,a), 1 - Y(end,a), max(abs(cross(:)))}; %#ok<AGROW>
      subplot(1,3,a);
      for j = 1:3, plot(t, Y(:,j), lineSpec{j}, 'LineWidth',1.4); hold on; end
      yline(1.02,':'); yline(0.98,':'); grid on;
      xlabel('Time, t (s)'); ylabel('Euler angle relative to LVLH (rad)');
      title(sprintf('Unit step on %s reference (SIMULINK)', lower(axesList{a})));
      legend(legTxt, 'Location','best');
   end
   exportgraphics(fig, fullfile(outdir,'Step_Response_Simulink.png'), 'Resolution',220);
   exportgraphics(fig, fullfile(outdir,'Step_Response_Simulink.pdf'), 'ContentType','vector');
   close(fig);
   SIM.stepinfo = cell2table(rows, 'VariableNames', {'Case','RiseTime_s','SettlingTime_s', ...
       'Overshoot_pct','Peak','PeakTime_s','FinalValue','SteadyStateError','MaxCrossAxis_rad'});
   writetable(SIM.stepinfo, fullfile(outdir,'stepinfo_simulink.csv'));
   disp(SIM.stepinfo);
   SIM.step = STEP;

   %% ---------------- Task 4: disturbance pulse ----------------
   rows = {};  DIST = struct();
   for a = 1:3
      d = zeros(1,3);  d(a) = P.d_amp;
      out = RunCase(P, g, mdl, [0 0 0], d, P.Tdist);
      [t, Y, U] = GetSignals(out);
      DIST.(axesList{a}) = struct('t',t,'Y',Y,'U',U);
      [pk, ipk] = max(abs(rad2deg(Y)), [], 1);
      OL = P.partII_peaks_deg(a,:);
      ratio = pk./OL;  ratio(OL == 0) = NaN;
      rows(end+1,:) = {[axesList{a} '_torque'], pk(1), pk(2), pk(3), t(ipk(1)), t(ipk(2)), t(ipk(3)), ...
          OL(1), OL(2), OL(3), ratio(1), ratio(2), ratio(3), ...
          max(abs(U(:,a)))}; %#ok<AGROW>

      fig = figure('Visible','off','Color','w','Position',[80 80 930 570]);
      for j = 1:3, plot(t, rad2deg(Y(:,j)), lineSpec{j}, 'LineWidth',1.4); hold on; end
      grid on; xlim([0 80]);
      xlabel('Time, t (s)'); ylabel('Euler angle relative to LVLH (deg)');
      title(sprintf('%s-Axis Disturbance Response (PD closed loop): 0.5 N m from 1.0 to 1.1 s', axesList{a}));
      legend(legTxt, 'Location','best');
      name = sprintf('Disturbance_%s_Simulink', axesList{a});
      exportgraphics(fig, fullfile(outdir,[name '.png']), 'Resolution',220);
      exportgraphics(fig, fullfile(outdir,[name '.pdf']), 'ContentType','vector');
      close(fig);
   end
   SIM.dist = cell2table(rows, 'VariableNames', {'Case','CL_max_psi_deg','CL_max_theta_deg', ...
       'CL_max_phi_deg','t_max_psi_s','t_max_theta_s','t_max_phi_s','OL_max_psi_deg', ...
       'OL_max_theta_deg','OL_max_phi_deg','ratio_psi','ratio_theta','ratio_phi','max_abs_u_Nm'});
   writetable(SIM.dist, fullfile(outdir,'disturbance_peaks_simulink.csv'));
   disp(SIM.dist);
   SIM.distData = DIST;
end

%% ========================================================================
function out = RunCase(P, g, mdl, ref, d, Tstop)
   in = Simulink.SimulationInput(mdl);
   vars = {'Iroll',P.Iroll; 'Ipitch',P.Ipitch; 'Iyaw',P.Iyaw; ...
           'k1',P.k1; 'k2',P.k2; 'k3',P.k3; 'k4',P.k4; 'k5',P.k5; ...
           'kpr',g.kpr; 'kdr',g.kdr; 'kpp',g.kpp; 'kdp',g.kdp; 'kpy',g.kpy; 'kdy',g.kdy; ...
           'Nf',P.Nf; 't_ref',P.t_ref; 't_up',P.t_up; 't_down',P.t_down; ...
           'psi_ref',ref(1); 'theta_ref',ref(2); 'phi_ref',ref(3); ...
           'd_roll',d(1); 'd_pitch',d(2); 'd_yaw',d(3); 'Tstop',Tstop};
   for k = 1:size(vars,1)
      in = in.setVariable(vars{k,1}, vars{k,2});
   end
   in = in.setModelParameter('StopTime', num2str(Tstop));
   out = sim(in);
   if ~isempty(out.ErrorMessage), error('Simulink run failed: %s', out.ErrorMessage); end
end

function [t, Y, U] = GetSignals(out)
   % Returns time, [psi theta phi] (rad) and [u_roll u_pitch u_yaw] (N*m)
   ts = out.get('psi_out');  t = ts.Time;
   Y = [squeeze(ts.Data), squeeze(out.get('theta_out').Data), squeeze(out.get('phi_out').Data)];
   U = [squeeze(out.get('u_roll_out').Data), squeeze(out.get('u_pitch_out').Data), ...
        squeeze(out.get('u_yaw_out').Data)];
end
