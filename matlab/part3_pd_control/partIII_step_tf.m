function S = partIII_step_tf(P, R, outdir)
%% TASK 3 (check): UNIT-STEP PERFORMANCE FROM THE tf OBJECTS (ideal PD)
%   Used to cross-check the Simulink results of partIII_simulink_runs.m.
   t = (0:0.001:P.Tstep).';
   sysList = {R.tf.T(1,1), R.tf.T(2,2), R.tf.Tp};
   names   = {'psi_psiref','phi_phiref','theta_thetaref'};
   rows = cell(numel(names), 8);
   for k = 1:numel(names)
      y  = step(sysList{k}, t);
      yf = dcgain(sysList{k});
      si = stepinfo(y, t, yf, 'SettlingTimeThreshold',0.02, 'RiseTimeLimits',[0.1 0.9]);
      rows(k,:) = {names{k}, si.RiseTime, si.SettlingTime, si.Overshoot, ...
                   si.Peak, si.PeakTime, yf, 1 - yf};
   end
   S = cell2table(rows, 'VariableNames', {'Case','RiseTime_s','SettlingTime_s', ...
       'Overshoot_pct','Peak','PeakTime_s','FinalValue','SteadyStateError'});
   % Cross-coupling peaks (should be small; DC gain = 0)
   [yx, ~] = step(R.tf.T, t);
   S.Properties.UserData.peak_psi_from_phiref = max(abs(yx(:,1,2)));
   S.Properties.UserData.peak_phi_from_psiref = max(abs(yx(:,2,1)));
   writetable(S, fullfile(outdir,'stepinfo_tf.csv'));
   disp(S);
end
