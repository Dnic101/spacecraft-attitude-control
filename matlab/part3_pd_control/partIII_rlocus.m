function RL = partIII_rlocus(P, R, outdir)
%% TASK 2: ROOT-LOCUS PLOTS FOR ALL SIX GAINS (Symbolic Math + Control System)
%
% Author: Dominic J. D'Aquin
% Description:
%   The closed-loop characteristic equation is LINEAR in each gain K:
%       Delta_sys(s) = D_K(s) + K*N_K(s),   N_K = dDelta_sys/dK,  D_K = Delta_sys|K=0
%   so  1 + K*N_K(s)/D_K(s) = 0  is the standard root-locus form.
%   Roll-yaw gains (kpr, kdr, kpy, kdy): 4th-order Delta_sys (4 poles).
%   Pitch gains (kpp, kdp): 2nd-order Ipitch*s^2 + kdp*s + 3(Iroll-Iyaw)n^2 + kpp.
%   Case 'hold'  : other gains at small non-zero values (assignment hint).
%   Case 'design': other gains at the Task 3 design values (tuning view).

   v  = R.sym.vars;   s = v.s;
   g  = partIII_gain_values(P);
   gainSyms   = [v.kpr v.kdr v.kpy v.kdy v.kpp v.kdp];
   gainNames  = {'kpr','kdr','kpy','kdy','kpp','kdp'};
   gainTex    = {'k_{pr}','k_{dr}','k_{py}','k_{dy}','k_{pp}','k_{dp}'};
   holdVals   = [P.hold_kp P.hold_kd P.hold_kp P.hold_kd P.hold_kp P.hold_kd];
   designVals = [g.kpr g.kdr g.kpy g.kdy g.kpp g.kdp];
   plantSyms  = [v.Ir v.Iy v.Ip v.n];
   plantVals  = [P.Iroll P.Iyaw P.Ipitch P.n];
   cases = {'hold','design'};

   RL = struct();
   for c = 1:numel(cases)
      if c == 1, others = holdVals; else, others = designVals; end
      for i = 1:6
         K = gainSyms(i);
         if i <= 4
            chareq = R.sym.Dsys;  order = '4th-order roll-yaw';
         else
            chareq = R.sym.Dth;   order = '2nd-order pitch';
         end
         % --- Symbolically isolate the gain: chareq = D_K + K*N_K ---
         NK = simplify(diff(chareq, K));
         DK = simplify(subs(chareq, K, 0));
         assert(isAlways(simplify(chareq - (DK + K*NK)) == 0), 'Char. eq. not linear in gain');

         % --- Numeric substitution (plant + the other five gains) ---
         idx = setdiff(1:6, i);
         NKn = sym2poly(subs(NK, [plantSyms gainSyms(idx)], [plantVals others(idx)]));
         DKn = sym2poly(subs(DK, [plantSyms gainSyms(idx)], [plantVals others(idx)]));
         L   = tf(NKn, DKn);

         % --- Root locus ---
         Kvec = [0, logspace(-9, log10(5*designVals(i)), 4000)];
         pK   = roots(PolyAdd(DKn, designVals(i)*NKn));   % poles at design gain
         fig = figure('Visible','off','Color','w','Position',[80 80 760 600]);
         rlocus(L, Kvec); hold on;
         hD = plot(real(pK), imag(pK), 'rs', 'MarkerSize',10, 'LineWidth',1.6);
         grid on;
         title(sprintf('R-L for %s (%s), other gains = %s', gainTex{i}, order, cases{c}));
         legend(hD, sprintf('%s = %.4g (design)', gainTex{i}, designVals(i)), 'Location','best');
         name = sprintf('RL_%s_%s', cases{c}, gainNames{i});
         exportgraphics(fig, fullfile(outdir,[name '.png']), 'Resolution',220);
         exportgraphics(fig, fullfile(outdir,[name '.pdf']), 'ContentType','vector');
         close(fig);

         RL.(name).N = NKn;   RL.(name).D = DKn;
         RL.(name).OLpoles = roots(DKn);   RL.(name).zeros = roots(NKn);
         RL.(name).designPoles = pK;
         fprintf('[Task 2] %-16s zeros = %s\n', name, mat2str(roots(NKn).', 4));
      end
   end
end

function c = PolyAdd(a, b)
   % Add two polynomial coefficient vectors of different length.
   m = max(numel(a), numel(b));
   c = [zeros(1,m-numel(a)) a] + [zeros(1,m-numel(b)) b];
end
