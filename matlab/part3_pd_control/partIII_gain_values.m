function g = partIII_gain_values(P)
%% TASK 3: GAIN SELECTION (pole placement on each axis)
%   I*s^2 + kd*s + kp = I*(s^2 + 2*zeta*wn*s + wn^2)
%   kp = I*wn^2        [N*m/rad]
%   kd = 2*zeta*wn*I   [N*m*s/rad]
   g.kpr = P.Iroll *P.wn^2;   g.kdr = 2*P.zeta*P.wn*P.Iroll;
   g.kpp = P.Ipitch*P.wn^2;   g.kdp = 2*P.zeta*P.wn*P.Ipitch;
   g.kpy = P.Iyaw  *P.wn^2;   g.kdy = 2*P.zeta*P.wn*P.Iyaw;
end
