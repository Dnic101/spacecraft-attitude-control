function P = partIII_params()
%% PARAMETER BLOCK: AE 434 Project Part III - Control Design and Performance
%
% Author: Dominic J. D'Aquin
% Description:
%   SINGLE parameter block for every Part III script. Orbit constants, MOIs
%   and the disturbance pulse are carried over unchanged from Parts I and II.
%   Edit ONLY this file to change the satellite, the gains or the pulse.
%
% Conventions (IMPORTANT, same as Parts I-II):
%    psi   = roll  about body x-axis [rad]
%    theta = pitch about body y-axis [rad]
%    phi   = yaw   about body z-axis [rad]
%    Signals ordered [roll; pitch; yaw] in the Simulink model.
%
% Units: SI throughout (m, s, kg, kg*m^2, rad, N*m).

   %% ----------------- ORBIT (Part I Eqs. 5-9) -----------------
   P.mu_E    = 3.986004418e14;          % Earth gravitational parameter [m^3/s^2]
   P.R_E     = 6378.137e3;              % Earth equatorial reference radius [m]
   P.h       = 500e3;                   % Circular orbit altitude [m]
   P.r_orbit = P.R_E + P.h;             % Orbit radius [m]
   P.n       = sqrt(P.mu_E/P.r_orbit^3);% Mean motion [rad/s] = 1.106783446335e-3
   P.T_orbit = 2*pi/P.n;                % Orbit period [s]
   assert(abs(P.n - 1.106783446335e-3) < 1e-15, 'n does not match Part I/II.');

   %% ----------------- INERTIA (Part I Eq. 55) -----------------
   P.Iroll  = 150;                      % [kg*m^2]
   P.Ipitch = 200;                      % [kg*m^2]
   P.Iyaw   = 100;                      % [kg*m^2]
   P.I_G    = diag([P.Iroll, P.Ipitch, P.Iyaw]);

   %% ----------------- k-CONSTANTS (Part II Eqs. 4-8) ----------
   P.k1 = 4*(P.Ipitch - P.Iyaw)*P.n^2/P.Iroll;          % [1/s^2]
   P.k2 = (P.Iroll - P.Ipitch + P.Iyaw)*P.n/P.Iroll;     % [1/s]
   P.k3 = 3*(P.Iroll - P.Iyaw)*P.n^2/P.Ipitch;          % [1/s^2]
   P.k4 = (P.Ipitch - P.Iroll)*P.n^2/P.Iyaw;            % [1/s^2]
   P.k5 = (P.Ipitch - P.Iroll - P.Iyaw)*P.n/P.Iyaw;     % [1/s]

   %% ----------------- PD DESIGN TARGETS (Part III Task 3) -----
   % Each axis: I*s^2 + kd*s + kp = I*(s^2 + 2*zeta*wn*s + wn^2)
   % (the gravity-gradient stiffness terms are O(1e-6) and only perturb this).
   P.wn   = 0.20;     % Design natural frequency [rad/s]
   P.zeta = 1.30;     % Design damping ratio [-] (>1 because the PD zero adds overshoot)

   % "Small non-zero" values held on the other gains while one gain is swept
   % for the root-locus plots (assignment Task 2 hint).
   P.hold_kp = 0.01;  % [N*m/rad]
   P.hold_kd = 0.01;  % [N*m*s/rad]

   %% ----------------- DISTURBANCE (Part II Problem 4, Eq. 30) -
   % v(t) = 0.5*[H(t-1) - H(t-1.1)]  ->  0.5 N*m for 0.1 s (0.05 N*m*s)
   % Applied to ONE axis at a time (Part II Problem 5 cases 1-3).
   P.d_amp  = 0.5;    % Pulse height [N*m]
   P.t_up   = 1.0;    % Step_Up time [s]
   P.t_down = 1.1;    % Step_Down time [s]
   % Part II open-loop peaks [max|psi| max|theta| max|phi|] [deg], 5 orbits
   P.partII_peaks_deg = [10.4013, 0,       7.1760;    % roll torque
                         0,       14.9441, 0;         % pitch torque
                         7.1764,  0,       35.9250];  % yaw torque

   %% ----------------- SIMULATION SETTINGS ---------------------
   P.Nf      = 1000;  % Derivative filter pole [rad/s]: kd*Nf*s/(s+Nf) ~ kd*s
   P.t_ref   = 0;     % Unit-step reference time [s]
   P.Tstep   = 150;   % Step-response stop time [s]
   P.Tdist   = 300;   % Disturbance-response stop time [s]
   P.MaxStep = 0.01;  % Solver max step [s]
   P.RelTol  = 1e-9;  % Same tolerances as Part II
   P.AbsTol  = 1e-11;
end
