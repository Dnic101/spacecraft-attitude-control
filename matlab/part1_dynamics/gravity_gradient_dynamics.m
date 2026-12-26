function AE434_Gravity_Gradient_DAQUIN()
%% MAIN SCRIPT: AE 434 - Spacecraft Gravity-Gradient Attitude Dynamics
%
%  Author: Dominic J. D'Aquin
%  Description:
%  This program verifies the LVLH-aligned operating point and simulates the
%  linearized roll-pitch-yaw attitude equations for a circular 500 km orbit.
%
%  It includes three sections:
%    [1] Equilibrium and orbit verification.
%    [2] Linearized model and independent Jacobian validation.
%    [3] Numerical simulation, plots, and integration verification.
%
%  Conventions (IMPORTANT):
%    psi   = roll  about body x-axis [rad]
%    theta = pitch about body y-axis [rad]
%    phi   = yaw   about body z-axis [rad]
%    Q_BR  = Rz(phi)*Ry(theta)*Rx(psi) (body -> LVLH)
%    LVLH angular velocity at equilibrium = [0; n; 0] [rad/s]
%    x = [psi; theta; phi; psi_dot; theta_dot; phi_dot]
%
%  The reference attitude follows the LVLH frame. No feedback control or
%  dissipative torque is included; the simulated system is conservative.
%
%  Units: SI throughout (m, s, kg, kg*m^2, rad).

    clc; close all;
    format long g;

    fprintf('\n=============================================================\n');
    fprintf('       AE 434: GRAVITY-GRADIENT ATTITUDE PROJECT             \n');
    fprintf('=============================================================\n');

    %% ====================================================================
    %%             PART 1: OPERATING POINT AND ORBIT PARAMETERS
    %% ====================================================================
    fprintf('\n--- PART 1: Operating Point / Orbit Verification ---\n');

    mu_E = 3.986004418e14;     % Earth gravitational parameter [m^3/s^2]
    R_E = 6378.137e3;          % Earth equatorial reference radius [m]
    h = 500e3;                 % Circular orbit altitude [m]
    r_orbit = R_E + h;         % Orbit radius [m]

    n = sqrt(mu_E / r_orbit^3); % Mean motion [rad/s]
    T_orbit = 2*pi/n;          % Orbit period [s]

    % Example satellite principal mass moments of inertia [kg*m^2].
    Iroll = 150;
    Ipitch = 200;
    Iyaw = 100;
    I_G = diag([Iroll, Ipitch, Iyaw]);

    assert(all(diag(I_G) > 0), 'Principal inertias must be positive.');
    assert((Iroll + Iyaw > Ipitch) && ...
           (Iroll + Ipitch > Iyaw) && ...
           (Ipitch + Iyaw > Iroll), ...
           'Principal MOIs violate the rigid-body triangle inequalities.');

    Qeq = eye(3);
    omega_rel_eq = zeros(3,1);
    omega_R_eq = [0; n; 0];
    rhat_eq = [0; 0; 1];

    MGG_eq = 3*n^2 * cross(rhat_eq, I_G*rhat_eq);
    omega_B_eq = omega_rel_eq + omega_R_eq;
    omega_rel_dot_eq = I_G \ (MGG_eq - ...
        cross(omega_B_eq, I_G*omega_B_eq));
    Qdot_eq = Qeq * Skew(omega_rel_eq);

    eq_error = max([norm(Qdot_eq, 'fro'), ...
                    norm(omega_rel_dot_eq), norm(MGG_eq)]);

    fprintf('Orbit radius             : %12.3f km\n', r_orbit/1e3);
    fprintf('Orbital rate n           : %12.9f rad/s\n', n);
    fprintf('Orbital period           : %12.4f min\n', T_orbit/60);
    fprintf('Inertia [roll pitch yaw] : [%g, %g, %g] kg*m^2\n', ...
        Iroll, Ipitch, Iyaw);
    fprintf('Equilibrium residual     : %12.3e\n', eq_error);
    assert(eq_error < 1e-12, 'Specified operating point is not an equilibrium.');
    fprintf('STATUS: PASS (Qeq = I, omega_B/R_eq = 0).\n');

    %% ====================================================================
    %%           PART 2: LINEARIZED EQUATIONS AND JACOBIAN CHECK
    %% ====================================================================
    fprintf('\n--- PART 2: Linearized Model / Jacobian Validation ---\n');

    % State ordering: [roll; pitch; yaw; roll rate; pitch rate; yaw rate].
    % The professor's linearized EOM are:
    % Iroll*psi_ddot + (Iroll-Ipitch+Iyaw)*n*phi_dot
    %       + 4*(Ipitch-Iyaw)*n^2*psi = 0
    % Ipitch*theta_ddot + 3*(Iroll-Iyaw)*n^2*theta = 0
    % Iyaw*phi_ddot + (Ipitch-Iroll)*n^2*phi
    %       + (Ipitch-Iroll-Iyaw)*n*psi_dot = 0

    A = zeros(6,6);
    A(1,4) = 1;
    A(2,5) = 1;
    A(3,6) = 1;
    A(4,1) = -4*(Ipitch-Iyaw)*n^2/Iroll;
    A(4,6) = -(Iroll-Ipitch+Iyaw)*n/Iroll;
    A(5,2) = -3*(Iroll-Iyaw)*n^2/Ipitch;
    A(6,3) = -(Ipitch-Iroll)*n^2/Iyaw;
    A(6,4) = -(Ipitch-Iroll-Iyaw)*n/Iyaw;

    % Independently linearize the nonlinear gravity-gradient model using
    % centered finite differences. This checks all signs and couplings.
    p.n = n;
    p.I_G = I_G;
    J = zeros(6,6);
    xeq = zeros(6,1);
    for j = 1:6
        dx = zeros(6,1);
        if j <= 3
            dx(j) = 1e-6;    % Angular perturbation [rad]
        else
            dx(j) = 1e-8;    % Angular-velocity perturbation [rad/s]
        end
        J(:,j) = (NonlinearEOM(xeq+dx,p) - ...
                  NonlinearEOM(xeq-dx,p))/(2*dx(j));
    end
    jac_error = max(abs(J(:) - A(:)));
    fprintf('Maximum Jacobian difference : %12.3e\n', jac_error);
    assert(jac_error < 1e-8, 'Linearization fails the Jacobian check.');
    fprintf('STATUS: PASS (analytic A agrees with nonlinear Jacobian).\n');

    lambda = eig(A);
    fprintf('\nLinear system eigenvalues [1/s]:\n');
    for j = 1:numel(lambda)
        fprintf('  lambda(%d) = %+.9e %+.9ei\n', ...
            j, real(lambda(j)), imag(lambda(j)));
    end
    assert(max(abs(real(lambda))) < 1e-9, ...
        'Eigenvalue real parts indicate non-neutral linear stability.');

    %% ====================================================================
    %%             PART 3: ODE45 SIMULATION AND VERIFICATION
    %% ====================================================================
    fprintf('\n--- PART 3: Numerical Simulation ---\n');

    % Arbitrary SMALL initial perturbations. Degrees are converted to rad
    % before the integration; plots are displayed in familiar degrees.
    angles0_deg = [1.00; -0.50; 0.75];   % [roll; pitch; yaw] [deg]
    rates0_deg_s = [0.005; -0.004; 0.003]; % [deg/s]
    x0 = [deg2rad(angles0_deg); deg2rad(rates0_deg_s)];

    num_orbits = 10;
    t_final = num_orbits*T_orbit;
    t_eval = linspace(0, t_final, 3001);
    options = odeset('RelTol',1e-10,'AbsTol',1e-12, ...
                     'MaxStep',T_orbit/150);
    [t, X] = ode45(@(tt,xx) LinearEOM(tt,xx,A), ...
                   t_eval, x0, options);

    % Independent matrix-exponential solution of xdot = A*x at 101 points.
    test_idx = round(linspace(1, numel(t), 101));
    transition_error = 0;
    for j = 1:numel(test_idx)
        k = test_idx(j);
        x_exact = expm(A*t(k))*x0;
        transition_error = max(transition_error, ...
            norm(X(k,:).' - x_exact, inf));
    end
    fprintf('Integration final time  : %12.4f h\n', t(end)/3600);
    fprintf('Maximum |angle|         : %12.6f deg\n', ...
        max(max(abs(rad2deg(X(:,1:3))))));
    fprintf('Max state-transition err: %12.3e (mixed SI state)\n', ...
        transition_error);
    assert(transition_error < 1e-7, ...
        'ode45 and matrix-exponential solutions disagree.');
    fprintf('STATUS: PASS (ode45 agrees with expm(A*t)).\n');

    % --- Plot 1: Angular response ---
    figure('Name','Attitude Angles','Color','w','Position',[80 80 930 570]);
    plot(t/T_orbit, rad2deg(X(:,1)), 'r-', 'LineWidth',1.4); hold on;
    plot(t/T_orbit, rad2deg(X(:,2)), 'b--','LineWidth',1.4);
    plot(t/T_orbit, rad2deg(X(:,3)), 'k-.','LineWidth',1.4);
    grid on;
    xlabel('Elapsed time (orbital periods)');
    ylabel('Attitude angle (deg)');
    title('Linearized Gravity-Gradient Attitude Response: 500 km Orbit');
    legend('Roll \psi','Pitch \theta','Yaw \phi','Location','best');
    xlim([0 num_orbits]);
    exportgraphics(gcf,'AE434_Attitude_Angles.png','Resolution',220);

    % --- Plot 2: Angular rate response ---
    figure('Name','Attitude Rates','Color','w','Position',[110 110 930 570]);
    plot(t/T_orbit, rad2deg(X(:,4)), 'r-', 'LineWidth',1.4); hold on;
    plot(t/T_orbit, rad2deg(X(:,5)), 'b--','LineWidth',1.4);
    plot(t/T_orbit, rad2deg(X(:,6)), 'k-.','LineWidth',1.4);
    grid on;
    xlabel('Elapsed time (orbital periods)');
    ylabel('Relative angular rate (deg/s)');
    title('Body-to-LVLH Angular-Rate Response');
    legend('Roll rate','Pitch rate','Yaw rate','Location','best');
    xlim([0 num_orbits]);
    exportgraphics(gcf,'AE434_Attitude_Rates.png','Resolution',220);

    fprintf('\nOutput figures saved as:\n');
    fprintf('  AE434_Attitude_Angles.png\n');
    fprintf('  AE434_Attitude_Rates.png\n');
    fprintf('\nPASS: Equilibrium, linearization, and simulation checks.\n');
end

%% ========================================================================
%%                 SUPPORT FUNCTION: LINEARIZED ODE
%% ========================================================================
function dx = LinearEOM(~,x,A)
    dx = A*x;
end

%% ========================================================================
%%          SUPPORT FUNCTION: NONLINEAR MODEL / JACOBIAN CHECK
%% ========================================================================
function dx = NonlinearEOM(x,p)
    % States = [psi; theta; phi; omega_x; omega_y; omega_z].
    % The last three entries are relative body angular velocity, NOT
    % exact Euler-angle rates away from the small-angle operating point.
    psi = x(1); theta = x(2); phi = x(3);
    omega_rel = x(4:6);
    I = p.I_G;
    n = p.n;

    C = Rz(phi)*Ry(theta)*Rx(psi); % Body -> LVLH DCM
    E = [1, 0, -sin(theta);
         0, cos(psi), sin(psi)*cos(theta);
         0,-sin(psi), cos(psi)*cos(theta)];

    % Constant orbital-frame spin, transformed into the body frame.
    omega_R_B = C.'*[0;n;0];
    omega_B = omega_rel + omega_R_B;

    % Radial unit vector and gravity-gradient torque in body coordinates.
    rhat_B = C.'*[0;0;1];
    M_GG = 3*n^2*cross(rhat_B,I*rhat_B);

    % The reference spin is constant in LVLH coordinates, but not in body
    % coordinates when the spacecraft rotates relative to LVLH.
    omega_R_dot_B = -cross(omega_rel,omega_R_B);
    omega_rel_dot = I\(M_GG-cross(omega_B,I*omega_B)) - omega_R_dot_B;
    euler_dot = E\omega_rel;

    dx = [euler_dot;omega_rel_dot];
end

%% ========================================================================
%%                     MATH LIBRARY (HELPERS)
%% ========================================================================
function S = Skew(v)
    S = [   0, -v(3),  v(2);
          v(3),   0,  -v(1);
         -v(2), v(1),    0];
end

function C = Rx(a)
    C = [1 0 0; 0 cos(a) -sin(a); 0 sin(a) cos(a)];
end

function C = Ry(a)
    C = [cos(a) 0 sin(a); 0 1 0; -sin(a) 0 cos(a)];
end

function C = Rz(a)
    C = [cos(a) -sin(a) 0; sin(a) cos(a) 0; 0 0 1];
end
