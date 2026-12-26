function R = partIII_cltf(P, outdir)
%% TASK 1: CLOSED-LOOP TRANSFER FUNCTIONS (Symbolic Math Toolbox)
%
% Author: Dominic J. D'Aquin
% Description:
%   Open loop (Part III handout Eqs. 1-2 = Part II Eqs. 20-24) closed with
%   three PD controllers (handout Eqs. 3-4 = Part II Fig. 10):
%       e = r - y,  uc = C_PD*e,  u = uc + d,  y = G*u
%   => y = (I + G*C_PD)^-1 * G*C_PD * r   (d = 0)
%   Returns symbolic and numeric (tf) closed-loop systems in struct R.

%% 1) Symbols ------------------------------------------------------------
syms s
syms Ir Iy Ip n positive
syms kpr kdr kpy kdy kpp kdp real
% k-definitions exactly as in the handout
k1 = 4*(Ip - Iy)*n^2/Ir;
k2 = (Ir - Ip + Iy)*n/Ir;
k3 = 3*(Ir - Iy)*n^2/Ip;
k4 = (Ip - Ir)*n^2/Iy;
k5 = (Ip - Ir - Iy)*n/Iy;
Delta = s^4 + (k1 + k4 - k2*k5)*s^2 + k1*k4;

%% 2) Open-loop TF matrix (Eq. 1) and pitch TF (Eq. 2) ----------------------
%  [psi; phi] = G * [u_roll; u_yaw]   (psi = roll angle, phi = yaw angle)
G  = [ (s^2 + k4)/(Ir*Delta),   -k2*s/(Iy*Delta);
       -k5*s/(Ir*Delta),        (s^2 + k1)/(Iy*Delta) ];
Gp = 1/(Ip*(s^2 + k3));

%% 3) PD controllers (Eq. 3-4) -------------------------------------------
C  = [kpr + kdr*s, 0; 0, kpy + kdy*s];
Cp = kpp + kdp*s;

%% 4) Closed loop: y = G*C*(r - y)  =>  y = (I + G*C)^-1 * G*C * r ---------
T  = simplify((eye(2) + G*C) \ (G*C));
Tp = simplify(Gp*Cp/(1 + Gp*Cp));

% Closed-loop characteristic polynomial Delta_sys = det(G^-1 + C), where the
% inverse plant is the polynomial matrix of Part II Eqs. (12),(14) times I:
Ginv = [Ir*(s^2 + k1), Ir*k2*s; Iy*k5*s, Iy*(s^2 + k4)];
assert(all(isAlways(simplify(Ginv*G - eye(2)) == 0), 'all'), 'G^-1 check failed');
Dsys = collect(expand(det(Ginv + C)), s);
assert(isAlways(simplify(det(eye(2) + G*C)*Ir*Iy*Delta - Dsys) == 0), ...
       'Delta_sys check failed');
% Hand-derived closed forms (common denominator Delta_sys)
Npp = (Iy*(s^2 + k4) + kdy*s + kpy)*(kdr*s + kpr);   % TF_psi,psi_ref
Npf = -Ir*k2*s*(kdy*s + kpy);                        % TF_psi,phi_ref
Nfp = -Iy*k5*s*(kdr*s + kpr);                        % TF_phi,psi_ref
Nff = (Ir*(s^2 + k1) + kdr*s + kpr)*(kdy*s + kpy);   % TF_phi,phi_ref
Nth = kdp*s + kpp;
Dth = Ip*s^2 + kdp*s + 3*(Ir - Iy)*n^2 + kpp;        % matches handout hint

% Verify the closed forms against the matrix result (must all be 0)
chk = simplify([T(1,1)*Dsys - Npp, T(1,2)*Dsys - Npf; ...
                T(2,1)*Dsys - Nfp, T(2,2)*Dsys - Nff]);
chk_p = simplify(Tp*Dth - Nth);
assert(all(isAlways(chk(:) == 0)) && isAlways(chk_p == 0), 'Closed-form CLTF check failed');
fprintf('[Task 1] Symbolic CLTFs verified against (I+GC)^-1 GC.\n');

%% 5) Collect numerator/denominator ------------------------------------------
names = {'psi_psiref','psi_phiref','phi_psiref','phi_phiref'};
R.sym.T = T;  R.sym.Tp = Tp;  R.sym.Dsys = Dsys;  R.sym.Dth = Dth;
R.sym.num = {collect(Npp,s), collect(Npf,s); collect(Nfp,s), collect(Nff,s)};
R.sym.vars = struct('s',s,'Ir',Ir,'Iy',Iy,'Ip',Ip,'n',n,'kpr',kpr,'kdr',kdr, ...
                    'kpy',kpy,'kdy',kdy,'kpp',kpp,'kdp',kdp);

%% 6) Numeric substitution -> tf objects -------------------------------------
g = partIII_gain_values(P);
symlist = [Ir Iy Ip n kpr kdr kpy kdy kpp kdp];
vallist = [P.Iroll P.Iyaw P.Ipitch P.n g.kpr g.kdr g.kpy g.kdy g.kpp g.kdp];
Dn = sym2poly(subs(Dsys, symlist, vallist));
Nn = {sym2poly(subs(Npp,symlist,vallist)), sym2poly(subs(Npf,symlist,vallist));
      sym2poly(subs(Nfp,symlist,vallist)), sym2poly(subs(Nff,symlist,vallist))};
R.tf.T = [tf(Nn{1,1},Dn), tf(Nn{1,2},Dn); tf(Nn{2,1},Dn), tf(Nn{2,2},Dn)];
R.tf.T.InputName  = {'psi_ref','phi_ref'};
R.tf.T.OutputName = {'psi','phi'};
R.tf.Tp = tf(sym2poly(subs(Nth,symlist,vallist)), sym2poly(subs(Dth,symlist,vallist)));
R.tf.Tp.InputName = 'theta_ref';  R.tf.Tp.OutputName = 'theta';
R.num.k = double(subs([k1 k2 k3 k4 k5], [Ir Iy Ip n], [P.Iroll P.Iyaw P.Ipitch P.n]));
R.num.Dsys = Dn;
assert(max(abs(R.num.k - [P.k1 P.k2 P.k3 P.k4 P.k5])) < 1e-15, 'k-constants mismatch');
R.num.poles_rollyaw = roots(Dn);
R.num.poles_pitch   = pole(R.tf.Tp);

%% 7) Write results (text + LaTeX) -------------------------------------------
fid = fopen(fullfile(outdir,'cltf_symbolic.txt'),'w');
fprintf(fid,'Delta_sys(s) = %s\n\n', char(Dsys));
for i = 1:2
    for j = 1:2
        fprintf(fid,'TF_%s = ( %s ) / Delta_sys\n\n', names{2*(i-1)+j}, char(R.sym.num{i,j}));
    end
end
fprintf(fid,'TF_theta_thetaref = ( %s ) / ( %s )\n\n', char(Nth), char(Dth));
fprintf(fid,'LaTeX Delta_sys: %s\n', latex(Dsys));
fprintf(fid,'\nNumeric (placeholder MOIs, design gains):\n');
fprintf(fid,'k1..k5 = %s\n', mat2str(R.num.k, 6));
fprintf(fid,'Delta_sys coeffs = %s\n', mat2str(Dn, 6));
fprintf(fid,'roll-yaw CL poles = %s\n', mat2str(R.num.poles_rollyaw.', 6));
fprintf(fid,'pitch CL poles    = %s\n', mat2str(R.num.poles_pitch.', 6));
fclose(fid);

%% 8) Open-loop stability check (sanity) --------------------------------------
k = R.num.k;  b = k(1) + k(4) - k(2)*k(5);  c = k(1)*k(4);
olp = roots([1 0 b 0 c]);
R.num.OL_rollyaw = olp;  R.num.OL_pitch = roots([1 0 k(3)]);
fprintf('[Task 1] Open loop: b = %.4g, c = %.4g, b^2-4c = %.4g\n', b, c, b^2-4*c);
fprintf('[Task 1] OL roll-yaw poles / n = %s\n', mat2str((olp/P.n).', 4));
if b > 0 && c > 0 && b^2 - 4*c > 0
    fprintf('[Task 1] Roll-yaw open loop: all poles on jw-axis -> marginally (neutrally) stable.\n');
else
    fprintf('[Task 1] WARNING: roll-yaw open loop UNSTABLE for these MOIs.\n');
end
if k(3) > 0
    fprintf('[Task 1] Pitch open loop: +/- j*%.4g rad/s -> marginally stable.\n', sqrt(k(3)));
else
    fprintf('[Task 1] WARNING: pitch open loop UNSTABLE (Iroll < Iyaw).\n');
end
end
