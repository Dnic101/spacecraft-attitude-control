function part2_models_and_plots()
%% AE 434 - Spacecraft Attitude Control under Gravity-Gradient Torque
%  Project Part II: s-domain and t-domain model
%  Author: Dominic J. D'Aquin
%
%  This file is the figure and Simulink-model generator for Part II.
%  It creates:
%    1) the required two-Step disturbance model;
%    2) a true gain-sum-integrator open-loop plant model;
%    3) the three required open-loop disturbance-response plots;
%    4) the three-axis PD closed-loop model with additive disturbances.
%
%  Detailed diagrams and response plots come from Simulink. Two additional
%  vector architecture schematics are drawn using MATLAB graphics.
%  Each run writes to a new dated folder and preserves earlier results.
%
%  Required products:
%    MATLAB, Simulink, and Control System Toolbox.
%
%  Units:
%    m, s, kg, kg*m^2, rad, and N*m.

    originalFolder = pwd;
    outputFolder = fullfile(originalFolder, ...
        ['attitude_sim_run_' datestr(now,'yyyymmdd_HHMMSSFFF')]);
    [ok,msg] = mkdir(outputFolder);
    assert(ok,'Could not create output folder: %s',msg);
    folderCleanup = onCleanup(@() cd(originalFolder)); %#ok<NASGU>
    cd(outputFolder);

    %% Part I parameters retained for Part II
    mu_E = 3.986004418e14;       % Earth gravitational parameter [m^3/s^2]
    R_E = 6378.137e3;            % Earth equatorial radius [m]
    h = 500e3;                   % Circular-orbit altitude [m]
    r_orbit = R_E + h;           % Orbital radius [m]
    n = sqrt(mu_E/r_orbit^3);    % Mean motion [rad/s]
    T_orbit = 2*pi/n;            % Orbital period [s]

    Iroll = 150;                 % [kg*m^2]
    Ipitch = 200;                % [kg*m^2]
    Iyaw = 100;                  % [kg*m^2]

    %% Problem 1 - normalized constants
    k1 = 4*(Ipitch-Iyaw)*n^2/Iroll;
    k2 = (Iroll-Ipitch+Iyaw)*n/Iroll;
    k3 = 3*(Iroll-Iyaw)*n^2/Ipitch;
    k4 = (Ipitch-Iroll)*n^2/Iyaw;
    k5 = (Ipitch-Iroll-Iyaw)*n/Iyaw;

    % D(s) = (s^2+k1)(s^2+k4)-k2*k5*s^2
    Dpoly = [1, 0, k1+k4-k2*k5, 0, k1*k4];

    % Complete 3-input/3-output transfer-function matrix
    Gpsi_uroll = tf([1,0,k4], Iroll*Dpoly);
    Gpsi_uyaw = tf([-k2,0], Iyaw*Dpoly);
    Gtheta_upitch = tf(1, Ipitch*[1,0,k3]);
    Gphi_uroll = tf([-k5,0], Iroll*Dpoly);
    Gphi_uyaw = tf([1,0,k1], Iyaw*Dpoly);

    G = [Gpsi_uroll, tf(0), Gpsi_uyaw;
         tf(0), Gtheta_upitch, tf(0);
         Gphi_uroll, tf(0), Gphi_uyaw];

    %% State-space realization used for verification
    % x = [psi; theta; phi; psi_dot; theta_dot; phi_dot]
    A = zeros(6,6);
    A(1,4) = 1;
    A(2,5) = 1;
    A(3,6) = 1;
    A(4,1) = -k1;
    A(4,6) = -k2;
    A(5,2) = -k3;
    A(6,3) = -k4;
    A(6,4) = -k5;

    B = zeros(6,3);
    B(4,1) = 1/Iroll;
    B(5,2) = 1/Ipitch;
    B(6,3) = 1/Iyaw;

    C = [eye(3), zeros(3)];
    Dss = zeros(3,3);

    %% Numerical consistency checks
    assert(all([Iroll,Ipitch,Iyaw] > 0), ...
        'All principal moments of inertia must be positive.');
    assert(Iroll+Ipitch>Iyaw && Iroll+Iyaw>Ipitch && ...
        Ipitch+Iyaw>Iroll, ...
        'The principal inertias violate a rigid-body triangle inequality.');

    testFrequencies = logspace(-6,-1,8);  % [rad/s]
    maxTfError = 0;
    maxScaledTfError = 0;
    for j = 1:numel(testFrequencies)
        Htf = squeeze(freqresp(G,testFrequencies(j)));
        Hss = C*((1i*testFrequencies(j)*eye(6)-A)\B)+Dss;
        maxTfError = max(maxTfError,max(abs(Htf(:)-Hss(:))));
        scaledError = abs(Htf-Hss)./max(ones(3),abs(Hss));
        maxScaledTfError = max(maxScaledTfError,max(scaledError(:)));
    end
    assert(maxScaledTfError < 1e-10, ...
        'The transfer-function and state-space models disagree.');

    eigenvalues = eig(A);
    assert(max(abs(real(eigenvalues))) < 1e-9, ...
        'Unexpected nonzero real part in the open-loop eigenvalues.');

    fprintf('\nAE 434 PROJECT PART II - VERIFIED CONSTANTS\n');
    fprintf('n       = %.12e rad/s\n',n);
    fprintf('T_orbit = %.9f s = %.6f min\n',T_orbit,T_orbit/60);
    fprintf('k1 = %.12e 1/s^2\n',k1);
    fprintf('k2 = %.12e 1/s\n',k2);
    fprintf('k3 = %.12e 1/s^2\n',k3);
    fprintf('k4 = %.12e 1/s^2\n',k4);
    fprintf('k5 = %.12e 1/s\n',k5);
    fprintf('D(s) = s^4 + %.12e s^2 + %.12e\n',Dpoly(3),Dpoly(5));
    fprintf('Maximum TF/state-space frequency-response difference: %.3e\n', ...
        maxTfError);
    fprintf('Maximum scaled frequency-response difference: %.3e\n', ...
        maxScaledTfError);

    % Store plant data inside each model so reopening a saved model does not
    % depend on variables left in the MATLAB base workspace.
    modelData = struct('Iroll',Iroll,'Ipitch',Ipitch,'Iyaw',Iyaw, ...
        'k1',k1,'k2',k2,'k3',k3,'k4',k4,'k5',k5, ...
        'A',A,'B',B,'C',C,'Dss',Dss);

    %% Problem 4 - required two-Step disturbance construction
    disturbanceModel = 'attitude_disturbance_model';
    BuildDisturbanceModel(disturbanceModel);
    ApplyPresentationSettings(disturbanceModel);
    ExportSimulinkDiagram(disturbanceModel, ...
        'attitude_fig_4_Disturbance_Block_Diagram');
    ExportDisturbanceSignalPlot();

    %% Problems 2 and 5 - detailed open-loop model and simulations
    openModel = 'attitude_openloop_model';
    BuildOpenLoopModel(openModel,T_orbit);
    InstallModelData(openModel,modelData);
    ConfigureOpenLoopPulseCase(openModel,1);
    ApplyPresentationSettings(openModel);
    ExportSimulinkDiagram(openModel, ...
        'attitude_fig_2_OpenLoop_Block_Diagram');
    ExportSimulinkDiagram([openModel '/Roll_Dynamics'], ...
        'attitude_fig_2a_Roll_Dynamics_Subsystem');
    ExportSimulinkDiagram([openModel '/Pitch_Dynamics'], ...
        'attitude_fig_2b_Pitch_Dynamics_Subsystem');
    ExportSimulinkDiagram([openModel '/Yaw_Dynamics'], ...
        'attitude_fig_2c_Yaw_Dynamics_Subsystem');

    axisNames = {'roll','pitch','yaw'};
    maxAnglesDeg = zeros(3,3);
    maxRatesDegPerSec = zeros(3,3);
    maxAngleReferenceError = zeros(3,1);
    maxRateReferenceError = zeros(3,1);

    for activeAxis = 1:3
        ConfigureOpenLoopPulseCase(openModel,activeAxis);
        simOut = sim(openModel,'ReturnWorkspaceOutputs','on');

        yAngle = simOut.get('angle_out');
        yRate = simOut.get('rate_out');
        t = yAngle.Time;
        anglesDeg = rad2deg(squeeze(yAngle.Data));
        ratesDegPerSec = rad2deg(squeeze(yRate.Data));

        if size(anglesDeg,1) ~= numel(t)
            anglesDeg = anglesDeg.';
        end
        if size(ratesDegPerSec,1) ~= numel(t)
            ratesDegPerSec = ratesDegPerSec.';
        end

        maxAnglesDeg(activeAxis,:) = max(abs(anglesDeg),[],1);
        maxRatesDegPerSec(activeAxis,:) = max(abs(ratesDegPerSec),[],1);

        angleReference = ExactPulseState(A,B(:,activeAxis),t);
        rateReference = ExactPulseState(A,B(:,activeAxis),yRate.Time);
        angleError = abs(deg2rad(anglesDeg)-angleReference(:,1:3));
        rateError = abs(deg2rad(ratesDegPerSec)-rateReference(:,4:6));
        maxAngleReferenceError(activeAxis) = max(angleError(:));
        maxRateReferenceError(activeAxis) = max(rateError(:));
        assert(maxAngleReferenceError(activeAxis)<1e-6, ...
            'Simulink angles differ from the exact pulse response.');
        assert(maxRateReferenceError(activeAxis)<1e-8, ...
            'Simulink rates differ from the exact pulse response.');

        ExportResponsePlot(t,anglesDeg,T_orbit,axisNames{activeAxis});
    end
    ConfigureOpenLoopPulseCase(openModel,1);
    save_system(openModel);

    fprintf('\nMaximum sampled absolute Euler angles over five orbits [deg]\n');
    fprintf('Rows: roll-, pitch-, and yaw-disturbance cases\n');
    fprintf('Columns: [roll pitch yaw]\n');
    disp(maxAnglesDeg);
    fprintf('Maximum absolute Euler rates [deg/s]\n');
    disp(maxRatesDegPerSec);
    fprintf('Maximum exact-reference angle error: %.3e rad\n', ...
        max(maxAngleReferenceError));
    fprintf('Maximum exact-reference rate error: %.3e rad/s\n', ...
        max(maxRateReferenceError));
    results = array2table(maxAnglesDeg,'VariableNames', ...
        {'Roll_deg','Pitch_deg','Yaw_deg'},'RowNames',axisNames);
    writetable(results,'attitude_sampled_peaks.csv','WriteRowNames',true);
    save('attitude_verification.mat','modelData','maxAnglesDeg', ...
        'maxRatesDegPerSec','maxAngleReferenceError', ...
        'maxRateReferenceError','maxScaledTfError');

    %% Problem 6 - three-axis PD closed-loop diagram
    % kp and kd are untuned design parameters. Zero placeholders let the
    % structural model open without unresolved-variable highlighting.
    % These zeros are not a proposed controller design; no closed-loop
    % simulation is used as evidence of disturbance rejection in Part II.
    closedModel = 'attitude_pd_closedloop_model';
    BuildPDClosedLoopModel(closedModel,T_orbit);
    pdData = modelData;
    pdData.kp = 0;
    pdData.kd = 0;
    InstallModelData(closedModel,pdData);
    ApplyPresentationSettings(closedModel);
    ExportSimulinkDiagram(closedModel, ...
        'attitude_fig_6_PD_Closed_Loop_Block_Diagram');
    ExportSimulinkDiagram([closedModel '/Roll_PD'], ...
        'attitude_fig_6a_PD_Controller_Subsystem');
    ExportArchitectureFigures();

    fprintf('\nGenerated Simulink models:\n');
    fprintf('  %s.slx\n',disturbanceModel);
    fprintf('  %s.slx\n',openModel);
    fprintf('  %s.slx\n',closedModel);
    fprintf('\nGenerated MATLAB/Simulink figure files use the prefix attitude_fig_.\n');
    fprintf('PASS: all analytical and numerical consistency checks completed.\n');
    fprintf('Output folder: %s\n',outputFolder);
    fprintf('PD model: kp=kd=0 are placeholders, not tuned gains.\n');
    fprintf('Set kp and kd in its model workspace before control-design studies.\n');
end


function BuildDisturbanceModel(model)
    ResetModel(model);
    set_param(model,'StopTime','2','Solver','ode45');

    add_block('simulink/Sources/Step',[model '/Step_Up'], ...
        'Time','1.0', ...
        'Position',[70,85,130,115]);
    add_block('simulink/Sources/Step',[model '/Step_Down'], ...
        'Time','1.1', ...
        'Position',[70,165,130,195]);
    SetStepLevels([model '/Step_Up'],'0','0.5');
    SetStepLevels([model '/Step_Down'],'0','-0.5');
    add_block('simulink/Math Operations/Sum',[model '/Sum'], ...
        'Inputs','++','Position',[210,112,240,168]);
    add_block('simulink/Sinks/Scope',[model '/Scope'], ...
        'Position',[330,120,400,160]);
    add_block('simulink/Sinks/To Workspace',[model '/Pulse_Output'], ...
        'VariableName','pulse_out','SaveFormat','Timeseries', ...
        'Position',[330,190,430,230]);

    add_line(model,'Step_Up/1','Sum/1');
    add_line(model,'Step_Down/1','Sum/2');
    add_line(model,'Sum/1','Scope/1');
    add_line(model,'Sum/1','Pulse_Output/1');

    save_system(model,[model '.slx']);
end


function BuildOpenLoopModel(model,T_orbit)
    ResetModel(model);
    set_param(model,'Solver','ode45', ...
        'StopTime',num2str(5*T_orbit,17), ...
        'MaxStep',num2str(T_orbit/300,17), ...
        'RelTol','1e-9','AbsTol','1e-11', ...
        'ReturnWorkspaceOutputs','on');

    AddPulseSubsystem(model,'Roll_Disturbance',[30,75,165,155]);
    AddPulseSubsystem(model,'Pitch_Disturbance',[30,315,165,395]);
    AddPulseSubsystem(model,'Yaw_Disturbance',[30,555,165,635]);

    AddRollDynamicsSubsystem(model,'Roll_Dynamics',[255,55,500,180]);
    AddPitchDynamicsSubsystem(model,'Pitch_Dynamics',[255,295,500,420]);
    AddYawDynamicsSubsystem(model,'Yaw_Dynamics',[255,535,500,660]);

    add_block('simulink/Signal Routing/Mux',[model '/Angle_Mux'], ...
        'Inputs','3','Position',[650,230,655,470]);
    add_block('simulink/Signal Routing/Mux',[model '/Rate_Mux'], ...
        'Inputs','3','Position',[745,230,750,470]);
    add_block('simulink/Sinks/To Workspace',[model '/Angle_Output'], ...
        'VariableName','angle_out','SaveFormat','Timeseries', ...
        'Position',[825,270,935,310]);
    add_block('simulink/Sinks/To Workspace',[model '/Rate_Output'], ...
        'VariableName','rate_out','SaveFormat','Timeseries', ...
        'Position',[825,390,935,430]);
    add_block('simulink/Sinks/Scope',[model '/Euler_Angle_Scope'], ...
        'Position',[825,180,935,225]);

    add_line(model,'Roll_Disturbance/1','Roll_Dynamics/1');
    add_line(model,'Pitch_Disturbance/1','Pitch_Dynamics/1');
    add_line(model,'Yaw_Disturbance/1','Yaw_Dynamics/1');

    % Explicit roll-yaw rate coupling
    add_line(model,'Yaw_Dynamics/2','Roll_Dynamics/2','autorouting','smart');
    add_line(model,'Roll_Dynamics/2','Yaw_Dynamics/2','autorouting','smart');

    add_line(model,'Roll_Dynamics/1','Angle_Mux/1');
    add_line(model,'Pitch_Dynamics/1','Angle_Mux/2');
    add_line(model,'Yaw_Dynamics/1','Angle_Mux/3');
    add_line(model,'Roll_Dynamics/2','Rate_Mux/1');
    add_line(model,'Pitch_Dynamics/2','Rate_Mux/2');
    add_line(model,'Yaw_Dynamics/2','Rate_Mux/3');

    add_line(model,'Angle_Mux/1','Angle_Output/1');
    add_line(model,'Angle_Mux/1','Euler_Angle_Scope/1');
    add_line(model,'Rate_Mux/1','Rate_Output/1');

    save_system(model,[model '.slx']);
end


function AddRollDynamicsSubsystem(parent,name,position)
    path = [parent '/' name];
    add_block('simulink/Ports & Subsystems/Subsystem',path, ...
        'Position',position);
    Simulink.SubSystem.deleteContents(path);

    add_block('simulink/Ports & Subsystems/In1',[path '/u_roll'], ...
        'Port','1','Position',[25,45,55,65]);
    add_block('simulink/Ports & Subsystems/In1',[path '/phi_dot'], ...
        'Port','2','Position',[25,125,55,145]);
    add_block('simulink/Math Operations/Gain',[path '/1_over_Iroll'], ...
        'Gain','1/Iroll','Position',[90,38,165,72]);
    add_block('simulink/Math Operations/Gain',[path '/minus_k2'], ...
        'Gain','-k2','Position',[90,118,165,152]);
    add_block('simulink/Math Operations/Sum',[path '/Acceleration_Sum'], ...
        'Inputs','+++','Position',[215,62,245,128]);
    add_block('simulink/Continuous/Integrator',[path '/Rate_Integrator'], ...
        'InitialCondition','0','Position',[290,75,330,115]);
    add_block('simulink/Continuous/Integrator',[path '/Angle_Integrator'], ...
        'InitialCondition','0','Position',[385,75,425,115]);
    add_block('simulink/Math Operations/Gain',[path '/minus_k1'], ...
        'Gain','-k1','Orientation','left', ...
        'Position',[300,175,375,209]);
    add_block('simulink/Ports & Subsystems/Out1',[path '/psi'], ...
        'Port','1','Position',[485,82,515,102]);
    add_block('simulink/Ports & Subsystems/Out1',[path '/psi_dot'], ...
        'Port','2','Position',[385,28,415,48]);

    add_line(path,'u_roll/1','1_over_Iroll/1');
    add_line(path,'1_over_Iroll/1','Acceleration_Sum/1');
    add_line(path,'phi_dot/1','minus_k2/1');
    add_line(path,'minus_k2/1','Acceleration_Sum/2');
    add_line(path,'Acceleration_Sum/1','Rate_Integrator/1');
    add_line(path,'Rate_Integrator/1','Angle_Integrator/1');
    add_line(path,'Rate_Integrator/1','psi_dot/1','autorouting','smart');
    add_line(path,'Angle_Integrator/1','psi/1');
    add_line(path,'Angle_Integrator/1','minus_k1/1','autorouting','smart');
    add_line(path,'minus_k1/1','Acceleration_Sum/3','autorouting','smart');
end


function AddPitchDynamicsSubsystem(parent,name,position)
    path = [parent '/' name];
    add_block('simulink/Ports & Subsystems/Subsystem',path, ...
        'Position',position);
    Simulink.SubSystem.deleteContents(path);

    add_block('simulink/Ports & Subsystems/In1',[path '/u_pitch'], ...
        'Port','1','Position',[25,65,55,85]);
    add_block('simulink/Math Operations/Gain',[path '/1_over_Ipitch'], ...
        'Gain','1/Ipitch','Position',[90,58,165,92]);
    add_block('simulink/Math Operations/Sum',[path '/Acceleration_Sum'], ...
        'Inputs','++','Position',[215,62,245,108]);
    add_block('simulink/Continuous/Integrator',[path '/Rate_Integrator'], ...
        'InitialCondition','0','Position',[290,65,330,105]);
    add_block('simulink/Continuous/Integrator',[path '/Angle_Integrator'], ...
        'InitialCondition','0','Position',[385,65,425,105]);
    add_block('simulink/Math Operations/Gain',[path '/minus_k3'], ...
        'Gain','-k3','Orientation','left', ...
        'Position',[300,155,375,189]);
    add_block('simulink/Ports & Subsystems/Out1',[path '/theta'], ...
        'Port','1','Position',[485,72,515,92]);
    add_block('simulink/Ports & Subsystems/Out1',[path '/theta_dot'], ...
        'Port','2','Position',[385,20,415,40]);

    add_line(path,'u_pitch/1','1_over_Ipitch/1');
    add_line(path,'1_over_Ipitch/1','Acceleration_Sum/1');
    add_line(path,'Acceleration_Sum/1','Rate_Integrator/1');
    add_line(path,'Rate_Integrator/1','Angle_Integrator/1');
    add_line(path,'Rate_Integrator/1','theta_dot/1','autorouting','smart');
    add_line(path,'Angle_Integrator/1','theta/1');
    add_line(path,'Angle_Integrator/1','minus_k3/1','autorouting','smart');
    add_line(path,'minus_k3/1','Acceleration_Sum/2','autorouting','smart');
end


function AddYawDynamicsSubsystem(parent,name,position)
    path = [parent '/' name];
    add_block('simulink/Ports & Subsystems/Subsystem',path, ...
        'Position',position);
    Simulink.SubSystem.deleteContents(path);

    add_block('simulink/Ports & Subsystems/In1',[path '/u_yaw'], ...
        'Port','1','Position',[25,45,55,65]);
    add_block('simulink/Ports & Subsystems/In1',[path '/psi_dot'], ...
        'Port','2','Position',[25,125,55,145]);
    add_block('simulink/Math Operations/Gain',[path '/1_over_Iyaw'], ...
        'Gain','1/Iyaw','Position',[90,38,165,72]);
    add_block('simulink/Math Operations/Gain',[path '/minus_k5'], ...
        'Gain','-k5','Position',[90,118,165,152]);
    add_block('simulink/Math Operations/Sum',[path '/Acceleration_Sum'], ...
        'Inputs','+++','Position',[215,62,245,128]);
    add_block('simulink/Continuous/Integrator',[path '/Rate_Integrator'], ...
        'InitialCondition','0','Position',[290,75,330,115]);
    add_block('simulink/Continuous/Integrator',[path '/Angle_Integrator'], ...
        'InitialCondition','0','Position',[385,75,425,115]);
    add_block('simulink/Math Operations/Gain',[path '/minus_k4'], ...
        'Gain','-k4','Orientation','left', ...
        'Position',[300,175,375,209]);
    add_block('simulink/Ports & Subsystems/Out1',[path '/phi'], ...
        'Port','1','Position',[485,82,515,102]);
    add_block('simulink/Ports & Subsystems/Out1',[path '/phi_dot'], ...
        'Port','2','Position',[385,28,415,48]);

    add_line(path,'u_yaw/1','1_over_Iyaw/1');
    add_line(path,'1_over_Iyaw/1','Acceleration_Sum/1');
    add_line(path,'psi_dot/1','minus_k5/1');
    add_line(path,'minus_k5/1','Acceleration_Sum/2');
    add_line(path,'Acceleration_Sum/1','Rate_Integrator/1');
    add_line(path,'Rate_Integrator/1','Angle_Integrator/1');
    add_line(path,'Rate_Integrator/1','phi_dot/1','autorouting','smart');
    add_line(path,'Angle_Integrator/1','phi/1');
    add_line(path,'Angle_Integrator/1','minus_k4/1','autorouting','smart');
    add_line(path,'minus_k4/1','Acceleration_Sum/3','autorouting','smart');
end


function AddPulseSubsystem(parent,name,position)
    path = [parent '/' name];
    add_block('simulink/Ports & Subsystems/Subsystem',path, ...
        'Position',position);
    Simulink.SubSystem.deleteContents(path);

    add_block('simulink/Sources/Step',[path '/Step_Up'], ...
        'Time','1.0', ...
        'Position',[30,35,90,65]);
    add_block('simulink/Sources/Step',[path '/Step_Down'], ...
        'Time','1.1', ...
        'Position',[30,105,90,135]);
    SetStepLevels([path '/Step_Up'],'0','0');
    SetStepLevels([path '/Step_Down'],'0','0');
    add_block('simulink/Math Operations/Sum',[path '/Sum'], ...
        'Inputs','++','Position',[145,57,175,113]);
    add_block('simulink/Ports & Subsystems/Out1',[path '/v_t'], ...
        'Port','1','Position',[235,75,265,95]);

    add_line(path,'Step_Up/1','Sum/1');
    add_line(path,'Step_Down/1','Sum/2');
    add_line(path,'Sum/1','v_t/1');
end


function ConfigureOpenLoopPulseCase(model,activeAxis)
    pulseNames = {'Roll_Disturbance','Pitch_Disturbance','Yaw_Disturbance'};
    for j = 1:3
        if j == activeAxis
            ampUp = '0.5';
            ampDown = '-0.5';
        else
            ampUp = '0';
            ampDown = '0';
        end
        SetStepFinalValue([model '/' pulseNames{j} '/Step_Up'],ampUp);
        SetStepFinalValue([model '/' pulseNames{j} '/Step_Down'],ampDown);
    end
end


function BuildPDClosedLoopModel(model,T_orbit)
    ResetModel(model);
    set_param(model,'Solver','ode45', ...
        'StopTime',num2str(5*T_orbit,17), ...
        'MaxStep',num2str(T_orbit/300,17));

    rowY = [90,300,510];
    axisName = {'Roll','Pitch','Yaw'};
    angleName = {'psi','theta','phi'};

    for j = 1:3
        y = rowY(j);
        add_block('simulink/Sources/Constant', ...
            [model '/' axisName{j} '_Reference'], ...
            'Value','0','Position',[25,y,75,y+30]);
        add_block('simulink/Math Operations/Sum', ...
            [model '/' axisName{j} '_Error'], ...
            'Inputs','+-','Position',[125,y-5,155,y+35]);
        AddPDSubsystem(model,[axisName{j} '_PD'],[205,y-20,340,y+50]);
        AddPulseSubsystem(model,[axisName{j} '_Disturbance'], ...
            [385,y+45,505,y+115]);
        SetStepFinalValue([model '/' axisName{j} '_Disturbance/Step_Up'],'0.5');
        SetStepFinalValue([model '/' axisName{j} '_Disturbance/Step_Down'],'-0.5');
        add_block('simulink/Math Operations/Sum', ...
            [model '/' axisName{j} '_Torque_Sum'], ...
            'Inputs','++','Position',[545,y-5,575,y+35]);
        add_block('simulink/Ports & Subsystems/Out1', ...
            [model '/' angleName{j} '_Output'], ...
            'Position',[985,y+5,1015,y+25]);

        add_line(model,[axisName{j} '_Reference/1'], ...
            [axisName{j} '_Error/1']);
        add_line(model,[axisName{j} '_Error/1'], ...
            [axisName{j} '_PD/1']);
        add_line(model,[axisName{j} '_PD/1'], ...
            [axisName{j} '_Torque_Sum/1']);
        add_line(model,[axisName{j} '_Disturbance/1'], ...
            [axisName{j} '_Torque_Sum/2'],'autorouting','smart');
    end

    add_block('simulink/Signal Routing/Mux',[model '/Torque_Mux'], ...
        'Inputs','3','Position',[630,165,635,485]);
    AddStateSpacePlantSubsystem(model,'MIMO_Gravity_Gradient_Plant', ...
        [700,240,865,410]);
    add_block('simulink/Signal Routing/Demux',[model '/Angle_Demux'], ...
        'Outputs','3','Position',[920,165,925,485]);
    add_block('simulink/Sinks/Scope',[model '/Closed_Loop_Scope'], ...
        'Position',[985,370,1080,420]);

    for j = 1:3
        add_line(model,[axisName{j} '_Torque_Sum/1'], ...
            sprintf('Torque_Mux/%d',j));
    end
    add_line(model,'Torque_Mux/1','MIMO_Gravity_Gradient_Plant/1');
    add_line(model,'MIMO_Gravity_Gradient_Plant/1','Angle_Demux/1');
    add_line(model,'MIMO_Gravity_Gradient_Plant/1','Closed_Loop_Scope/1');

    for j = 1:3
        add_line(model,sprintf('Angle_Demux/%d',j), ...
            [angleName{j} '_Output/1']);
        add_line(model,sprintf('Angle_Demux/%d',j), ...
            [axisName{j} '_Error/2'],'autorouting','smart');
    end

    save_system(model,[model '.slx']);
end


function AddPDSubsystem(parent,name,position)
    path = [parent '/' name];
    add_block('simulink/Ports & Subsystems/Subsystem',path, ...
        'Position',position);
    Simulink.SubSystem.deleteContents(path);

    add_block('simulink/Ports & Subsystems/In1',[path '/Error'], ...
        'Port','1','Position',[25,80,55,100]);
    add_block('simulink/Math Operations/Gain',[path '/Proportional_kp'], ...
        'Gain','kp','Position',[100,40,175,75]);
    add_block('simulink/Continuous/Derivative',[path '/Derivative'], ...
        'Position',[100,120,175,155]);
    add_block('simulink/Math Operations/Gain',[path '/Derivative_kd'], ...
        'Gain','kd','Position',[220,120,295,155]);
    add_block('simulink/Math Operations/Sum',[path '/PD_Sum'], ...
        'Inputs','++','Position',[345,72,375,128]);
    add_block('simulink/Ports & Subsystems/Out1',[path '/Control_Torque'], ...
        'Port','1','Position',[435,90,465,110]);

    add_line(path,'Error/1','Proportional_kp/1');
    add_line(path,'Error/1','Derivative/1');
    add_line(path,'Derivative/1','Derivative_kd/1');
    add_line(path,'Proportional_kp/1','PD_Sum/1');
    add_line(path,'Derivative_kd/1','PD_Sum/2');
    add_line(path,'PD_Sum/1','Control_Torque/1');
end


function AddStateSpacePlantSubsystem(parent,name,position)
    path = [parent '/' name];
    add_block('simulink/Ports & Subsystems/Subsystem',path, ...
        'Position',position);
    Simulink.SubSystem.deleteContents(path);

    add_block('simulink/Ports & Subsystems/In1',[path '/Torque_Vector'], ...
        'Port','1','Position',[25,80,55,100]);
    add_block('simulink/Continuous/State-Space',[path '/Plant'], ...
        'A','A','B','B','C','C','D','Dss','X0','zeros(6,1)', ...
        'Position',[110,55,255,125]);
    add_block('simulink/Ports & Subsystems/Out1',[path '/Euler_Angles'], ...
        'Port','1','Position',[315,80,345,100]);

    add_line(path,'Torque_Vector/1','Plant/1');
    add_line(path,'Plant/1','Euler_Angles/1');
end


function ExportDisturbanceSignalPlot()
    t = [0,0.999999,1.0,1.1,1.100001,2.0];
    v = [0,0,0.5,0.5,0,0];

    fig = figure('Color','w','Position',[100,100,900,500]);
    stairs(t,v,'LineWidth',1.8,'Color',[0,0.35,0.70]);
    grid on;
    box on;
    xlim([0,2]);
    ylim([-0.05,0.55]);
    xlabel('Time, t (s)','Interpreter','latex');
    ylabel('Disturbance torque, $v(t)$ (N m)','Interpreter','latex');
    title('Two-Step Disturbance Signal','Interpreter','latex');
    set(gca,'FontName','Times New Roman','FontSize',11,'LineWidth',0.9);

    exportgraphics(fig,'attitude_fig_4a_Disturbance_Signal.png', ...
        'Resolution',300);
    exportgraphics(fig,'attitude_fig_4a_Disturbance_Signal.pdf', ...
        'ContentType','vector');
    savefig(fig,'attitude_fig_4a_Disturbance_Signal.fig');
end


function ExportResponsePlot(t,anglesDeg,T_orbit,activeAxis)
    colors = [0.80,0.10,0.10; 0.05,0.35,0.75; 0.10,0.10,0.10];
    styles = {'-','--','-.'};
    labels = {'Roll, $\psi$','Pitch, $\theta$','Yaw, $\phi$'};

    fig = figure('Color','w','Position',[100,100,1000,580]);
    hold on;
    for j = 1:3
        plot(t/T_orbit,anglesDeg(:,j), ...
            'LineStyle',styles{j},'Color',colors(j,:), ...
            'LineWidth',1.5,'DisplayName',labels{j});
    end
    grid on;
    box on;
    xlim([0,5]);
    xlabel('Elapsed time (orbital periods)','Interpreter','latex');
    ylabel('Euler angle relative to LVLH (deg)','Interpreter','latex');
    title(sprintf('%s-Axis Disturbance Response: 0.5 N m from 1.0 to 1.1 s', ...
        [upper(activeAxis(1)),activeAxis(2:end)]),'Interpreter','none');
    legend('Location','best','Interpreter','latex');
    set(gca,'FontName','Times New Roman','FontSize',11,'LineWidth',0.9);

    baseName = ['attitude_fig_5_' upper(activeAxis(1)) activeAxis(2:end) ...
        '_Disturbance_Response'];
    exportgraphics(fig,[baseName '.png'],'Resolution',300);
    exportgraphics(fig,[baseName '.pdf'],'ContentType','vector');
    savefig(fig,[baseName '.fig']);
end


function ApplyPresentationSettings(model)
    % Explicit opaque masks remove previews even when the preview preference
    % differs between MATLAB releases. Ports and dynamics remain unchanged.
    blocks = find_system(model,'LookUnderMasks','all','Type','Block');
    selfLabeled = {'Sum','Gain','Integrator','Derivative','Mux','Demux','StateSpace'};
    for j = 1:numel(blocks)
        set_param(blocks{j},'FontSize','12');
        if any(strcmp(get_param(blocks{j},'BlockType'),selfLabeled))
            set_param(blocks{j},'ShowName','off');
        end
        hilite_system(blocks{j},'none');
    end
    subs = find_system(model,'LookUnderMasks','all', ...
        'FollowLinks','on','BlockType','SubSystem');
    for j = 1:numel(subs)
        name = get_param(subs{j},'Name');
        if contains(name,'Dynamics')
            label = strrep(name,'_',' ');
        elseif contains(name,'Disturbance')
            label = 'Disturbance\nv(t)';
        elseif contains(name,'_PD')
            label = 'PD controller\nkp + kd s';
        else
            label = 'Coupled plant\nG(s)';
        end
        mask = Simulink.Mask.get(subs{j});
        if isempty(mask), mask = Simulink.Mask.create(subs{j}); end
        mask.Display = ['disp(''' label ''');'];
        mask.IconOpaque = 'opaque';
        mask.IconFrame = 'on';
        set_param(subs{j},'ShowName','off');
    end
    save_system(model);
end

function ExportSimulinkDiagram(systemPath,baseName)
    open_system(systemPath,'force');
    drawnow;
    print(['-s' systemPath],'-dpng','-r300',[baseName '.png']);
    print(['-s' systemPath],'-dpdf',[baseName '.pdf']);
end


function InstallModelData(model,data)
    workspace = get_param(model,'ModelWorkspace');
    workspace.DataSource = 'Model File';
    names = fieldnames(data);
    for j = 1:numel(names)
        assignin(workspace,names{j},data.(names{j}));
    end
    save_system(model);
end


function x = ExactPulseState(A,b,t)
    % Exact response to 0.5*[H(t-1)-H(t-1.1)] using an augmented exponential.
    % A has six distinct imaginary eigenvalues for the adopted inertia set.
    t = t(:);
    x = zeros(numel(t),6);
    augmented = [A,0.5*b;zeros(1,7)];
    initial = [zeros(6,1);1];
    during = find(t>=1 & t<1.1);
    for j = during.'
        q = expm(augmented*(t(j)-1))*initial;
        x(j,:) = q(1:6).';
    end
    qEnd = expm(augmented*0.1)*initial;
    after = t>=1.1;
    [V,L] = eig(A);
    coefficients = V\qEnd(1:6);
    modes = exp(diag(L)*(t(after).'-1.1));
    x(after,:) = real(V*bsxfun(@times,coefficients,modes)).';
end


function SetStepLevels(blockPath,initialValue,finalValue)
    % R2026a renamed Before/After to InitialValue/FinalValue. Use the new
    % names when available and retain compatibility with older releases.
    try
        set_param(blockPath,'InitialValue',initialValue, ...
            'FinalValue',finalValue);
    catch
        set_param(blockPath,'Before',initialValue,'After',finalValue);
    end
end


function SetStepFinalValue(blockPath,finalValue)
    try
        set_param(blockPath,'FinalValue',finalValue);
    catch
        set_param(blockPath,'After',finalValue);
    end
end


function ResetModel(model)
    load_system('simulink');
    if bdIsLoaded(model)
        assert(strcmp(get_param(model,'Dirty'),'off'), ...
            'Save or close the edited model %s before regenerating.',model);
        close_system(model,0);
    end
    assert(~isfile([model '.slx']), ...
        'A model already exists in this run folder: %s',model);
    new_system(model);
    open_system(model);
    set_param(model,'ScreenColor','white');
end


function ExportArchitectureFigures()
    diagrams = jsondecode('[{"name":"attitude_fig_2_Architecture","limits":[0,12,0,5],"boxes":[{"x":3.5,"y":3.5,"w":3,"h":1,"label":"Roll dynamics\n(two integrators)"},{"x":3.5,"y":0.7,"w":3,"h":1,"label":"Yaw dynamics\n(two integrators)"},{"x":8.4,"y":2,"w":2.6,"h":1,"label":"Pitch dynamics\n(two integrators)"}],"circles":[],"edges":[{"points":[[0.4,4],[3.5,4]]},{"points":[[6.5,4],[11.6,4]]},{"points":[[0.4,1.2],[3.5,1.2]]},{"points":[[6.5,1.2],[11.6,1.2]]},{"points":[[4.3,3.5],[4.3,1.7]]},{"points":[[5.7,1.7],[5.7,3.5]]},{"points":[[7,2.5],[8.4,2.5]]},{"points":[[11,2.5],[11.8,2.5]]}],"labels":[{"x":1.7,"y":4.35,"text":"$u_{\\mathrm{roll}}$ (N m)","size":16},{"x":10.4,"y":4.35,"text":"$\\psi$ (rad)","size":16},{"x":1.7,"y":1.55,"text":"$u_{\\mathrm{yaw}}$ (N m)","size":16},{"x":10.4,"y":1.55,"text":"$\\phi$ (rad)","size":16},{"x":3.83,"y":2.6,"text":"$\\dot\\psi$","size":18},{"x":6.18,"y":2.6,"text":"$\\dot\\phi$","size":18},{"x":7.65,"y":2.85,"text":"$u_{\\mathrm{pitch}}$","size":15},{"x":11.52,"y":2.85,"text":"$\\theta$","size":18},{"x":6,"y":0.25,"text":"Rate coupling is internal to the roll and yaw acceleration sums.","size":15}],"dots":[]},{"name":"attitude_fig_6_Architecture","limits":[0,12,0,4.5],"boxes":[{"x":3.1,"y":2,"w":2.4,"h":1,"label":"PD controllers\n$(k_p+k_d s)I_3$"},{"x":7.5,"y":2,"w":2,"h":1,"label":"Coupled plant\n$G(s)$"}],"circles":[{"x":2,"y":2.5,"r":0.22},{"x":6.6,"y":2.5,"r":0.22}],"edges":[{"points":[[0.4,2.5],[1.78,2.5]]},{"points":[[2.22,2.5],[3.1,2.5]]},{"points":[[5.5,2.5],[6.38,2.5]]},{"points":[[6.82,2.5],[7.5,2.5]]},{"points":[[9.5,2.5],[11.6,2.5]]},{"points":[[6.6,3.9],[6.6,2.72]]},{"points":[[10.3,2.5],[10.3,0.65],[2,0.65],[2,2.28]]}],"labels":[{"x":1,"y":3,"text":"$\\mathbf{r}=\\mathbf{0}$","size":16},{"x":2.65,"y":2.88,"text":"$\\mathbf{e}$","size":16},{"x":5.95,"y":2.88,"text":"$\\mathbf{u}_c$","size":16},{"x":7.16,"y":2.88,"text":"$\\mathbf{u}$","size":16},{"x":10.7,"y":3.12,"text":"$\\mathbf{y}=[\\psi,\\theta,\\phi]^T$","size":16},{"x":7.1,"y":3.85,"text":"$\\mathbf{d}$ (N m)","size":16},{"x":1.6,"y":2.75,"text":"+","size":17},{"x":1.72,"y":2.08,"text":"-","size":19},{"x":6.22,"y":2.75,"text":"+","size":17},{"x":6.92,"y":2.92,"text":"+","size":17},{"x":6,"y":0.27,"text":"Unity feedback on all three Euler angles; signals ordered roll, pitch, yaw.","size":15}],"dots":[{"x":10.3,"y":2.5}]}]');
    for k = 1:numel(diagrams)
        d = diagrams(k);
        fig = figure('Color','w','Position',[80,80,1200,100*d.limits(4)]);
        ax = axes(fig,'Position',[0.02,0.03,0.96,0.94]);
        hold(ax,'on'); axis(ax,d.limits.'); axis(ax,'equal'); axis(ax,'off');
        for j = 1:numel(d.boxes)
            b = d.boxes(j);
            rectangle(ax,'Position',[b.x,b.y,b.w,b.h],'LineWidth',1.3);
            text(ax,b.x+b.w/2,b.y+b.h/2,split(string(b.label),newline), ...
                'HorizontalAlignment','center','VerticalAlignment','middle', ...
                'FontSize',17,'Interpreter','latex');
        end
        for j = 1:numel(d.circles)
            s = d.circles(j);
            rectangle(ax,'Position',[s.x-s.r,s.y-s.r,2*s.r,2*s.r], ...
                'Curvature',[1,1],'LineWidth',1.3);
        end
        for j = 1:numel(d.edges)
            points = d.edges(j).points;
            plot(ax,points(:,1),points(:,2),'k-','LineWidth',1.2);
            direction = points(end,:)-points(end-1,:);
            direction = direction/norm(direction);
            normal = [-direction(2),direction(1)];
            tip = points(end,:);
            head = [tip;tip-0.14*direction+0.055*normal; ...
                tip-0.14*direction-0.055*normal];
            patch(ax,head(:,1),head(:,2),'k','EdgeColor','k');
        end
        for j = 1:numel(d.labels)
            t = d.labels(j);
            text(ax,t.x,t.y,t.text,'HorizontalAlignment','center', ...
                'VerticalAlignment','middle','FontSize',t.size,'Interpreter','latex');
        end
        for j = 1:numel(d.dots)
            plot(ax,d.dots(j).x,d.dots(j).y,'ko','MarkerFaceColor','k','MarkerSize',3);
        end
        exportgraphics(fig,[d.name '.pdf'],'ContentType','vector');
        exportgraphics(fig,[d.name '.png'],'Resolution',300);
        savefig(fig,[d.name '.fig']);
    end
end
