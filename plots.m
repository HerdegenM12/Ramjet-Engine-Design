%% Setup
% The sweeps always start from case 7, even when main.m runs case 8.
thisFolder = fileparts(mfilename('fullpath'));
if isempty(thisFolder), thisFolder = pwd; end
addpath(thisFolder);
outputFolder = fullfile(thisFolder,'results');
if ~isfolder(outputFolder), mkdir(outputFolder); end

base.z_m = 4300;
base.M1 = 2.4;
base.eta_d = 0.92;
base.M2 = 0.15;
base.Tt3max_K = 2400;
base.qf_Jpkg = 43.2e6;
base.eta_n = 0.94;
base.Ae_m2 = 0.015;

step7 = ramjet_model(base);
step8Input = base;
step8Input.M2 = 0.40;
step8 = ramjet_model(step8Input);

fprintf('\nRunning the cycle and performance plots\n');
fprintf('Mach and altitude sweeps use M2 = 0.15.\n');w

%% Cycle diagrams
% Integrate the assigned T-s equations using small entropy steps.
plotTS(step7,7,outputFolder);
plotTS(step8,8,outputFolder);

%% Atmosphere comparison
isaFile = fullfile(thisFolder,'International Standard Atmosphere-3(1).xlsx');
legacyIsaFile = fullfile(thisFolder,'isa_data.csv');
if isfile(isaFile)
    isaData = readmatrix(isaFile,'Sheet','Sheet1','Range','B4:D45');
elseif isfile(legacyIsaFile)
    isaData = readmatrix(legacyIsaFile);
else
    error('plots:MissingISAData', ...
        'Place the supplied atmosphere workbook or isa_data.csv beside plots.m.');
end

if size(isaData,2) < 3
    error('plots:InvalidISAData','Expected columns for altitude, temperature, and pressure.');
end
isaData = isaData(:,1:3);
isaData = isaData(all(isfinite(isaData),2),:);
if isempty(isaData)
    error('plots:InvalidISAData','The atmosphere file contains no numeric data rows.');
end

zISA = isaData(:,1);
TISA = isaData(:,2);
pISA_kPa = isaData(:,3);

zModel = linspace(0,max(zISA),1001)';
[TModel,pModel_kPa] = assignmentAtmosphere(zModel);
[TModelAtISA,pModelAtISA] = assignmentAtmosphere(zISA);

fig = newFigure();
plot(TModel,zModel/1000,'LineWidth',2.2,'DisplayName','Project atmosphere model');
hold on;
plot(TISA,zISA/1000,'o-','LineWidth',1.3,'MarkerSize',3.5, ...
    'DisplayName','Provided International Standard Atmosphere');
xlabel('Temperature, T (K)');
ylabel('Altitude, z (km)');
title('Part (b): Atmospheric temperature comparison');
xlim([0 300]);
ylim([0 max(zISA)/1000]);
finishFigure();
savePlot(fig,outputFolder,'temperature_profile');

fig = newFigure();
plot(pModel_kPa,zModel/1000,'LineWidth',2.2, ...
    'DisplayName','Project atmosphere model');
hold on;
plot(pISA_kPa,zISA/1000,'o-','LineWidth',1.3,'MarkerSize',3.5, ...
    'DisplayName','Provided International Standard Atmosphere');
xlabel('Static pressure, p (kPa)');
ylabel('Altitude, z (km)');
title('Part (b): Atmospheric pressure comparison');
xlim([0 110]);
ylim([0 max(zISA)/1000]);
finishFigure();
savePlot(fig,outputFolder,'pressure_profile');

fprintf('\nAtmosphere comparison plotted.\n');
fprintf('T model minus ISA: RMS = %.2f K, maximum absolute = %.2f K\n', ...
    sqrt(mean((TModelAtISA-TISA).^2)),max(abs(TModelAtISA-TISA)));
fprintf('p model minus ISA: RMS = %.2f kPa, maximum absolute = %.2f kPa\n', ...
    sqrt(mean((pModelAtISA-pISA_kPa).^2)),max(abs(pModelAtISA-pISA_kPa)));

%% Mach sweep
M1Values = (0.8:0.02:5.0)';
nM = numel(M1Values);
ThrustMach_N = NaN(nM,1);
TSFCMach_raw = NaN(nM,1);
EtaMach = NaN(nM,1);
M3Mach = NaN(nM,1);
Tt3Mach_K = NaN(nM,1);
ThermalChokeMach = false(nM,1);
NozzleChokeMach = false(nM,1);

for k = 1:nM
    trial = base;
    trial.M1 = M1Values(k);
    result = ramjet_model(trial);
    ThrustMach_N(k) = result.performance.totalThrust_N;
    TSFCMach_raw(k) = result.performance.TSFC_kg_per_Nhr;
    EtaMach(k) = result.performance.overallEfficiency;
    M3Mach(k) = result.states(3).Mach;
    Tt3Mach_K(k) = result.states(3).Tt_K;
    ThermalChokeMach(k) = result.flags.combustorThermallyChoked;
    NozzleChokeMach(k) = result.flags.nozzleChoked;
end

TSFCMach_plot = TSFCMach_raw;
TSFCMach_plot(ThrustMach_N <= 0) = NaN;

plotSweep(M1Values,EtaMach,base.M1,step7.performance.overallEfficiency, ...
    'Flight Mach number, M_1','Overall efficiency, \eta_o (-)', ...
    'Part (c-i): Overall efficiency vs. flight Mach number', ...
    'mach_efficiency',outputFolder,[],[0.8 5.0]);
plotSweep(M1Values,ThrustMach_N,base.M1,step7.performance.totalThrust_N, ...
    'Flight Mach number, M_1','Net thrust, T (N)', ...
    'Part (c-ii): Thrust vs. flight Mach number', ...
    'mach_thrust',outputFolder,[],[0.8 5.0]);
plotSweep(M1Values,TSFCMach_plot,base.M1,step7.performance.TSFC_kg_per_Nhr, ...
    'Flight Mach number, M_1','TSFC ((kg/hr)/N)', ...
    'Part (c-iii): TSFC vs. flight Mach number', ...
    'mach_tsfc',outputFolder,[],[0.8 5.0]);

[etaMax,idxEta] = max(EtaMach);
[thrustMax,idxThrust] = max(ThrustMach_N);
[tsfcMin,idxTSFC] = min(TSFCMach_plot,[],'omitnan');
fprintf('\nMach sweep: %d cases (step 0.02)\n',nM);
fprintf('Max eta_o = %.4f at M1 = %.2f\n',etaMax,M1Values(idxEta));
fprintf('Max thrust = %.1f N at M1 = %.2f\n',thrustMax,M1Values(idxThrust));
fprintf('Min positive-thrust TSFC = %.5f (kg/hr)/N at M1 = %.2f\n', ...
    tsfcMin,M1Values(idxTSFC));
fprintf('Thermally choked cases = %d; nonpositive-thrust cases = %d.\n', ...
    nnz(ThermalChokeMach),nnz(ThrustMach_N<=0));

%% Altitude sweep
zValues_m = (2000:100:30000)';
nZ = numel(zValues_m);
ThrustAlt_N = NaN(nZ,1);
TSFCAlt_raw = NaN(nZ,1);
EtaAlt = NaN(nZ,1);
M3Alt = NaN(nZ,1);
Tt3Alt_K = NaN(nZ,1);
ThermalChokeAlt = false(nZ,1);
NozzleChokeAlt = false(nZ,1);

for k = 1:nZ
    trial = base;
    trial.z_m = zValues_m(k);
    result = ramjet_model(trial);
    ThrustAlt_N(k) = result.performance.totalThrust_N;
    TSFCAlt_raw(k) = result.performance.TSFC_kg_per_Nhr;
    EtaAlt(k) = result.performance.overallEfficiency;
    M3Alt(k) = result.states(3).Mach;
    Tt3Alt_K(k) = result.states(3).Tt_K;
    ThermalChokeAlt(k) = result.flags.combustorThermallyChoked;
    NozzleChokeAlt(k) = result.flags.nozzleChoked;
end

TSFCAlt_plot = TSFCAlt_raw;
TSFCAlt_plot(ThrustAlt_N <= 0) = NaN;
zValues_km = zValues_m/1000;
modelTransition_km = 7.958;

plotSweep(zValues_km,EtaAlt,base.z_m/1000,step7.performance.overallEfficiency, ...
    'Flight altitude, z (km)','Overall efficiency, \eta_o (-)', ...
    'Part (d-i): Overall efficiency vs. altitude', ...
    'altitude_efficiency',outputFolder,modelTransition_km,[2 30]);
plotSweep(zValues_km,ThrustAlt_N,base.z_m/1000,step7.performance.totalThrust_N, ...
    'Flight altitude, z (km)','Net thrust, T (N)', ...
    'Part (d-ii): Thrust vs. altitude', ...
    'altitude_thrust',outputFolder,modelTransition_km,[2 30]);
plotSweep(zValues_km,TSFCAlt_plot,base.z_m/1000,step7.performance.TSFC_kg_per_Nhr, ...
    'Flight altitude, z (km)','TSFC ((kg/hr)/N)', ...
    'Part (d-iii): TSFC vs. altitude', ...
    'altitude_tsfc',outputFolder,modelTransition_km,[2 30]);

fprintf('\nAltitude sweep: %d cases (step 100 m)\n',nZ);
fprintf('Thrust at z=2 km = %.1f N; thrust at z=30 km = %.1f N.\n', ...
    ThrustAlt_N(1),ThrustAlt_N(end));
fprintf('Thermally choked cases = %d; nonpositive-thrust cases = %d.\n', ...
    nnz(ThermalChokeAlt),nnz(ThrustAlt_N<=0));
fprintf('\nSaved 10 PDF figures.\n');
fprintf('Outputs saved in %s\n',outputFolder);

%% Plot functions
function plotTS(result,caseNumber,outputFolder)
    states = result.states;
    s = [states.sMinusS1_JpkgK];
    T = [states.T_K];

    % Follow the assigned dT/ds equations from the starting state.
    ds = 1; % J/(kg K)
    [s23,T23] = stepIsobar(s(2),s(3),T(2),ds,true);
    [s41,T41] = stepIsobar(s(5),s(1),T(5),ds,false);

    % Repeat with half-size steps to check convergence.
    [~,T23half] = stepIsobar(s(2),s(3),T(2),ds/2,true);
    [~,T41half] = stepIsobar(s(5),s(1),T(5),ds/2,false);
    convergence23 = abs(T23(end)-T23half(end));
    convergence41 = abs(T41(end)-T41half(end));

    % The state points come directly from the validated engine model.
    deltaT23 = T23(end)-T(3);
    deltaT41 = T41(end)-T(1);

    fig = figure('Visible','off','Color','w','Position',[100 100 900 580]);
    ax = axes('Parent',fig,'Position',[0.12 0.23 0.83 0.68]);
    hold(ax,'on');

    h12 = plot(ax,s(1:2),T(1:2),'LineWidth',1.8);
    h23 = plot(ax,s23,T23,'LineWidth',2);
    h34 = plot(ax,[s(3) s(5)],[T(3) T(5)],'LineWidth',1.8);
    h41 = plot(ax,s41,T41,'LineWidth',2);

    ids = [1 2 3 5];
    hStates = plot(ax,s(ids),T(ids),'ko','MarkerFaceColor','k','MarkerSize',6);
    hEnds = plot(ax,[s23(end) s41(end)],[T23(end) T41(end)],'ko', ...
        'MarkerFaceColor','w','MarkerSize',6);

    for k = 1:numel(ids)
        idx = ids(k);
        text(ax,s(idx),T(idx),['  ' states(idx).Name], ...
            'FontSize',11,'FontWeight','bold','VerticalAlignment','bottom');
    end

    xlabel(ax,'Relative entropy, s - s_1 (J/(kg K))');
    ylabel(ax,'Static temperature, T (K)');
    title(ax,sprintf('T-s diagram, case %d (M_2 = %.2f)', ...
        caseNumber,result.input.M2),'FontWeight','normal');
    legend(ax,[h12 h23 h34 h41 hStates hEnds], ...
        {'1-2 diffuser','2-3 constant pressure','3-4 nozzle', ...
         '4-1 constant pressure','Calculated states','Numerical curve endpoints'}, ...
        'Location','northwest','FontSize',9);

    xAll = [s(ids) s23 s41];
    yAll = [T(ids) T23 T41];
    xRange = max(xAll)-min(xAll);
    yRange = max(yAll)-min(yAll);
    xlim(ax,[min(xAll)-0.05*xRange max(xAll)+0.08*xRange]);
    ylim(ax,[min(yAll)-0.07*yRange max(yAll)+0.09*yRange]);
    grid(ax,'on');
    box(ax,'on');
    set(ax,'FontSize',11,'GridAlpha',0.15);

    note = sprintf(['Euler steps: ds <= %.1f J/(kg K); half-step changes: %.2f K, %.2f K.\n' ...
        'Endpoint temperature differences: 2-3 = %+.1f K, 4-1 = %+.1f K.'], ...
        ds,convergence23,convergence41,deltaT23,deltaT41);
    annotation(fig,'textbox',[0.10 0.025 0.84 0.15], ...
        'String',note,'EdgeColor','none','FontSize',9, ...
        'HorizontalAlignment','center');

    savePlot(fig,outputFolder,sprintf('ts_case%d',caseNumber));
    fprintf('Case %d: ds = %.1f; half-step T changes: 2-3 = %.3f, 4-1 = %.3f K\n', ...
        caseNumber,ds,convergence23,convergence41);
    fprintf('          End T - state T: 2-3 = %+.2f K, 4-1 = %+.2f K\n', ...
        deltaT23,deltaT41);
end

function [sGrid,TGrid] = stepIsobar(sStart,sEnd,TStart,dsMax,variableCp)
    n = max(1,ceil(abs(sEnd-sStart)/dsMax));
    sGrid = linspace(sStart,sEnd,n+1);
    TGrid = zeros(size(sGrid));
    TGrid(1) = TStart;

    for k = 1:n
        if variableCp
            cp = 986+0.179*TGrid(k);
        else
            cp = 1004;
        end
        ds = sGrid(k+1)-sGrid(k);
        TGrid(k+1) = TGrid(k)+(TGrid(k)/cp)*ds;
    end
end

function [T_K,p_kPa] = assignmentAtmosphere(z_m)
    T_K = NaN(size(z_m));
    p_kPa = NaN(size(z_m));
    lo = z_m <= 7958;
    fac = 1-(1.4-1)/1.4.*(z_m(lo)/8404);
    T_K(lo) = 288.*fac;
    p_kPa(lo) = 101.3.*fac.^(1.4/(1.4-1));
    hi = ~lo;
    T_K(hi) = 210;
    p_kPa(hi) = 33.6.*exp(-(z_m(hi)-7958)/6605);
end

function plotSweep(x,y,baseX,baseY,xLabel,yLabel,plotTitle,stem,outputFolder,transitionX,xLimits)
    fig = newFigure();
    plot(x,y,'-','LineWidth',2.2,'DisplayName','Engine model');
    hold on;
    plot(baseX,baseY,'ko','MarkerFaceColor',[1 0.67 0.15], ...
        'MarkerSize',8,'DisplayName','Step 7 baseline');
    if ~isempty(transitionX)
        transitionLine = xline(transitionX,':','Model atmosphere transition', ...
            'LineWidth',1.2,'LabelVerticalAlignment','bottom');
        transitionLine.Annotation.LegendInformation.IconDisplayStyle = 'off';
    end
    xlabel(xLabel);
    ylabel(yLabel);
    title(plotTitle);
    xlim(xLimits);
    finishFigure();
    savePlot(fig,outputFolder,stem);
end

function fig = newFigure()
    fig = figure('Visible','off','Color','w','Position',[120 100 920 620]);
end

function finishFigure()
    grid on;
    box on;
    set(gca,'FontSize',11,'LineWidth',0.9);
    legend('Location','best','FontSize',10);
end

function savePlot(fig,outputFolder,stem)
    pdfFile = fullfile(outputFolder,[stem '.pdf']);
    try
        exportgraphics(fig,pdfFile,'ContentType','image','Resolution',180);
    catch ME
        warning('PDF export with exportgraphics failed: %s. Trying print instead.',ME.message);
        print(fig,pdfFile,'-dpdf','-r180');
    end
    close(fig);
end
