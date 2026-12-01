function result = ramjet_model(in)
% Ramjet calculations using the equations from the project handout.
% Temperatures are in K and pressures are kept in Pa internally.

%% Constants
R = 286.9;
gammaCold = 1.40;
gammaHot = 1.30;
cpCold = gammaCold*R/(gammaCold-1);
cpA = 986;
cpB = 0.179;
g0 = 9.8;

required = {'z_m','M1','eta_d','M2','Tt3max_K', ...
            'qf_Jpkg','eta_n','Ae_m2'};
for k = 1:numel(required)
    name = required{k};
    if ~isfield(in,name) || ~isnumeric(in.(name)) || ...
            ~isscalar(in.(name)) || ~isfinite(in.(name))
        error('ramjet_model:InvalidInput', ...
              'Input "%s" must be a finite numeric scalar.', name);
    end
end
if in.z_m < 0 || in.M1 <= 0 || in.M2 <= 0 || ...
        in.Tt3max_K <= 0 || in.qf_Jpkg <= 0 || in.Ae_m2 <= 0 || ...
        in.eta_d <= 0 || in.eta_d > 1 || ...
        in.eta_n <= 0 || in.eta_n > 1
    error('ramjet_model:InvalidRange', ...
          'Check altitude, Mach numbers, temperatures, area, and efficiencies.');
end

z = in.z_m;
M1 = in.M1;
M2 = in.M2;
etaD = in.eta_d;
etaN = in.eta_n;
Ae = in.Ae_m2;
qf = in.qf_Jpkg;
Tt3max = in.Tt3max_K;

%% Ambient conditions
Ts = 288;
ps = 101.3e3;
zStar = 8404;
zTransition = 7958;
% The project uses an isothermal atmosphere above 7958 m.
if z <= zTransition
    atmosphereFactor = 1-(gammaCold-1)/gammaCold*(z/zStar);
    T1 = Ts*atmosphereFactor;
    p1 = ps*atmosphereFactor^(gammaCold/(gammaCold-1));
else
    T1 = 210;
    p1 = 33.6e3*exp(-(z-zTransition)/6605);
end

Tt1 = T1*(1+(gammaCold-1)/2*M1^2);
pt1 = p1*(1+(gammaCold-1)/2*M1^2)^(gammaCold/(gammaCold-1));
a1 = sqrt(gammaCold*R*T1);
V1 = M1*a1;
s1 = 0;

%% Diffuser
Tt2 = Tt1;
T2 = Tt2/(1+(gammaCold-1)/2*M2^2);
pt2 = p1*(1+etaD*(gammaCold-1)/2*M1^2)^(gammaCold/(gammaCold-1));
p2 = pt2/(1+(gammaCold-1)/2*M2^2)^(gammaCold/(gammaCold-1));
a2 = sqrt(gammaCold*R*T2);
V2 = M2*a2;

ds12 = cpCold*log(Tt2/Tt1)-R*log(pt2/pt1);
s2 = s1+ds12;

%% Combustor
g = gammaHot;
Tt3choked = Tt2*(1+g*M2^2)^2 / ...
    (2*(g+1)*M2^2*(1+(g-1)/2*M2^2));

if Tt3max < Tt2-1e-8
    error('ramjet_model:TemperatureLimit', ...
          ['Combustor exit temperature limit is below incoming total ' ...
           'temperature. The specified heat-addition model is not applicable.']);
end

% Heat addition stops at either the choking limit or the material limit.
if Tt3choked <= Tt3max
    combustorThermallyChoked = true;
    Tt3 = max(Tt2,Tt3choked); % roundoff guard at M2=1
    M3 = 1.0;
else
    combustorThermallyChoked = false;
    Tt3 = Tt3max;
    % Solve the combustor quadratic for M3 squared.
    C = (Tt3/Tt2)*(1+(g-1)/2*M2^2)*M2^2/(1+g*M2^2)^2;
    Acoef = C*g^2-(g-1)/2;
    Bcoef = 2*C*g-1;
    Ccoef = C;

    if abs(Acoef) < 1e-13
        xCandidates = -Ccoef/Bcoef;
    else
        xCandidates = roots([Acoef, Bcoef, Ccoef]);
    end
    xCandidates = xCandidates(abs(imag(xCandidates)) < 1e-8);
    xCandidates = real(xCandidates);
    xCandidates = xCandidates(xCandidates > 0);
    machCandidates = sqrt(xCandidates);
    machTol = 1e-7;
    if M2 < 1
        machCandidates = machCandidates( ...
            machCandidates >= M2-machTol & machCandidates <= 1+machTol);
    else
        machCandidates = machCandidates( ...
            machCandidates >= 1-machTol & machCandidates <= M2+machTol);
    end
    if isempty(machCandidates)
        error('ramjet_model:CombustorRoot', ...
              'No physically allowable M3 root was found.');
    end
    [~, rootIndex] = min(abs(machCandidates-M2));
    M3 = machCandidates(rootIndex);
end

q23 = cpA*(Tt3-Tt2)+cpB/2*(Tt3^2-Tt2^2); % J/kg

T3 = Tt3/(1+(g-1)/2*M3^2);
p3 = p2;
pt3 = p3*(1+(g-1)/2*M3^2)^(g/(g-1));
cp3 = cpA+cpB*T3;
a3 = sqrt(g*R*T3);
V3 = M3*a3;

ds23 = cp3*log(Tt3/Tt2)-R*log(pt3/pt2);
s3 = s2+ds23;

%% Converging nozzle
pressureRatio = p1/pt3;
if pressureRatio <= 0 || pressureRatio > 1
    error('ramjet_model:NozzlePressure', ...
          'Nozzle total pressure must exceed ambient static pressure.');
end
pressureExponent = (g-1)/g;
nozzleDrop = etaN*(1-pressureRatio^pressureExponent);
if nozzleDrop < 0 || nozzleDrop >= 1
    error('ramjet_model:NozzleMach', ...
          'The nozzle test-Mach expression has no physical real root.');
end
Mprime = sqrt(2*nozzleDrop/((g-1)*(1-nozzleDrop)));

% A converging nozzle can only reach Mach 1 internally.
if Mprime < 1
    nozzleChoked = false;
    Me = Mprime;
    pe = p1;
else
    nozzleChoked = true;
    Me = 1;
    peFactor = 1-(g-1)/(etaN*(g+1));
    if peFactor <= 0
        error('ramjet_model:CriticalPressure', ...
              'No physically meaningful critical nozzle pressure.');
    end
    pe = pt3*peFactor^(g/(g-1));
end

Tte = Tt3;
Te = Tte/(1+(g-1)/2*Me^2);
pte = pe*(1+(g-1)/2*Me^2)^(g/(g-1));
cpe = cpA+cpB*Te;
ae = sqrt(g*R*Te);
Ve = Me*ae;
rhoe = pe/(R*Te);
mdotE = rhoe*Ve*Ae;

ds3e = cpe*log(Tte/Tt3)-R*log(pte/pt3);
se = s3+ds3e;

%% External expansion
% The external expansion is skipped for unchoked nozzle flow.
if ~nozzleChoked
    etaNExternal = 1;
    Tt4 = Tte;
    T4 = Te;
    p4 = pe;
    pt4 = pte;
    M4 = Me;
    a4 = ae;
    V4 = Ve;
    cp4 = cpe;
    dsE4 = 0;
    s4 = se;
else
    etaNExternal = Mprime^(-0.3);
    Tt4 = Tte;
    p4 = p1;
    T4 = Tt4*(1-etaNExternal*(1-(p1/pte)^pressureExponent));
    if T4 <= 0 || T4 > Tt4*(1+1e-12)
        error('ramjet_model:ExternalExpansion', ...
              'Invalid external exhaust temperature.');
    end
    M4 = sqrt(max(0,2/(g-1)*(Tt4/T4-1)));
    pt4 = p4*(1+(g-1)/2*M4^2)^(g/(g-1));
    a4 = sqrt(g*R*T4);
    V4 = M4*a4;
    cp4 = cpA+cpB*T4;
    dsE4 = cp4*log(Tt4/Tte)-R*log(pt4/pte);
    s4 = se+dsE4;
end

%% Thrust and efficiencies
mdotI = mdotE/(1+q23/qf);
mdotF = mdotE-mdotI;
f = mdotF/mdotI;

% Keep pressure thrust separate from the momentum term.
jetThrust = mdotI*((1+f)*Ve-V1);
pressureThrust = (pe-p1)*Ae;
thrust = jetThrust+pressureThrust;

Veq = Ve+pressureThrust/mdotE;
propulsivePower = thrust*V1;

if abs(thrust) < 1e-12
    TSFC_kg_per_Ns = NaN;
    TSFC_kg_per_Nhr = NaN;
else
    TSFC_kg_per_Ns = mdotF/thrust; % (kg/s)/N
    TSFC_kg_per_Nhr = 3600*TSFC_kg_per_Ns;
end

if mdotF <= 1e-12
    specificImpulse = NaN;
else
    specificImpulse = thrust/(mdotF*g0);
end

if q23 <= 1e-8
    thermalEfficiency = NaN;
else
    thermalEfficiency = (0.5*mdotE*Veq^2-0.5*mdotI*V1^2)/(mdotI*q23);
end
propulsiveEfficiency = 2/(1+Veq/V1);
overallEfficiency = thermalEfficiency*propulsiveEfficiency;

%% Results
stateNames = {'1','2','3','e','4'};
T = [T1,T2,T3,Te,T4];
p = [p1,p2,p3,pe,p4];
Tt = [Tt1,Tt2,Tt3,Tte,Tt4];
pt = [pt1,pt2,pt3,pte,pt4];
cp = [cpCold,cpCold,cp3,cpe,cp4];
a = [a1,a2,a3,ae,a4];
V = [V1,V2,V3,Ve,V4];
Mach = [M1,M2,M3,Me,M4];
sRelative = [s1,s2,s3,se,s4];
for k = 1:numel(stateNames)
    states(k) = struct('Name',stateNames{k}, ... 
        'T_K',T(k),'p_Pa',p(k), ...
        'Tt_K',Tt(k),'pt_Pa',pt(k), ...
        'cp_JpkgK',cp(k),'a_mps',a(k), ...
        'V_mps',V(k),'Mach',Mach(k), ...
        'sMinusS1_JpkgK',sRelative(k));
end

result.input = in;
result.states = states;
result.flags = struct( ...
    'combustorThermallyChoked',combustorThermallyChoked, ...
    'nozzleChoked',nozzleChoked);
result.combustor = struct( ...
    'Tt3Choked_K',Tt3choked, ...
    'Tt3Actual_K',Tt3, ...
    'heatAdded_Jpkg',q23, ...
    'heatAdded_MJpkg',q23/1e6, ...
    'entropyChange12_JpkgK',ds12, ...
    'entropyChange23_JpkgK',ds23);
result.nozzle = struct( ...
    'testMach',Mprime, ...
    'externalEfficiency',etaNExternal, ...
    'entropyChange3e_JpkgK',ds3e, ...
    'entropyChangeE4_JpkgK',dsE4);
result.flow = struct( ...
    'mdotInlet_kgps',mdotI, ...
    'mdotExit_kgps',mdotE, ...
    'mdotFuel_kgps',mdotF, ...
    'fuelAirRatio',f);
result.performance = struct( ...
    'jetThrust_N',jetThrust, ...
    'pressureThrust_N',pressureThrust, ...
    'totalThrust_N',thrust, ...
    'equivalentVelocity_mps',Veq, ...
    'TSFC_kg_per_Ns',TSFC_kg_per_Ns, ...
    'TSFC_kg_per_Nhr',TSFC_kg_per_Nhr, ...
    'specificImpulse_s',specificImpulse, ...
    'thermalEfficiency',thermalEfficiency, ...
    'propulsiveEfficiency',propulsiveEfficiency, ...
    'overallEfficiency',overallEfficiency, ...
    'propulsivePower_W',propulsivePower);
end