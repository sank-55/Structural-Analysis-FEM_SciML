clc;
clear;
close all;

%% ============================================================
% 1. BEAM PROPERTIES
%% ============================================================

L   = 0.6;          % Beam length (m)
b   = 0.02;         % Beam width (m)
h   = 0.003;        % Beam thickness (m)

E   = 70e9;         % Young's modulus (Pa)
rho = 2700;         % Density (kg/m^3)

A  = b*h;
I  = b*h^3/12;
EI = E*I;

fprintf('\nBEAM PROPERTIES\n');

fprintf('Area       = %.8e m^2\n',A);
fprintf('Inertia    = %.8e m^4\n',I);
fprintf('Flexural rigidity = %.8e Nm^2\n',EI);


%% ============================================================
% 2. SIX-ZONE BEAM DEFINITION
%% ============================================================

Nz = 6;

l = L/Nz; 

zoneBoundaries = linspace(0,L,Nz+1);

fprintf('\nZONE LENGTH = %.5f m\n',l);


%% ============================================================
% 3. SPATIAL DISCRETIZATION
%% ============================================================

Nx = 12001;

x = linspace(0,L,Nx).';


%% ============================================================
% 4. NUMBER OF ANALYTICAL MODES
%% ============================================================

N = 12;


%% ============================================================
% 5. CANTILEVER CHARACTERISTIC ROOTS
%
% cosh(lambda)*cos(lambda)+1 = 0
%% ============================================================

rootGuess = [ ...
    1.8751040687
    4.6940911330
    7.8547574382
    10.9955407349
    14.1371683910
    17.2787595321
    20.4203522510
    23.5619449018
    26.7035375555
    29.8451302091
    32.9867228627
    36.1283155163];

rootGuess = rootGuess(1:N);

lambda = zeros(N,1);

characteristic = @(z) cosh(z).*cos(z)+1;

for n = 1:N

    lambda(n) = fzero(characteristic, ...
        [rootGuess(n)-0.05,rootGuess(n)+0.05]);

end

beta = lambda/L;


%% ============================================================
% 6. HEALTHY NATURAL FREQUENCIES
%% ============================================================

omegaH = beta.^2*sqrt(EI/(rho*A));

freqH = omegaH/(2*pi);

fprintf('\nHEALTHY NATURAL FREQUENCIES\n');

for n = 1:N

    fprintf('Mode %2d: %12.6f Hz\n',n,freqH(n));

end


%% ============================================================
% 7. ANALYTICAL MODE SHAPES AND DERIVATIVES
%% ============================================================

PhiRaw   = zeros(Nx,N);
dPhiRaw  = zeros(Nx,N);
d2PhiRaw = zeros(Nx,N);

for n = 1:N

    lam = lambda(n);
    bn  = beta(n);

    sigma = (cosh(lam)+cos(lam))/ ...
            (sinh(lam)+sin(lam));

    bx = bn*x;

    % Analytical mode shape

    phi = cosh(bx)-cos(bx) ...
        -sigma*(sinh(bx)-sin(bx));

    % First derivative

    dphi = bn*(sinh(bx)+sin(bx) ...
        -sigma*(cosh(bx)-cos(bx)));

    % Second derivative

    d2phi = bn^2*(cosh(bx)+cos(bx) ...
        -sigma*(sinh(bx)+sin(bx)));

    PhiRaw(:,n)   = phi;
    dPhiRaw(:,n)  = dphi;
    d2PhiRaw(:,n) = d2phi;

end


%% ============================================================
% 8. MASS NORMALIZATION OF MODE SHAPES
%
% Integral rho*A*phi_r*phi_s dx = delta_rs
%% ============================================================

Phi0   = zeros(Nx,N);
dPhi0  = zeros(Nx,N);
d2Phi0 = zeros(Nx,N);

for n = 1:N

    modalMass = rho*A*trapz(x,PhiRaw(:,n).^2);

    scale = sqrt(modalMass);

    Phi0(:,n)   = PhiRaw(:,n)/scale;
    dPhi0(:,n)  = dPhiRaw(:,n)/scale;
    d2Phi0(:,n) = d2PhiRaw(:,n)/scale;

end


%% ============================================================
% 9. MODAL MASS MATRIX
%% ============================================================

M = zeros(N,N);

for r = 1:N

    for s = 1:N

        M(r,s) = rho*A*trapz(x, ...
            Phi0(:,r).*Phi0(:,s));

    end

end

M = (M+M')/2;


%% ============================================================
% 10. HEALTHY MODAL STIFFNESS MATRIX
%% ============================================================

K0 = zeros(N,N);

for r = 1:N

    for s = 1:N

        K0(r,s) = EI*trapz(x, ...
            d2Phi0(:,r).*d2Phi0(:,s));

    end

end

K0 = (K0+K0')/2;


%% ============================================================
% 11. CHECK MODAL ORTHOGONALITY
%% ============================================================

fprintf('\nMODAL MASS MATRIX ERROR = %.6e\n', ...
    norm(M-eye(N),'fro'));

fprintf('MODAL STIFFNESS DIAGONALIZATION ERROR = %.6e\n', ...
    norm(K0-diag(diag(K0)),'fro')/norm(K0,'fro'));


%% ============================================================
% 12. RAYLEIGH DAMPING
%
% zeta_n = alphaR/(2*omega_n)
%        + betaR*omega_n/2
%
% Assume 1 percent damping at modes 1 and 3.
% Replace with experimentally identified values later.
%% ============================================================

zeta1 = 0.01;
zeta3 = 0.01;

w1 = omegaH(1);
w3 = omegaH(3);

RayleighMatrix = [ ...
    1/(2*w1), w1/2
    1/(2*w3), w3/2];

rayleigh = RayleighMatrix\[zeta1;zeta3];

alphaR = rayleigh(1);
betaR  = rayleigh(2);

fprintf('\nRAYLEIGH DAMPING PARAMETERS\n');

fprintf('alphaR = %.8e\n',alphaR);
fprintf('betaR  = %.8e\n',betaR);


%% ============================================================
% 13. PRISTINE DAMPING MATRIX
%% ============================================================

C0 = alphaR*M + betaR*K0;

% Modal damping ratios calculated from Rayleigh damping

zetaH = (alphaR+betaR*omegaH.^2)./(2*omegaH);

fprintf('\nPRISTINE MODAL DAMPING RATIOS\n');

for n = 1:N

    fprintf('Mode %2d: %.6f %%\n',n,100*zetaH(n));

end


%% ============================================================
% 14. PZT MATERIAL PROPERTIES
%% ============================================================

la = 15e-3;           % PZT length (m)
ba = 15e-3;           % PZT width (m)
ta = 0.4e-3;          % PZT thickness (m)

d13 = -274e-12;       % Piezoelectric coefficient (m/V)

S11 = 16.5e-12;       % Elastic compliance (1/Pa)

eps0 = 8.854187817e-12;

epsr = 3400;

eps33 = eps0*epsr;


%% ============================================================
% 15. PZT ELECTROMECHANICAL PARAMETERS
%% ============================================================

k31 = d13/sqrt(S11*eps33);

APZT = ba*ta;

KPZT = APZT/(S11*la);

Cpzt = eps33*la*ba/ta;

fprintf('\nPZT PROPERTIES\n');

fprintf('k31 = %.8f\n',k31);
fprintf('PZT stiffness = %.8e N/m\n',KPZT);
fprintf('PZT capacitance = %.8e F\n',Cpzt);


%% ============================================================
% 16. PZT POSITION ON THE BEAM
%% ============================================================

xp1 = 0.0225; xp2= 0.4;

if xp1 < 0 || xp1+la > L

    error('PZT patch is outside the beam.');

end

fprintf('\nPZT START POSITION = %.5f m\n',xp1);
fprintf('PZT END POSITION   = %.5f m\n',xp1+la);


%% ============================================================
% 17. MODAL SLOPE DIFFERENCES
%
% g_n = phi_n'(xp)-phi_n'(xp+la)
%% ============================================================

g1 = zeros(N,1); g2=g1;

for n = 1:N

    slopeStart1 = interp1(x,dPhi0(:,n),xp1,'pchip');
    slopeStart2 = interp1(x,dPhi0(:,n),xp2,'pchip');

    slopeEnd1 = interp1(x,dPhi0(:,n),xp1+la,'pchip');
    slopeEnd2 = interp1(x,dPhi0(:,n),xp1+la,'pchip');

    g1(n) = slopeStart1-slopeEnd1; g2(n) = slopeStart2-slopeEnd2;

end


%% ============================================================
% 18. PZT COUPLING VECTOR
%% ============================================================

bp1 = (h/2)*g1; bp2= (h/2)*g2;


%% ============================================================
% 19. FREQUENCY RANGE
%
% The first 12 beam modes are represented here.
% This is a low-frequency reduced-order demonstration.
%% ============================================================

fmin = 0.01;

fmax = 1.25*freqH(end);

Nfreq = 10000;

f = linspace(fmin,fmax,Nfreq);

w = 2*pi*f;


%% ============================================================
% 20. PRISTINE STRUCTURAL DYNAMIC STIFFNESS
%% ============================================================

Kstr0 = zeros(1,Nfreq);

Jstr0 = zeros(1,Nfreq);

Gdrive1 = zeros(Nfreq,1);
Bdrive1 = zeros(Nfreq,1);

Gdrive2 = zeros(Nfreq,1);
Bdrive2 = zeros(Nfreq,1);

Gcross = zeros(Nfreq,1);
Bcross = zeros(Nfreq,1);

for k = 1:Nfreq

    % Dynamic stiffness matrix

    D0 = K0-w(k)^2*M+1i*w(k)*C0;
    
    % Structural compliances
    J11 = bp1.'*(D0\bp1);

    J22 = bp2.'*(D0\bp2);

    J12 = bp1.'*(D0\bp2);

    % Structural conductance and susceptance
    Gdrive1(k) = real(J11);
    Bdrive1(k) = imag(J11);

    Gdrive2(k) = real(J22);
    Bdrive2(k) = imag(J22);

    Gcross(k) = real(J12);
    Bcross(k) = imag(J12);
    % Structural compliance at the PZT

    Jstr0(k) = bp1.'*(D0\bp1);

    % Structural dynamic stiffness

    Kstr0(k) = 1/Jstr0(k);

end


%% ============================================================
% 21. PRISTINE ELECTRICAL IMPEDANCE
%% ============================================================

Z0 = zeros(1,Nfreq);

for k = 1:Nfreq

    coupling = 1-k31^2*Kstr0(k)/ ...
        (KPZT+Kstr0(k));

    Z0(k) = 1/(1i*w(k)*Cpzt)/coupling;

end


%% ============================================================
% 22. PRISTINE ELECTRICAL ADMITTANCE
%% ============================================================

Y0 = 1./Z0;


%% ============================================================
% 23. CONDUCTANCE AND SUSCEPTANCE
%% ============================================================

G0 = real(Y0);

B0 = imag(Y0);


%% ============================================================
% 24. PLOT HEALTHY MODE SHAPES
%% ============================================================

figure('Color','w');

nplot = min(6,N);

for n = 1:nplot

    subplot(3,2,n);

    plot(x,Phi0(:,n),'b','LineWidth',1.5);

    xlabel('Position x (m)');
    ylabel(['\phi_',num2str(n)]);

    title(['Healthy mode ',num2str(n)]);

    grid on;

end

sgtitle('Analytical Pristine Cantilever Mode Shapes');


%% ============================================================
% 25. PLOT NATURAL FREQUENCIES
%% ============================================================

figure('Color','w');

stem(1:N,freqH,'filled','LineWidth',1.5);

xlabel('Mode number');
ylabel('Natural frequency (Hz)');

title('Pristine Natural Frequencies');

grid on;


%% ============================================================
% 26. PLOT MODAL DAMPING RATIOS
%% ============================================================

figure('Color','w');

plot(1:N,100*zetaH,'bo-','LineWidth',1.5);

xlabel('Mode number');
ylabel('Damping ratio (%)');

title('Pristine Rayleigh Modal Damping');

grid on;


%% ============================================================
% 27. PLOT STRUCTURAL COMPLIANCE
%% ============================================================

figure('Color','w');

plot(f,abs(Jstr0),'LineWidth',1.5);

xlabel('Frequency (Hz)');
ylabel('|J_{str}| (m/N)');

title('Pristine Structural Compliance at PZT');

grid on;


%% ============================================================
% 28. PLOT STRUCTURAL DYNAMIC STIFFNESS
%% ============================================================

figure('Color','w');

subplot(2,1,1);

semilogy(f,abs(Kstr0),'LineWidth',1.5);

xlabel('Frequency (Hz)');
ylabel('|K_{str}| (N/m)');

title('Pristine Structural Dynamic Stiffness Magnitude');

grid on;

subplot(2,1,2);

plot(f,unwrap(angle(Kstr0))*180/pi,'LineWidth',1.5);

xlabel('Frequency (Hz)');
ylabel('Phase (degrees)');

title('Pristine Structural Dynamic Stiffness Phase');

grid on;


%% ============================================================
% 29. PLOT ELECTRICAL IMPEDANCE
%% ============================================================

figure('Color','w');

subplot(2,1,1);

plot(f,abs(Z0),'LineWidth',1.5);

xlabel('Frequency (Hz)');
ylabel('|Z| (\Omega)');

title('Pristine Electrical Impedance Magnitude');

grid on;

subplot(2,1,2);

plot(f,unwrap(angle(Z0))*180/pi,'LineWidth',1.5);

xlabel('Frequency (Hz)');
ylabel('Phase (degrees)');

title('Pristine Electrical Impedance Phase');

grid on;


%% ============================================================
% 30. PLOT ELECTRICAL ADMITTANCE
%% ============================================================

figure('Color','w');

subplot(2,1,1);

plot(f,abs(Y0),'LineWidth',1.5);

xlabel('Frequency (Hz)');
ylabel('|Y| (S)');

title('Pristine Electrical Admittance Magnitude');

grid on;

subplot(2,1,2);

plot(f,unwrap(angle(Y0))*180/pi,'LineWidth',1.5);

xlabel('Frequency (Hz)');
ylabel('Phase (degrees)');

title('Pristine Electrical Admittance Phase');

grid on;


%% ============================================================
% 31. PRISTINE CONDUCTANCE
%% ============================================================
figure;
plot(f,Gdrive1,'LineWidth',1.5);
hold on;
plot(f,Gdrive2,'LineWidth',1.5);
grid on;
xlabel('Frequency (Hz)');
ylabel('Structural Conductance');
title('Pristine Drive-Point Structural Conductance');
legend('PZT 1','PZT 2');
%% ============================================================
% 32. PRISTINE SUSCEPTANCE
%% ============================================================

figure;
plot(f,Bdrive1,'LineWidth',1.5);
hold on;
plot(f,Bdrive2,'LineWidth',1.5);
grid on;
xlabel('Frequency (Hz)');
ylabel('Structural Susceptance');
title('Pristine Drive-Point Structural Susceptance');
legend('PZT 1','PZT 2');

%% Cross conductancce
figure;
plot(f,Gcross,'LineWidth',1.6);
grid on;
xlabel('Frequency (Hz)');
ylabel('Cross Structural Conductance');
title('Pristine Cross-Structural Conductance');

%% Cross susceptance
figure;
plot(f,Bcross,'LineWidth',1.6);
grid on;
xlabel('Frequency (Hz)');
ylabel('Cross Structural Susceptance');
title('Pristine Cross-Structural Susceptance');
%% ============================================================
% 33. CONDUCTANCE AND SUSCEPTANCE TOGETHER
%% ============================================================

figure('Color','w');

subplot(2,1,1);

plot(f,G0,'b','LineWidth',1.5);

xlabel('Frequency (Hz)');
ylabel('G (S)');

title('Pristine Conductance');

grid on;

subplot(2,1,2);

plot(f,B0,'r','LineWidth',1.5);

xlabel('Frequency (Hz)');
ylabel('B (S)');

title('Pristine Susceptance');

grid on;


%% Combined drive and cross properties plot
figure;

subplot(2,1,1);
plot(f,Gdrive1,'LineWidth',1.3);
hold on;
plot(f,Gdrive2,'LineWidth',1.3);
plot(f,Gcross,'--','LineWidth',1.5);
grid on;
xlabel('Frequency (Hz)');
ylabel('Conductance');
title('Pristine Structural Conductance Comparison');
legend('Drive PZT 1','Drive PZT 2','Cross');

subplot(2,1,2);
plot(f,Bdrive1,'LineWidth',1.3);
hold on;
plot(f,Bdrive2,'LineWidth',1.3);
plot(f,Bcross,'--','LineWidth',1.5);
grid on;
xlabel('Frequency (Hz)');
ylabel('Susceptance');
title('Pristine Structural Susceptance Comparison');
legend('Drive PZT 1','Drive PZT 2','Cross');
%% Mode shapes of the damaged sections (first 3 )
% damage factor fd 
fd = [0.5 0 0.3 0.5 0.5 0]; EIz = (1-fd)*EI;
fn=freqH;
bounds = zeros(3,2);fn_d = zeros(3,1); mode_coeff = zeros(24,3);
bounds(1,:)= [0.5*fn(1),0.5*(fn(1)+fn(2))]; bounds(2,:)= [0.5*(fn(1)+fn(2)),0.5*(fn(2)+fn(3))]; bounds(3,:)= [0.5*(fn(2)+fn(3)),1.5*fn(3)];
for n=1:3
    objective = @(f) char_value(2*pi*f,EIz,rho,A,l,Nz);
    [fn_d(n),min_val]=fminbnd(objective,bounds(n,1),bounds(n,2));
    omega = 2*pi*fn_d(n);
    H = buildH(Nz,omega,EIz,l,rho,A);
    [~,S,V]=  svd(H);
    mode_coeff(:,n)=V(:,end);
end
x_all = cell(3,1);
phi_all = cell(3,1);
dPhi_all = cell(3,1);
for n=1:3
    x_mode =[]; phi_mode=[];dphi_mode=[];
    omega = 2*pi*fn_d(n);
    for j=1:Nz
        idx = 4*(j-1)+(1:4);
        Cj = mode_coeff(idx,n);
        beta = (rho*A*omega^2/EIz(j))^0.25;
        xi= linspace(0,l,100);
        ch=cosh(beta*xi);
        sh = sinh(beta*xi);
        co=cos(beta*xi);
        si = sin(beta*xi);
        phi = Cj(1)*ch +Cj(2)*sh + Cj(3)*co +Cj(4)*si;
        %global coordinate
        xj = (j-1)*l+xi;
        if j>1
            xj = xj(2:end);
            phi = phi(2:end);
        end
        x_mode = [x_mode xj];
        phi_mode = [phi_mode phi];

    end
scale = max(abs(phi_mode));
phi_mode = phi_mode/scale;
x_all{n} = x_mode; phi_all{n}=phi_mode;
end

% plot damaged mode shapes
figure('Color','w');
for n=1:3
    subplot(3,1,n);
    plot(x_all{n},phi_all{n}./max(abs(phi_all{n}))); hold on;
    plot(x,Phi0(:,n)./max(abs(Phi0(:,n)))); hold off;
    xlabel('Beam length '); ylabel('\phi_n(x)'); legend("Damaged","Pristine");
    title(sprintf('modeshape %d: freq_h=%.4f & freq_d=%.4fHz',n,freqH(n),fn_d(n)));
end




%% EMI analysis of the damaged beam using dynamic stiffness 
Kzone = zeros(N,N,Nz);
for j = 1:Nz

    xa = (j-1)*L/Nz;
    xb = j*L/Nz;

    idx = (x >= xa & x <= xb);

    xj = x(idx);

    for r = 1:N
        for s = 1:N

            integrand = EI .* ...
                d2Phi0(idx,r) .* d2Phi0(idx,s);

            Kzone(r,s,j) = trapz(xj,integrand);

        end
    end
end
Kd = K0;

for j = 1:Nz
    Kd = Kd - fd(j)*Kzone(:,:,j);
end

% Damaged damping matrix
Cd = alphaR*M + betaR*Kd;

% Allocate response vectors
Gd1 = zeros(Nfreq,1);
Bd1 = zeros(Nfreq,1);

Gd2 = zeros(Nfreq,1);
Bd2 = zeros(Nfreq,1);

Gdc = zeros(Nfreq,1);
Bdc = zeros(Nfreq,1);

% Frequency response
for k = 1:Nfreq

    omega = 2*pi*f(k);

    Dd = Kd - omega^2*M + 1i*omega*Cd;

    % Structural compliances
    J11 = bp1.'*(Dd\bp1);
    J22 = bp2.'*(Dd\bp2);
    J12 = bp1.'*(Dd\bp2);

    % Drive-point PZT 1
    Gd1(k) = real(J11);
    Bd1(k) = imag(J11);

    % Drive-point PZT 2
    Gd2(k) = real(J22);
    Bd2(k) = imag(J22);

    % Cross structural response
    Gdc(k) = real(J12);
    Bdc(k) = imag(J12);

end

%% plots of the damaged vs pristine states 
figure;

plot(f,Gdrive1,'b','LineWidth',1.5);
hold on;

plot(f,Gd1,'r--','LineWidth',1.5);

plot(f,Gdrive2,'k','LineWidth',1.5);
plot(f,Gd2,'m--','LineWidth',1.5);

grid on;

xlabel('Frequency (Hz)');
ylabel('Structural Conductance');

title('Pristine vs Damaged Drive-Point Conductance');

legend('Pristine PZT 1','Damaged PZT 1', ...
       'Pristine PZT 2','Damaged PZT 2');
figure;

plot(f,Gcross,'b','LineWidth',1.5);
hold on;

plot(f,Gdc,'r--','LineWidth',1.5);

grid on;

xlabel('Frequency (Hz)');
ylabel('Cross Structural Conductance');

title('Pristine vs Damaged Cross Conductance');

legend('Pristine','Damaged');
figure;

plot(f,Bcross,'b','LineWidth',1.5);
hold on;

plot(f,Bdc,'r--','LineWidth',1.5);

grid on;

xlabel('Frequency (Hz)');
ylabel('Cross Structural Susceptance');

title('Pristine vs Damaged Cross Susceptance');

legend('Pristine','Damaged');

%% ANother way opf finding damaged modeshapes 
%% DAMAGED NATURAL FREQUENCIES AND MODE SHAPES

[Vd,Lambda] = eig(Kd,M);

lambda = real(diag(Lambda));

[lambda,order] = sort(lambda);

Vd = Vd(:,order);

lambda(lambda < 0 & lambda > -1e-8) = 0;

freqDamaged = sqrt(max(lambda,0))/(2*pi);

% Reconstruct damaged physical mode shapes
PhiDamaged = Phi0*Vd;

% Plot first six damaged modes
figure;

for r = 1:6

    subplot(3,2,r);

    plot(x,PhiDamaged(:,r),'r','LineWidth',1.5); hold on;
    plot(x,Phi0(:,r),'b','LineWidth',1.5); hold off;

    grid on;

    xlabel('Beam position (m)');
    ylabel('Amplitude');
    legend("Damaged","Pristine")

    title(sprintf('Damaged Mode %d: %.3f & %.3f  Hz', ...
          r,freqDamaged(r),freqH(r)));

end

sgtitle('Approximate Damaged Mode Shapes');
%% Helper Functions 
%---- function to make the H matrix for the mode shapes formation 
function H= buildH(Nz,w,EIz,l,rho,A)
H= zeros(24,24); % as six zones having each 4 state vector 
    Tl = cell(Nz,1); Tr = cell(Nz,1); % left and right state matrix
    for j=1:Nz
        beta = (w^2*rho*A/EIz(j))^0.25;
        Tl{j}=StateMatrix_cantilever(0,EIz(j),beta);
        Tr{j}=StateMatrix_cantilever(l,EIz(j),beta);
    end
    % fixed end at left 
    H(1:2,1:4)=Tl{1}(1:2,:);

    % Interfacial continuity
    for j=1:Nz-1
         rows=3+4*(j-1):6+4*(j-1);
         col1 = 4*(j-1)+(1:4);
         col2= 4*j+(1:4);
         H(rows,col1)= Tr{j};
         H(rows,col2)= -Tl{j+1};

    end
    % Free end at the tip
    H(23:24,21:24) = Tr{Nz}(3:4,:);

end

% State matrix for the canteliver beam
function T = StateMatrix_cantilever(x,EI,beta)
 B0 = [cosh(beta*x), sinh(beta*x),cos(beta*x),sin(beta*x)];
 B1 = beta*[ sinh(beta*x),cosh(beta*x),-sin(beta*x),cos(beta*x)];
 B2 = beta^2*[ cosh(beta*x),sinh(beta*x),-cos(beta*x),-sin(beta*x)];
 B3 = beta^3*[ sinh(beta*x),cosh(beta*x),sin(beta*x),-cos(beta*x)];

 T= [B0; B1; EI*B2;EI*B3];
end


% characteristics finctyion
function value = char_value(omega,EIz,rho,A,l,Nz)
    H= buildH(Nz,omega,EIz,l,rho,A);
    s = svd(H);
    value = s(end);
end



% %% Damaged modeshapes plot for the beam element 
% 
% clc;
% clear;
% close all;
% 
% %% ============================================================
% %  SIX-ZONE DAMAGED CANTILEVER BEAM
% %  Analytical Euler-Bernoulli beam formulation
% %
% %  Outputs:
% %  1. First three natural frequencies
% %  2. First three mode shapes
% %  3. Mode-shape derivatives
% %  4. Interface continuity verification
% %  5. Characteristic residuals
% %
% %  Damage model: reduction in EI only
% % =============================================================
% 
% %% 1. BEAM PROPERTIES
% 
% L   = 0.3;               % Beam length (m)
% b   = 0.02;              % Width (m)
% h   = 0.003;             % Thickness (m)
% 
% E   = 70e9;              % Young's modulus (Pa)
% rho = 2700;              % Density (kg/m^3)
% 
% A  = b*h;
% I  = b*h^3/12;
% EI = E*I;
% 
% %% 2. SIX-ZONE DISCRETIZATION
% 
% NZ = 6;
% lz = L/NZ;
% 
% % Fractional stiffness reduction
% % Example: 30% damage in zone 3
% 
% d = [0 0 0.30 0 0 0];
% 
% if numel(d) ~= NZ || any(d < 0) || any(d >= 1)
%     error('Damage vector must contain six values in [0,1).');
% end
% 
% EIz = EI*(1-d);
% 
% fprintf('\n====================================\n');
% fprintf('SIX-ZONE CANTILEVER BEAM ANALYSIS\n');
% fprintf('====================================\n');
% 
% fprintf('\nZone properties:\n');
% 
% for j = 1:NZ
%     fprintf('Zone %d: damage = %.2f, EI = %.6e Nm^2\n', ...
%         j,d(j),EIz(j));
% end
% 
% %% 3. HEALTHY BEAM ANALYTICAL FREQUENCIES
% 
% lambda = [1.8751040687, 4.6940911330, 7.8547574382];
% 
% f_healthy = lambda.^2/(2*pi*L^2)*sqrt(EI/(rho*A));
% 
% fprintf('\nHealthy analytical frequencies:\n');
% 
% for n = 1:3
%     fprintf('Mode %d: %.8f Hz\n',n,f_healthy(n));
% end
% 
% %% 4. INITIAL FREQUENCY SEARCH INTERVALS
% 
% % Use healthy beam frequencies as initial estimates.
% % The intervals are deliberately separated to identify
% % the first three modes.
% 
% bounds = zeros(3,2);
% 
% bounds(1,:) = [0.50*f_healthy(1), ...
%                0.5*(f_healthy(1)+f_healthy(2))];
% 
% bounds(2,:) = [0.5*(f_healthy(1)+f_healthy(2)), ...
%                0.5*(f_healthy(2)+f_healthy(3))];
% 
% bounds(3,:) = [0.5*(f_healthy(2)+f_healthy(3)), ...
%                1.50*f_healthy(3)];
% 
% %% 5. FIND NATURAL FREQUENCIES
% 
% f_natural = zeros(3,1);
% mode_coeff = zeros(24,3);
% residuals = zeros(3,1);
% 
% options = optimset( ...
%     'TolX',1e-12, ...
%     'MaxIter',2000, ...
%     'MaxFunEvals',5000, ...
%     'Display','off');
% 
% fprintf('\nFinding damaged beam frequencies...\n');
% 
% for n = 1:3
% 
%     objective = @(f) characteristic_value( ...
%         2*pi*f,EIz,rho,A,lz,NZ);
% 
%     [f_natural(n),minimum_value] = ...
%         fminbnd(objective,bounds(n,1),bounds(n,2),options);
% 
%     omega = 2*pi*f_natural(n);
% 
%     H = buildH(omega,EIz,rho,A,lz,NZ);
% 
%     % Right singular vector associated with smallest singular value
%     [~,S,V] = svd(H);
% 
%     mode_coeff(:,n) = V(:,end);
% 
%     singular_values = diag(S);
% 
%     residuals(n) = singular_values(end)/singular_values(1);
% 
%     fprintf('\nMode %d:\n',n);
%     fprintf('Natural frequency = %.10f Hz\n',f_natural(n));
%     fprintf('Minimum singular value = %.6e\n',minimum_value);
%     fprintf('Relative residual = %.6e\n',residuals(n));
% 
% end
% 
% %% 6. RECONSTRUCT MODE SHAPES
% 
% Npoints = 100;
% 
% x_all = cell(3,1);
% phi_all = cell(3,1);
% dphi_all = cell(3,1);
% 
% % Store left and right interface values separately
% interface_values = zeros(3,NZ-1,4);
% 
% for n = 1:3
% 
%     omega = 2*pi*f_natural(n);
% 
%     x_mode = [];
%     phi_mode = [];
%     dphi_mode = [];
% 
%     for j = 1:NZ
% 
%         % Extract four coefficients for zone j
%         idx = 4*(j-1)+(1:4);
%         Cj = mode_coeff(idx,n);
% 
%         beta = (rho*A*omega^2/EIz(j))^(1/4);
% 
%         xi = linspace(0,lz,Npoints);
% 
%         ch = cosh(beta*xi);
%         sh = sinh(beta*xi);
%         co = cos(beta*xi);
%         si = sin(beta*xi);
% 
%         % Mode shape
%         phi = Cj(1)*ch + Cj(2)*sh + ...
%               Cj(3)*co + Cj(4)*si;
% 
%         % First derivative
%         dphi = beta*(Cj(1)*sh + Cj(2)*ch ...
%                     -Cj(3)*si + Cj(4)*co);
% 
%         % Global coordinate
%         xj = (j-1)*lz + xi;
% 
%         % Retain both interface points for checking.
%         % For plotting, these will be shown as coincident points.
% 
%         if j > 1
%             % Remove repeated coordinate only after storing values
%             xj = xj(2:end);
%             phi = phi(2:end);
%             dphi = dphi(2:end);
%         end
% 
%         x_mode = [x_mode xj];
%         phi_mode = [phi_mode phi];
%         dphi_mode = [dphi_mode dphi];
% 
%     end
% 
%     % Normalize mode shape and derivative consistently
%     scale = max(abs(phi_mode));
% 
%     phi_mode = phi_mode/scale;
%     dphi_mode = dphi_mode/scale;
% 
%     x_all{n} = x_mode;
%     phi_all{n} = phi_mode;
%     dphi_all{n} = dphi_mode;
% 
% end
% 
% %% 7. INTERFACE CONTINUITY VERIFICATION
% 
% fprintf('\n============================================\n');
% fprintf('INTERFACE CONTINUITY CHECK\n');
% fprintf('============================================\n');
% 
% fprintf(['\nRelative mismatch is calculated for:\n' ...
%     'Displacement, slope, bending moment and shear.\n']);
% 
% for n = 1:3
% 
%     omega = 2*pi*f_natural(n);
% 
%     fprintf('\nMODE %d\n',n);
% 
%     for j = 1:NZ-1
% 
%         beta1 = (rho*A*omega^2/EIz(j))^(1/4);
%         beta2 = (rho*A*omega^2/EIz(j+1))^(1/4);
% 
%         C1 = mode_coeff(4*(j-1)+(1:4),n);
%         C2 = mode_coeff(4*j+(1:4),n);
% 
%         % Right side of zone j
%         q1 = stateMatrix(lz,beta1,EIz(j))*C1;
% 
%         % Left side of zone j+1
%         q2 = stateMatrix(0,beta2,EIz(j+1))*C2;
% 
%         % Relative error, using a common scale for each quantity
%         denom = max([abs(q1),abs(q2)],[],2);
%         denom = max(denom,1e-12*max(abs([q1;q2])));
% 
%         mismatch = abs(q1-q2)./denom;
% 
%         fprintf(['Interface %d: displacement = %.3e, ' ...
%             'slope = %.3e, moment = %.3e, shear = %.3e\n'], ...
%             j,mismatch(1),mismatch(2),mismatch(3),mismatch(4));
% 
%         interface_values(n,j,:) = mismatch;
% 
%     end
% 
% end
% 
% %% 8. PLOT MODE SHAPES
% 
% figure('Color','w','Name','Mode Shapes');
% 
% for n = 1:3
% 
%     subplot(3,1,n);
% 
%     plot(x_all{n},phi_all{n},'b-','LineWidth',1.8);
%     hold on;
% 
%     % Zone boundaries
%     for j = 1:NZ-1
%         xline(j*lz,'k:');
%     end
% 
%     grid on;
%     xlabel('Position along beam (m)');
%     ylabel('Normalized mode shape');
% 
%     title(sprintf('Mode %d, f = %.6f Hz', ...
%         n,f_natural(n)));
% 
% end
% 
% sgtitle('First Three Mode Shapes - Damaged Cantilever Beam');
% 
% %% 9. PLOT MODE-SHAPE DERIVATIVES
% 
% figure('Color','w','Name','Mode Shape Derivatives');
% 
% for n = 1:3
% 
%     subplot(3,1,n);
% 
%     plot(x_all{n},dphi_all{n},'r-','LineWidth',1.8);
%     hold on;
% 
%     for j = 1:NZ-1
%         xline(j*lz,'k:');
%     end
% 
%     grid on;
%     xlabel('Position along beam (m)');
%     ylabel('Normalized mode-shape slope');
% 
%     title(sprintf('Mode %d derivative',n));
% 
% end
% 
% sgtitle('Mode-Shape Derivatives');
% 
% %% 10. PLOT CHARACTERISTIC RESIDUALS
% 
% figure('Color','w','Name','Characteristic Residuals');
% 
% bar(1:3,log10(max(residuals,realmin)));
% 
% grid on;
% xlabel('Mode number');
% ylabel('log_{10}(relative residual)');
% title('Characteristic Matrix Residual');
% 
% %% 11. FINAL FREQUENCY TABLE
% 
% fprintf('\n====================================\n');
% fprintf('FINAL NATURAL FREQUENCIES\n');
% fprintf('====================================\n');
% 
% fprintf('Mode       Healthy (Hz)       Damaged (Hz)\n');
% 
% for n = 1:3
% 
%     fprintf('%d          %.8f          %.8f\n', ...
%         n,f_healthy(n),f_natural(n));
% 
% end
% 
% fprintf('\nAnalysis complete.\n');
% 
% 
% %% ============================================================
% % LOCAL FUNCTION 1: CHARACTERISTIC VALUE
% % ============================================================
% 
% function value = characteristic_value(omega,EIz,rho,A,lz,NZ)
% 
%     H = buildH(omega,EIz,rho,A,lz,NZ);
% 
%     s = svd(H);
% 
%     value = s(end);
% 
% end
% 
% 
% %% ============================================================
% % LOCAL FUNCTION 2: CHARACTERISTIC MATRIX
% % ============================================================
% 
% function H = buildH(omega,EIz,rho,A,lz,NZ)
% 
%     H = zeros(24,24);
% 
%     Tstart = cell(NZ,1);
%     Tend = cell(NZ,1);
% 
%     for j = 1:NZ
% 
%         beta = (rho*A*omega^2/EIz(j))^(1/4);
% 
%         Tstart{j} = stateMatrix(0,beta,EIz(j));
% 
%         Tend{j} = stateMatrix(lz,beta,EIz(j));
% 
%     end
% 
%     % Fixed end: zero displacement and slope
%     H(1:2,1:4) = Tstart{1}(1:2,:);
% 
%     % Five interfaces: continuity of four state quantities
%     for j = 1:NZ-1
% 
%         rows = 3+4*(j-1):6+4*(j-1);
% 
%         col1 = 4*(j-1)+(1:4);
%         col2 = 4*j+(1:4);
% 
%         H(rows,col1) = Tend{j};
%         H(rows,col2) = -Tstart{j+1};
% 
%     end
% 
%     % Free end: zero bending moment and shear
%     H(23:24,21:24) = Tend{NZ}(3:4,:);
% 
%     % Row scaling
%     row_scale = sqrt(sum(abs(H).^2,2));
% 
%     H = H./max(row_scale,eps);
% 
% end
% 
% 
% %% ============================================================
% % LOCAL FUNCTION 3: STATE MATRIX
% % ============================================================
% 
% function T = stateMatrix(x,beta,EI)
% 
%     ch = cosh(beta*x);
%     sh = sinh(beta*x);
% 
%     co = cos(beta*x);
%     si = sin(beta*x);
% 
%     B0 = [ch sh co si];
% 
%     B1 = beta*[sh ch -si co];
% 
%     B2 = beta^2*[ch sh -co -si];
% 
%     B3 = beta^3*[sh ch si -co];
% 
%     T = [B0;
%          B1;
%          EI*B2;
%          EI*B3];
% 
% end
