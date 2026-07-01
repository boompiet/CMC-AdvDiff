%%
close all
small=10^-8; 

% clean up - to reduce memory usage
fcmplx(3).bc = []; fcmplx(3).fvol = []; fcmplx(3).bndop = [];
fcmplx(4).bc = []; fcmplx(4).bfvol = []; fcmplx(4).fvol = [];
fcmplx(4).bndop = [];

% geometry
x = fcmplx(1).bc(:,1); maxx1 = max(x); minx1 = min(x);
y = fcmplx(1).bc(:,2); maxx2 = max(y); minx2 = min(y);
z = fcmplx(1).bc(:,3); maxx3 = max(z); minx3 = min(z);

% boundary points
sf1 = zeros(fcmplx(1).num(1).val,1);  
sf1(x > maxx1-small | x < minx1+small | ...
    y > maxx2-small | y < minx2+small | ...
    z > maxx3-small | z < minx3+small) = 1;

%% ------------------------------------------------------------------------
% THMC of bentonite hydration
% -------------------------------------------------------------------------
% Hydraulic:        Poiseuille/Darcy's law diffusion 
%                    - viscosity (- thermal)
%                    o gravity
%                    - phase/composition
%                    - permeability (ad/des)
% Thermal:          Thermal advection-(Fourier) diffusion
%                    - composition (solid/fluid)
%                    - pressure (contact area)
%                    o advection
% Chemical:         Adsorption-desorption of water
%                    - saturation
%                    - temperature
%                    - fluid content
% Mechanical:       ???
%                    - Swelling pressure
%                    - 
%                    - 
% Microstructure:   Swell/skrink of grains/pores
%                    - 
% -------------------------------------------------------------------------
 
% time integration parameters
ndt = 3650;              % number of time steps
dt  = 8640;              % Time step size 

% -------------------------------------------------------------------------
% HYDRAULIC
% -------------------------------------------------------------------------
% Amount:           Volume
% Potential:        Pressure and elevation
% Capacity:         Compressiblity (fluid + ?formation/rock/confining?)
% Conductivity:     Hydraulic conductivity [ k / mu ]
% Gravity:          Gravity head [rho*g]

% ---------------------------------------
% dual hydraulic conductivity: [ k_perm / mu ]
k2_H = ((  1*10^-12  )) * ...
    speye(fcmplx(2).num(2).val,fcmplx(2).num(2).val);

% ---------------------------------------
% dual compressibility: [ rho * (cr + cf) ]
p1_H = (  1*10^3 * ( 5*10^-7 + 4.6*10^-10 )  ) * ...
    speye(fcmplx(1).num(1).val,fcmplx(1).num(1).val);

% ---------------------------------------
% internal production rate
% F_H = cup41 * [f];

% ---------------------------------------
% gravitational head: [ div ( K * ( -rho * g * del(z) ) ) ]
gF_H = ( -1000 * 9.81 ) * ...
    (fBO_1' * fs2 * k2_H * fBO_1) * fcmplx(1).bc(:,3);

% ---------------------------------------
% Boundary conditions

% Dirichlet:    G1 = [gD]
D_indx_H = find( x > (maxx1-small) );%| x < (minx1+small) ); 
bcD_H = zeros(fcmplx(1).num(1).val,1);
bcD_H(D_indx_H) = (  9.99*10^6 * fcmplx(1).bc(D_indx_H,1) + 1*10^5 );

% Neumann:
N_indx_H = setdiff(find(sf1==1),D_indx_H);
bcN_H = zeros(fcmplx(1).num(1).val,1);
bcN_H(N_indx_H) = cup31(N_indx_H,asf3==1) * ...
    (fcmplx(3).bfvol(asf3==1) .* (  fcmplx(3).dir(asf3==1,:) * [0;0;0]  ));

% Interior (solution) indexing
I_indx_H = setdiff(1:fcmplx(1).num(1).val,D_indx_H);

% ---------------------------------------
% Initial conditions

% potential (pressure):   ut0 = [u0]
pd_new = (  0*9.99*10^6 * fcmplx(1).bc(:,1) + 1*10^5  );

% dual flow rate (velocity):   q0 = fs2 * k2 * fBO_1 * ut0
qH_new = zeros(fcmplx(2).num(2).val,1);

% ---------------------------------------
% hydraulic system

% diffusion operator
AD_H = - fBO_1' * fs2 * k2_H * fBO_1;

% coefficient matrix for time derivative term
Itot_H = fs1(I_indx_H,:) * p1_H(:,I_indx_H);
% system matrix
Atot_H = AD_H(I_indx_H,I_indx_H);
% boundary condition and forcing function vector
BCtot_H = gF_H(I_indx_H) - AD_H(I_indx_H,:) * bcD_H  - bcN_H(I_indx_H);

% -------------------------------------------------------------------------
% THERMAL
% -------------------------------------------------------------------------
% Amount:           Heat energy
% Potential:        Temperature
% Capacity:         Volumetric heat capacity
% Conductivity:     Thermal conductivity

% ---------------------------------------
% dual thermal conductivity: [ k ]
k2_T = ((  0.75*10^0  )) *speye(fcmplx(2).num(2).val,fcmplx(2).num(2).val);

% ---------------------------------------
% dual volumetric heat capacity: [ rho * cp ]
p1_T = (  2.7*10^6  ) * speye(fcmplx(1).num(1).val,fcmplx(1).num(1).val);

% ---------------------------------------
% Internal production rate: 
% F = cup41 * [f];

% ---------------------------------------
% Boundary conditions

% Dirichlet: G1 = [gD]
D_indx_T = find( x > (maxx1-small) | x < (minx1+small) );
bcD_T = zeros(fcmplx(1).num(1).val,1);
bcD_T(D_indx_T) = (  100*(1-fcmplx(1).bc(D_indx_T,1)) + 283 );

% Neumann:
N_indx_T = setdiff(find(sf1==1),D_indx_T);
bcN_T = zeros(fcmplx(1).num(1).val,1);
bcN_T(N_indx_T) = cup31(N_indx_T,asf3==1) * ...
    (fcmplx(3).bfvol(asf3==1) .* ( fcmplx(3).dir(asf3==1,:)*[0;0;0] ));

% Interior (solution) indexing
I_indx_T = setdiff(1:fcmplx(1).num(1).val,D_indx_T);

% ---------------------------------------
% Initial conditions

% potential (temperature): ut0 = [u0]
td_new = (  0*(1-fcmplx(1).bc(:,1)) + 283  );

% dual flow rate: q0 = fs2 * k2 * fBO_1 * ut0
qT_new = fs2 * k2_T * ... 
    (fcmplx(2).bfvol .* (  fcmplx(2).dir*[0;0;0]  ));
% inital condition: G2 = cup21 * fs2 * v * [S0];

% ---------------------------------------
% Thermal system
AD_T = - fBO_1' * fs2 * k2_T * fBO_1;

% coefficient matrix for time derivative term
Itot_T = fs1(I_indx_T,:) * p1_T(:,I_indx_T);
% system matrix
Atot_T = AD_T(I_indx_T,I_indx_T);
% boundary condition and forcing function vector
BCtot_T = - AD_T(I_indx_T,:) * bcD_T  - bcN_T(I_indx_T);


% -------------------------------------------------------------------------
% solve coupled system
% -------------------------------------------------------------------------

% ---------------------------------------
% plot initial condition
% x-dir : pressure | fluid velocity
subplot(3,2,1); plot(fcmplx(1).bc(:,1),pd_new,'.')
subplot(3,2,2); plot(fcmplx(2).bc(:,1),qH_new,'.')

% z-dir : pressure | fluid velocity
subplot(3,2,3); plot(fcmplx(1).bc(:,3),pd_new,'.')
subplot(3,2,4); plot(fcmplx(2).bc(:,3),qH_new,'.')

% x-dir : temperature | temperature velocity
subplot(3,2,5); plot(fcmplx(1).bc(:,1),td_new,'.')
subplot(3,2,6); plot(fcmplx(2).bc(:,1),qT_new,'.')

pause%(0.01)

% ---------------------------------------
% solve time dependent problem (and set initial time t=0)
t=0;
for n=1:ndt
    % ---------------------------------------
    % update time of next step (setup for days = 86400 seconds)
    t = t+dt;
    disp(['--- ',num2str(t/86400),' / ',num2str(ndt*dt/86400),' ---'])

    % ---------------------------------------
    % store previous solution
    pd_old = pd_new;   qH_old = qH_new;
    td_old = td_new;   qT_old = qT_new;

    % ---------------------------------------
    % Solve hydraulic diffusion problem
    
    % update dirichlet boundary conditions (if they change)
    pd_new(D_indx_H) = bcD_H(D_indx_H);
    
    % Implicit Euler - more robust, but less accurate
    % pd_new(I_indx_H) = ( Itot_H - dt * Atot_H ) \ ...
    %     ( Itot_H * pd_old(I_indx_H) - dt * BCtot_H );
    
    % Trapezoidal (here for time INDEPENDENT matrices)
    pd_new(I_indx_H) = ( Itot_H - (dt/2) * Atot_H ) \ ...
        ( ( Itot_H + (dt/2) * Atot_H ) * pd_old(I_indx_H) ...
        - dt * BCtot_H);           

    % ---------------------------------------
    % compute dual hydraulic flux (velocity)
    qH_new = k2_H * fBO_1 * pd_new;

    % ---------------------------------------
    % computation of advective term using flux on 2-cells [ fcmplx(3) ]
    
    % diagonalize hydraulic flux (flux = star2*velocity)
    v = spdiags(star2 * qH_new,...
        0,fcmplx(3).num(3).val,fcmplx(3).num(3).val);
        
    % update both the thermal advective and term and thermal system
    % standard approach from Kiprian's paper
    % (must include correction for div(v)=0, in particular at boundaries)
    div_v = spdiags(fBO_1'*cup32*diag(v), ...
        0,fcmplx(1).num(1).val,fcmplx(1).num(1).val);
    AA_T = p1_T * ( fBO_1' * cup32 * v * cup13  -  div_v );
    % alternate (by IBP) - doesn't require div(v)=0 correction 
    % AA_T = p1_T * ( - cup31 * v * cup23 * fBO_1 );

    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Alternate approach using dual flux (velocity), rather than flux
    
    % diagonalize dual hydraulic flux
    % v = spdiags(qH_new, 0, fcmplx(2).num(2).val, fcmplx(2).num(2).val);
    
    % update both the thermal advective and term and thermal system
    % standard approach 
    % (must include correction for div(v)=0, in particular at boundaries)
    % div_v = spdiags(fBO_1'*fs2*diag(v), ...
    %   0,fcmplx(1).num(1).val,fcmplx(1).num(1).val);
    % AA_T = p1_T * ( fBO_1' * fs2 * v * cup12 - div_v );
    % alternate (by IBP) - doesn't require div(v)=0 correction
    % AA_T = p1_T * ( - cup21 * v * fs2 * fBO_1 );
    % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % ---------------------------------------
    % update advection matrix and boundary conditions

    % store values from previous step
    Atot_T_old = Atot_T;    % for trapezoidal time integration
    BCtot_T_old = BCtot_T;  % for trapezoidal time integration

    % compute updated matrix and boundary conditions
    Atot_T = AD_T(I_indx_T,I_indx_T) -  AA_T(I_indx_T,I_indx_T);
    BCtot_T = - ( AD_T(I_indx_T,:) - AA_T(I_indx_T,:) ) * bcD_T ...
        - bcN_T(I_indx_T);

    % ---------------------------------------
    % Solve thermal advection-diffusion problem
    td_new(D_indx_T) = bcD_T(D_indx_T);
    if n<=2 
        % use Implicit Euler startup if there are discontinuities in
        % initial or boundary conditions
        td_new(I_indx_T) = ( Itot_T - dt * Atot_T ) \ ...
            ( Itot_T * td_old(I_indx_T) - dt * BCtot_T );     % Euler
    else
        % otherwise use trapezoidal time integration
        td_new(I_indx_T) = ( Itot_T - (dt/2) * Atot_T ) \ ...
            ( ( Itot_T + (dt/2) * Atot_T_old ) * td_old(I_indx_T) ...
            - (dt/2) * BCtot_T - (dt/2) * BCtot_T_old );
    end

    % ---------------------------------------
    % compute thermal dual flux
    qT_new = fs2 * k2_T * fBO_1 * td_new;

    % ---------------------------------------
    % solution 2D
    % x-dir : pressure | fluid velocity
    subplot(3,2,1); plot(fcmplx(1).bc(:,1),pd_new,'.')
    subplot(3,2,2); plot(fcmplx(2).bc(:,1),qH_new,'.')

    % z-dir : pressure | fluid velocity
    subplot(3,2,3); plot(fcmplx(1).bc(:,3),pd_new,'.')
    subplot(3,2,4); plot(fcmplx(2).bc(:,3),qH_new,'.')

    % x-dir : temperature | temperature velocity
    subplot(3,2,5); plot(fcmplx(1).bc(:,1),td_new,'.')
    subplot(3,2,6); plot(fcmplx(2).bc(:,1),qT_new,'.')

    pause(0.01)
end


return










