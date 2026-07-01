% -------------------------------------------------------------------------
% preliminaries
% -------------------------------------------------------------------------
clc;
close all;
clear;

% ---------------------------------------------------------------------
% ---------------------------------------------------------------------
filename = sprintf('nfrom_morpho-cube(5).tess');
filename = sprintf('n100-id1.tess');
%filename = sprintf('8grains.tess');
disp(['>> Processing ', filename]);

% ---------------------------------------------------------------------
% create Voronoi complex structure
% ---------------------------------------------------------------------
vcmplx = setup_complex(4);
vcmplx(1).name='vertex'; vcmplx(2).name='edge';
vcmplx(3).name='face';   vcmplx(4).name='polyhedron';

% ---------------------------------------------------------------------
% read Neper .tess file for Voronoi complex
% ---------------------------------------------------------------------
disp(['>> read Neper .tess file (', filename, ') for Voronoi complex']);
[vcmplx] = read_tess(filename, vcmplx);

% ---------------------------------------------------------------------
% scaling - if needed for physical model
% ---------------------------------------------------------------------
scale = 1;
vcmplx(1).bc = scale*vcmplx(1).bc;
vcmplx(4).cc = scale*vcmplx(4).cc;

% ---------------------------------------------------------------------
% get Voronoi geometry
% ---------------------------------------------------------------------
disp('>> get Voronoi geometry');
vcmplx = vgeo(vcmplx);

% ---------------------------------------------------------------------
% build Voronoi connectivity
% ---------------------------------------------------------------------
disp('>> build Voronoi connectivity');
vcmplx = vcon(vcmplx);

% ---------------------------------------------------------------------
% create Forman complex structure
% ---------------------------------------------------------------------
disp('>> create Forman complex structure');
fcmplx = setup_complex(4);
fcmplx(1).name='vertex'; fcmplx(2).name='edge';
fcmplx(3).name='face';   fcmplx(4).name='polyhedron';

% ---------------------------------------------------------------------
% setup Forman complex from Voronoi complex
% ---------------------------------------------------------------------
disp('>> setup Forman complex from Voronoi complex');
fcmplx = v2f(fcmplx, vcmplx);
clear vcmplx; % to reduce memory usage

% ---------------------------------------------------------------------
% build Forman connectivity - boundary operator fBO_1
% ---------------------------------------------------------------------
disp('>> build Forman connectivity');
fcmplx = fcon(fcmplx);

% get 0-1 boundary operator
fBO_1 = build_BO(fcmplx, 1);

% get 2-3 boundary operator for boundary conditions
fBO_3 = build_BO(fcmplx, 3); sf3 = full(sum(fBO_3,1))'; asf3 = abs(sf3);
clear fBO_3 % to reduce memory usage

% ---------------------------------------------------------------------
% get Forman geometry
% ---------------------------------------------------------------------
disp('>> get Forman geometry');
% Kiprian 2023
fcmplx = fgeo2026(fcmplx);
cup31 = cup_mat(fcmplx,3,1);
cup32 = cup_mat(fcmplx,3,2); 
cup13 = cup_mat(fcmplx,1,3);
star2 = build_star2026(fcmplx,2);

% Boom 2026
% fcmplx = fgeo2026_3(fcmplx);
% cup12 = cup_mat_3(fcmplx,1,2); 
% cup31 = cup_mat_3(fcmplx,3,1);
% cup32 = cup_mat_3(fcmplx,3,2); 
% cup13 = cup_mat_3(fcmplx,1,3);
% star2 = build_star2026_3(fcmplx,2); % only for some implementations

% ---------------------------------------------------------------------
% get Forman coboundary star - fCBS_1
% ---------------------------------------------------------------------
disp('>> get Forman coboundary star');
fs1 = spdiags(fcmplx(1).fvol, 0,fcmplx(1).num(1).val,fcmplx(1).num(1).val);
fs2 = spdiags(fcmplx(2).fvol, 0,fcmplx(2).num(2).val,fcmplx(2).num(2).val);

% ---------------------------------------------------------------------
% set up graphite model for diffusion coefficients
% ---------------------------------------------------------------------
%model;

% ---------------------------------------------------------------------
% solve coupled problem
% ---------------------------------------------------------------------
%solve_forman_Coupled_prml;

