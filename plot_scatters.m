%% create the computational grid
Nx = 1024;           % number of grid points in the x (row) direction
Ny = 512;          % number of grid points in the y (column) direction

dx = 90e-6;        % grid point spacing in the x direction [m]
dy = 90e-6;        % grid point spacing in the y direction [m]


kgrid = kWaveGrid(Nx, dx, Ny, dy);

%% define the properties of the propagation medium

c0 = 1540;                  % [m/s]
rho0 = 997;                % [kg/m^3]
medium.alpha_coeff = 0.75;  % [dB/(MHz^y cm)]
medium.alpha_power = 1.5;

% medium.alpha_coeff = 0;  % [dB/(MHz^y cm)]
% medium.alpha_power = 0;

scattering_c = 2050;
scattering_rho = 500; 

%% create time array

t_end = (Nx*dx)*2.5/c0;
kgrid.t_array = makeTime(kgrid, c0, [], t_end);

%% transducer array position
num_elements = 80;
element_width = 3; % in grid points
transducer_width = num_elements*element_width; % in grid points  
start_index = Ny/2 - round(transducer_width/2) + 1; 

%% tx source

nx_offset = 25;       
source.p_mask=zeros(Nx,Ny); %same size as the computational grid
%array
source.p_mask(nx_offset,start_index:start_index + transducer_width - 1 )=1;
source.p_mask(nx_offset+1,start_index:start_index + transducer_width - 1 )=1;
%% define scatters
scatter_region = zeros(Nx,Ny);
%%
nx_step = 50;
ny_step=50;
scatter_region(nx_offset+80:nx_step:end,start_index+10:ny_step:start_index+ny_step*6)=1;

%%
scatter_region(nx_offset+1+80:nx_step:end,start_index+10:ny_step:start_index+ny_step*6)=1;
scatter_region(nx_offset-1+80:nx_step:end,start_index+10:ny_step:start_index+ny_step*6)=1;
scatter_region(nx_offset+80:nx_step:end,start_index+1+10:ny_step:start_index+ny_step*6)=1;
scatter_region(nx_offset+80:nx_step:end,start_index-1+10:ny_step:start_index+ny_step*6)=1;
scatter_region(nx_offset+1+80:nx_step:end,start_index+1+10:ny_step:start_index+ny_step*6)=1;
scatter_region(nx_offset+1+80:nx_step:end,start_index-1+10:ny_step:start_index+ny_step*6)=1;
scatter_region(nx_offset-1+80:nx_step:end,start_index+1+10:ny_step:start_index+ny_step*6)=1;
scatter_region(nx_offset-1+80:nx_step:end,start_index-1+10:ny_step:start_index+ny_step*6)=1;

%%

sound_speed_map = ones(Nx,Ny).*c0;  % [m/s]
sound_speed_map(scatter_region==1) = scattering_c;
medium.sound_speed = sound_speed_map;

density_map = ones(Nx,Ny).*rho0;
density_map(scatter_region==1) = scattering_rho;
medium.density = density_map;
%% define sensor mask

sensor.mask = zeros(Nx,Ny);
sensor.mask(nx_offset, start_index:start_index + transducer_width- 1) = 1;
%%
IMAGE_xaxis = [(-nx_offset) (Nx-nx_offset)]*dx*1e3;
IMAGE_yaxis = [(0-Ny/2) (Ny/2-1)]*dx*1e3;
figure
imagesc(IMAGE_yaxis,IMAGE_xaxis,scatter_region+source.p_mask)
xlabel('Lateral distancce(mm)','FontSize', 14)
ylabel('Depth (mm)','FontSize', 14)
title('Experiment Setup for GE probe');
axis equal; axis tight;
figure
imagesc(scatter_region+source.p_mask)
axis equal; axis tight;