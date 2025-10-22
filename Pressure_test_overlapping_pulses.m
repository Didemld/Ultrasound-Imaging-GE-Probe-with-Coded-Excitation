close all 
clear all
clc

%%
initialize_GE
%%
sensor.mask = zeros(Nx,Ny);
sensor.mask(:,:) = 1;
%% Source = burst
tone_burst_freq = 2.8*1e6;          % [Hz]
tone_burst_cycles = 3;
sampling_freq = 1/kgrid.dt;     % [Hz] 
steering_angle = 0;            % [deg]
element_spacing = dx;           % [m]
base_pulse = toneBurst(sampling_freq, tone_burst_freq, tone_burst_cycles);
numelements = num_elements;
%% encoding matrix C
%  load A_tr_1.8MGE5_204&238_200&139_down4.mat
% load A_tr_2.8MGE3_431&240_587&137_down6.mat
% load A_tr_2.8MGE3_389&240_442&137_down6.mat
% load A_tr_2.8MGE5_431&366_587&82_down6.mat
% load A_tr_2.8MGE3_431&200_587&1_down6.mat
load A_tr_2.8MGE20_1_1_587_256_down6.mat
pulse_length = length(base_pulse);
code_length =20;
A_real = real(A_tr);
[V,D] = eig(A_real);  % calculate eigenvectors and eigenvalues of A
[lambda, idx] = max(diag(D));  % find largest eigenvalue and its index

IMAGE_xaxis = [(-nx_offset) (Nx-nx_offset)]*dx*1e3;
IMAGE_yaxis = [(0-Ny/2) (Ny/2-1)]*dx*1e3;
figure
xlabel('(mm)')
ylabel('(mm)')
h =1;
for e = 1:10
    c_real = V(:, idx-(e-1));  % extract corresponding complex eigenvector
    c_normalized = c_real / norm(c_real);  % normalize to satisfy constraint
    C = reshape(c_normalized,numelements,code_length);
    Code = C;
    excitation_length = length(base_pulse);
    excitation_signals = zeros(excitation_length*code_length,transducer_width);
    
    new_length = excitation_length*code_length/2 + excitation_length/2;
    overlapping = zeros(new_length,numelements);
    for i = 1:numelements
        for s = 1:code_length
            temp = zeros(new_length,1);
            temp((s-1)*(pulse_length/2)+1:(s-1)*(pulse_length/2)+pulse_length,1) = (base_pulse*Code(i,s))';
            overlapping(:,i) =  overlapping(:,i)+temp;
        end
    end
    
    for m = 1:numelements
        for k = 1:code_length
            excitation_signals(1:new_length,(m-1)*element_width+1:m*element_width) = repmat(overlapping(:,m),1,element_width);
        end
    end
    excitation_signals = excitation_signals.*10;
    filtered_signals=zeros(length(kgrid.t_array),transducer_width);
    for i=1:transducer_width
        excitation_signal_zeropad = zeros(length(kgrid.t_array),1);
        excitation_signal_zeropad(1:size(excitation_signals,1))=excitation_signals(:,i);
        filtered_signals(:,i) = filterTimeSeries(kgrid, medium, excitation_signal_zeropad);
    end
    % Source = burst
    source.p = (filtered_signals)';

    % scatter RF

    sensor.record = {'p_max'};
    sensor_data = kspaceFirstOrder2DG(kgrid, medium, source, sensor);

    %
    % reshape the returned rms and max fields to their original position
    sensor_data.p_max = reshape(sensor_data.p_max, [Nx, Ny]);
    subplot(2,5,h)
    p_max = 10*log10(sensor_data.p_max./max(sensor_data.p_max(:)));
    imagesc(IMAGE_yaxis,IMAGE_xaxis,p_max);
    title([num2str(e),'th',' eigenvector '])
    caxis([-40 0])
    axis equal; axis tight;
    impixelinfo
    h = h+1;
end

sgtitle('maximum pressure field of optimized codes - pitch =0.32lambda') 
