function plot_point_target_result(result)
%PLOT_POINT_TARGET_RESULT Display geometry, target, and simulated image.
%
%   plot_point_target_result(result)
%
% The geometry plot follows the transmitter/receiver coordinate convention
% used by S_N_R1.m. The image is displayed in centimetres.

    figure('Name','Planar multistatic array geometry');
    hold on;
    plot(result.Tx(:,1)*100, result.Tx(:,2)*100, '.', ...
        'DisplayName','Transmitter positions');
    plot(result.Rx(:,1)*100, result.Rx(:,2)*100, 'o', ...
        'DisplayName','Receiver positions');
    plot(result.activeTx(:,1)*100, result.activeTx(:,2)*100, 'x', ...
        'DisplayName','Active transmitters');
    xlabel('x, cm');
    ylabel('y, cm');
    axis equal;
    grid on;
    legend('Location','best');
    title('Planar multistatic array geometry');

    figure('Name','Point scatterer mask');
    imagesc(result.X*100, result.Y*100, result.targetMask.');
    axis xy equal tight;
    xlabel('x, cm');
    ylabel('y, cm');
    title('Point-scatterer mask');
    colormap gray;

    figure('Name','Point-target reconstruction');
    mesh(result.X*100, result.Y*100, -abs(result.imageComplex).');
    view(2);
    axis(100*[-0.78/2-0.01, 0.78/2+0.01, ...
              -0.78/2-0.01, 0.78/2+0.01]);
    xlabel('x, cm');
    ylabel('y, cm');
    title('Spatially matched-filtered point-target image');
    colormap gray;
    colorbar;

    fprintf('Signal/background ratio: %.6g\n', ...
        result.signalToBackgroundRatio);
    fprintf('Signal/background ratio: %.3f dB\n', ...
        result.signalToBackgroundRatio_dB);
end
