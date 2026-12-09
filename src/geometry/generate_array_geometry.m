function [Tx, Rx, activeTxIndices] = generate_array_geometry()
%GENERATE_ARRAY_GEOMETRY Generate the planar Tx/Rx geometry from S_N_R1.m.
%
%   [Tx,Rx,activeTxIndices] = generate_array_geometry()
%
% Outputs:
%   Tx               37-by-2 array of transmitter coordinates [m].
%   Rx               61-by-2 array of receiver coordinates [m].
%   activeTxIndices  Original MATLAB indices of the 32 active transmitters.
%
% The coordinate construction, loop ordering, spacing, and inequalities
% are retained from the original S_N_R1.m script.

    % Receiver array: triangular/hexagonal lattice.
    dRx = 0.08;
    xRx = 0:8;
    yRx = 0:8;
    Rx = zeros(0, 2);
    k = 1;

    for i = 1:9
        for j = 1:9
            if (xRx(j) + yRx(i) >= 4) && ...
               (8 - xRx(j) + 8 - yRx(i) >= 4)
                Rx(k, 1) = -(xRx(j) + 0.5*yRx(i) - 6)*dRx;
                Rx(k, 2) = -(yRx(i) - 4)*dRx*sqrt(3)/2;
                k = k + 1;
            end
        end
    end

    % Transmitter array.
    dTx = 0.012;
    xTx = 0:6;
    yTx = 0:6;
    Tx = zeros(0, 2);
    k = 1;

    for i = 1:7
        for j = 1:7
            if (xTx(j) + yTx(i) >= 3) && ...
               (6 - xTx(j) + 6 - yTx(i) >= 3)
                Tx(k, 2) = -(xTx(j) + 0.5*yTx(i) - 4.5)*dTx;
                Tx(k, 1) = (yTx(i) - 3)*dTx*sqrt(3)/2;
                k = k + 1;
            end
        end
    end

    % Original active transmitter selection (32 of the 37 positions).
    activeTxIndices = [1:11, 14:18, 20:24, 27:37];

    assert(size(Tx,1) == 37, 'Expected 37 transmitter positions.');
    assert(size(Rx,1) == 61, 'Expected 61 receiver positions.');
    assert(numel(activeTxIndices) == 32, ...
        'Expected 32 active transmitter indices.');
end
