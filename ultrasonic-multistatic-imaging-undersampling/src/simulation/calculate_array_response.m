function response = calculate_array_response(options)
%CALCULATE_ARRAY_RESPONSE Reproduce the array-response calculations in S_N_R1.m.
%
%   response = calculate_array_response()
%   response = calculate_array_response(options)
%
% This function implements the original script's frequency-dependent
% propagation field, transmitter/receiver spatial distributions, and
% corresponding PTnf/PRnf convolutions.
%
% Optional fields in OPTIONS:
%   Nx, Ny       Grid dimensions (default 256, 256).
%   DX, DY       Grid extents in metres (default 0.78, 0.78).
%   c            Sound velocity in m/s (default 340).
%   h            Propagation height in metres (default 0.3).
%   Nf           Number of frequency points (default 16).
%   f1, f2       Frequency limits in Hz (default 38000, 43000).
%
% Note: the original script uses the active 32-transmitter subset for this
% refactored calculation, following the requested point-target setup.
% The original legacy script remains unchanged for exact comparison.

    if nargin < 1
        options = struct();
    end

    Nx = getOption(options, 'Nx', 256);
    Ny = getOption(options, 'Ny', 256);
    DX = getOption(options, 'DX', 0.78);
    DY = getOption(options, 'DY', 0.78);
    c  = getOption(options, 'c', 340);
    h  = getOption(options, 'h', 0.3);
    Nf = getOption(options, 'Nf', 16);
    f1 = getOption(options, 'f1', 38000);
    f2 = getOption(options, 'f2', 43000);

    [Tx, Rx, activeTxIndices] = generate_array_geometry();
    TTX0 = Tx(activeTxIndices, :);

    nxGrid = 0:Nx-1;
    nyGrid = 0:Ny-1;
    X = (nxGrid/Nx - 0.5)*DX;
    Y = (nyGrid/Ny - 0.5)*DY;

    nf = 0:Nf-1;
    F = f1 + (f2-f1)/Nf*nf;
    K = 2*pi*F/c;

    Gnf = zeros(Nf, Nx, Ny);
    for ix = 1:Nx
        for iy = 1:Ny
            r = sqrt(X(ix)^2 + Y(iy)^2 + h^2);
            Gnf(:,ix,iy) = exp(1i*K(:)*r)/r .* ...
                exp(-((ix-Nx/2)^2 + (iy-Ny/2)^2)/(Nx*0.55)^2);
        end
    end

    FGnf = zeros(size(Gnf));
    for k = 1:Nf
        plane = reshape(Gnf(k,:,:), Nx, Ny);
        FGnf(k,:,:) = fft2(fftshift(plane));
    end

    % Transmitter spatial distribution. The coordinate order follows
    % the original script: Tx(:,2) maps to grid x; Tx(:,1) to grid y.
    SD = zeros(Nx, Ny);
    for i = 1:size(TTX0,1)
        x = TTX0(i,2)*Nx/DX + Nx/2;
        y = TTX0(i,1)*Ny/DY + Ny/2;
        ix0 = floor(x);
        iy0 = floor(y);
        kx = x - ix0;
        ky = y - iy0;

        for mx = -4:4
            for my = -4:4
                ix = ix0 + mx;
                iy = iy0 + my;
                if ix >= 1 && ix <= Nx && iy >= 1 && iy <= Ny
                    SD(ix,iy) = exp(-((mx-kx)^2 + (my-ky)^2)) + SD(ix,iy);
                end
            end
        end
    end

    % Receiver spatial distribution; all 61 receivers are included.
    RD = zeros(Nx, Ny);
    for i = 1:size(Rx,1)
        x = Rx(i,2)*Nx/DX + Nx/2;
        y = Rx(i,1)*Ny/DY + Ny/2;
        ix0 = floor(x);
        iy0 = floor(y);
        kx = x - ix0;
        ky = y - iy0;

        for mx = -4:4
            for my = -4:4
                ix = ix0 + mx;
                iy = iy0 + my;
                if ix >= 1 && ix <= Nx && iy >= 1 && iy <= Ny
                    RD(ix,iy) = exp(-((mx-kx)^2 + (my-ky)^2)) + RD(ix,iy);
                end
            end
        end
    end

    FSD = fft2(SD);
    FRD = fft2(RD);
    PTnf = zeros(Nf, Nx, Ny);
    PRnf = zeros(Nf, Nx, Ny);

    for k = 1:Nf
        plane = reshape(Gnf(k,:,:), Nx, Ny);
        PTnf(k,:,:) = ifft2(FSD .* fft2(plane));
        PRnf(k,:,:) = ifft2(FRD .* fft2(plane));
    end

    response = struct( ...
        'X', X, 'Y', Y, 'F', F, 'K', K, ...
        'Gnf', Gnf, 'FGnf', FGnf, ...
        'SD', SD, 'RD', RD, 'PTnf', PTnf, 'PRnf', PRnf, ...
        'Tx', Tx, 'Rx', Rx, 'activeTxIndices', activeTxIndices, ...
        'activeTx', TTX0, 'soundVelocity', c);

end

function value = getOption(options, fieldName, defaultValue)
    if isfield(options, fieldName) && ~isempty(options.(fieldName))
        value = options.(fieldName);
    else
        value = defaultValue;
    end
end
