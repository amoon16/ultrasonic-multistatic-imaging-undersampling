function result = simulate_point_target(options)
%SIMULATE_POINT_TARGET Simulate the point-scatterer imaging example in S_N_R1.m.
%
%   result = simulate_point_target()
%   result = simulate_point_target(options)
%
% The function retains the original script's processing sequence:
%   1. Construct the frequency-dependent propagation field.
%   2. Create the point-scatterer mask.
%   3. Calculate Tx-to-grid propagation distances for 32 active Tx.
%   4. Apply the receiver spatial distribution.
%   5. Apply the conjugated spatial reference spectrum.
%   6. Apply phase compensation and coherently sum over transmitters
%      and frequency points.
%
% The 32 active transmitters are selected using the original indx vector.
% All 61 generated receiver positions, including the central receiver,
% are used.
%
% Optional fields:
%   Nx, Ny, DX, DY, c, h, Nf, f1, f2  See calculate_array_response.
%   targetRadius  Point-target mask radius in metres (default 0.01).
%   makePlots     Create the original-style diagnostic figures (default true).
%
% The original script is preserved in legacy/S_N_R1.m. This function adds
% bounds checks for spatial-distribution indexing and uses explicit array
% dimensions; these implementation safeguards do not change the intended
% formulas.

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
    targetRadius = getOption(options, 'targetRadius', 0.01);
    makePlots = getOption(options, 'makePlots', true);

    [Tx, Rx, activeTxIndices] = generate_array_geometry();
    TTX0 = Tx(activeTxIndices, :);
    Ns = size(TTX0,1);
    Nrr = size(Rx,1);

    assert(Ns == 32, 'Point-target simulation expects 32 transmitters.');
    assert(Nrr == 61, 'Point-target simulation expects 61 receivers.');

    nxGrid = 0:Nx-1;
    nyGrid = 0:Ny-1;
    X = (nxGrid/Nx - 0.5)*DX;
    Y = (nyGrid/Ny - 0.5)*DY;

    nf = 0:Nf-1;
    F = f1 + (f2-f1)/Nf*nf;
    K = 2*pi*F/c;

    % Frequency-dependent spatial reference field (original Gnf model).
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

    % Receiver spatial distribution (61 positions).
    RD = zeros(Nx, Ny);
    for i = 1:Nrr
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

    % Point-scatterer mask. The source defines a circular region around
    % the origin with radius < 0.01 m.
    M = zeros(Nx, Ny);
    for ix = 1:Nx
        for iy = 1:Ny
            if sqrt(X(ix)^2 + Y(iy)^2) < targetRadius
                M(ix,iy) = 1;
            end
        end
    end

    % Distances from each active transmitter to every image-grid point.
    dist = zeros(Ns, Nx, Ny);
    for s = 1:Ns
        for ix = 1:Nx
            for iy = 1:Ny
                dist(s,ix,iy) = sqrt( ...
                    (TTX0(s,1)-X(ix))^2 + ...
                    (TTX0(s,2)-Y(iy))^2 + h^2);
            end
        end
    end

    % Forward field from the point scatterer, followed by receiver
    % spatial weighting.
    Unf = complex(zeros(Nf, Ns, Nx, Ny));
    U1nf = complex(zeros(Nf, Ns, Nx, Ny));

    for k = 1:Nf
        referenceSpectrum = reshape(FGnf(k,:,:), Nx, Ny);
        for s = 1:Ns
            distancePlane = reshape(dist(s,:,:), Nx, Ny);
            tmp = M .* exp(1i*K(k)*distancePlane);
            Unf(k,s,:,:) = ifft2(fft2(tmp) .* referenceSpectrum);

            forwardPlane = reshape(Unf(k,s,:,:), Nx, Ny);
            U1nf(k,s,:,:) = RD .* forwardPlane;
        end
    end

    % Spatial matched filtering using the conjugated reference spectrum.
    U2nf = complex(zeros(Nf, Ns, Nx, Ny));
    for k = 1:Nf
        referenceConjugate = conj(reshape(FGnf(k,:,:), Nx, Ny));
        for s = 1:Ns
            weightedPlane = reshape(U1nf(k,s,:,:), Nx, Ny);
            U2nf(k,s,:,:) = ifft2(fft2(weightedPlane) .* referenceConjugate);
        end
    end

    % Phase compensation. The original script assigns the product for
    % each frequency/transmitter; it does not accumulate over k here.
    U3nf = complex(zeros(Ns, Nf, Nx, Ny));
    for s = 1:Ns
        for k = 1:Nf
            matchedPlane = reshape(U2nf(k,s,:,:), Nx, Ny);
            phaseCompensation = exp(-1i*K(k)*reshape(dist(s,:,:), Nx, Ny));
            sm = phaseCompensation .* matchedPlane;
            U3nf(s,k,:,:) = sm;
        end
    end

    % Coherent sum over transmitters, then over frequency points.
    U4nf = complex(zeros(Nf, Nx, Ny));
    for k = 1:Nf
        sm = zeros(Nx, Ny);
        for s = 1:Ns
            sm = sm + reshape(U3nf(s,k,:,:), Nx, Ny);
        end
        U4nf(k,:,:) = sm;
    end

    sm = reshape(U4nf(1,:,:), Nx, Ny);
    for k = 2:Nf
        sm = sm + reshape(U4nf(k,:,:), Nx, Ny);
    end

    smlr = M .* abs(sm);
    bgr = abs(sm) - smlr;

    Esig = sum(smlr(:))^2;
    Ense = sum(bgr(:))^2;
    signalToBackgroundRatio = Esig / Ense;
    signalToBackgroundRatio_dB = 10*log10(signalToBackgroundRatio);

    result = struct( ...
        'X', X, 'Y', Y, 'Tx', Tx, 'Rx', Rx, ...
        'activeTxIndices', activeTxIndices, 'activeTx', TTX0, ...
        'frequencies', F, 'wavenumbers', K, ...
        'targetMask', M, 'distance', dist, ...
        'receiverDistribution', RD, ...
        'Gnf', Gnf, 'FGnf', FGnf, ...
        'Unf', Unf, 'U1nf', U1nf, 'U2nf', U2nf, ...
        'U3nf', U3nf, 'U4nf', U4nf, ...
        'imageComplex', sm, 'signalComponent', smlr, ...
        'backgroundComponent', bgr, ...
        'Esig', Esig, 'Ense', Ense, ...
        'signalToBackgroundRatio', signalToBackgroundRatio, ...
        'signalToBackgroundRatio_dB', signalToBackgroundRatio_dB, ...
        'soundVelocity', c, 'height', h);

    if makePlots
        plot_point_target_result(result);
    end
end

function value = getOption(options, fieldName, defaultValue)
    if isfield(options, fieldName) && ~isempty(options.(fieldName))
        value = options.(fieldName);
    else
        value = defaultValue;
    end
end
