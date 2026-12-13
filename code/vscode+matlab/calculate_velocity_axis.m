function vel_axis = calculate_velocity_axis(beam)

    c = 299792458;

    fc = 205e6;

    lambda = c / fc;

    nfft = beam.m_sNFFT;

    PRI = beam.m_fIntrPulsePeriod_us * 1e-6;

    % IMPORTANT:
    % Whether coherent integrations modify this sampling interval
    % must be validated against the official raw-data definition.

    fd = (-nfft/2 : nfft/2-1) / (nfft * PRI);

    vel_axis = lambda * fd / 2;

end