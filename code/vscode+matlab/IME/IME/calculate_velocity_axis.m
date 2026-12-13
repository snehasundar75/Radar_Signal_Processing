function vel_axis = calculate_velocity_axis(beam)
% Calculates the Doppler velocity axis in m/s
    c = 299792458;
    fc = 205e6;
    lambda = c / fc;
    nfft = beam.m_sNFFT;
    
    % Convert PRI to seconds
    PRI = beam.m_fIntrPulsePeriod_us * 1e-6;
    
    % SCIENTIFIC FIX: Multiply by Coherent Integrations
    Ncoh = beam.m_sNumOfCohIntegrations;
    effective_PRI = PRI * Ncoh; 
    
    fd = (-nfft/2 : nfft/2-1) / (nfft * effective_PRI);
    vel_axis = -lambda * fd / 2;
end