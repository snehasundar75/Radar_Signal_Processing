function [vel_axis, lambda, delta_R, altitudes] = util_vel_axis(beam)
% UTIL_VEL_AXIS Computes physical Doppler velocity axis and altitude axis.

    c = 299792458;
    f0 = 205e6;
    lambda = c / f0;

    delta_t = beam.m_fIntrPulsePeriod_us * 1e-6 * beam.m_sNumOfCohIntegrations;
    fs = 1 / delta_t;
    nfft = beam.m_sNFFT;
    df = fs / nfft;

    fd = (-nfft/2 : nfft/2 - 1) * df;
    
    % Meteorological convention: positive = away from radar (outflow)
    vel_axis = -lambda * fd / 2;

    delta_R = c * beam.m_fBaudLength_us * 1e-6 / 2;
    altitudes = (0:(beam.m_sNumOfRangeBins - 1)) * delta_R;
end
