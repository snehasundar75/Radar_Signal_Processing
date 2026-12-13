classdef RadarData205
    % RadarData205  Value class representing one beam's header and IQ data for 205 MHz radar.
    
    properties
        m_sNumOfRangeBins            (1, 1) double
        m_sNFFT                      (1, 1) double 
        m_sNumOfCohIntegrations      (1, 1) double
        m_sNumOfInCohIntegrations    (1, 1) double
        m_fIntrPulsePeriod_us        (1, 1) double
        m_fBaudLength_us             (1, 1) double
        m_fAzimuth                   (1, 1) double  
        m_fOffZenith                 (1, 1) double  
        
        % ------------- Raw IQ data ---------------------------------------
        BeamData               (:, :, :) double  % double complex (RangeBins × NFFT × InCohIntegrations)
        
        % ------------- Processed Spectra ---------------------------------
        spectra                (:, :) double     % double (RangeBins × NFFT) - power spectrum
    end
end