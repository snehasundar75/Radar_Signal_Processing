function Header = read_raw_data_205mhz(filepath)
    
    fPtr = fopen(filepath, 'rb');
    if fPtr == -1
        error('Cannot open file: %s', filepath);
    end
    
    % The total number of beams is at byte offset 120 (zero-indexed)
    fseek(fPtr, 120, 'bof');
    beam_count = double(fread(fPtr, 1, 'int16'));
    fseek(fPtr, 0, 'bof');
    
    if isempty(beam_count) || beam_count <= 0
        fclose(fPtr);
        Header = RadarData205.empty;
        return;
    end
    
    Header(beam_count) = RadarData205();
    
    for beam_No = 1:beam_count
        % Read the 1024 byte header
        hdrBytes = fread(fPtr, 1024, 'uint8=>uint8');
        if length(hdrBytes) < 1024
            break;
        end
        
        magicNum = double(typecast(hdrBytes(1:2), 'int16'));
        if magicNum ~= 369
            warning('Wrong File Selected: Magic Number mismatch.');
            fclose(fPtr);
            return;
        end
        
        % Extract relevant metadata
        Header(beam_No).m_sNumOfRangeBins         = double(typecast(hdrBytes(3:4), 'int16'));
        Header(beam_No).m_fBaudLength_us          = double(typecast(hdrBytes(5:8), 'single'));
        Header(beam_No).m_sNFFT                   = double(typecast(hdrBytes(9:10), 'int16'));
        Header(beam_No).m_sNumOfCohIntegrations   = double(typecast(hdrBytes(11:12), 'int16'));
        Header(beam_No).m_sNumOfInCohIntegrations = double(typecast(hdrBytes(13:14), 'int16'));
        Header(beam_No).m_fIntrPulsePeriod_us     = double(typecast(hdrBytes(17:20), 'single'));
        Header(beam_No).m_fAzimuth                = double(typecast(hdrBytes(685:688), 'single'));
        Header(beam_No).m_fOffZenith              = double(typecast(hdrBytes(689:692), 'single'));
        
        % Validate InCohIntegrations
        if Header(beam_No).m_sNumOfInCohIntegrations <= 0
            Header(beam_No).m_sNumOfInCohIntegrations = 1;
        end
        
        nRangeBins = Header(beam_No).m_sNumOfRangeBins;
        nNFFT = Header(beam_No).m_sNFFT;
        nInCoh = Header(beam_No).m_sNumOfInCohIntegrations;
        dataBlockSize = nRangeBins * nNFFT;
        
        Header(beam_No).BeamData = zeros(nRangeBins, nNFFT, nInCoh);
        
        for InCohIntegration = 1:nInCoh
            if InCohIntegration ~= 1
                [~, headerDataCount] = fread(fPtr, 1024, 'int8');
                if headerDataCount ~= 1024
                    error('Expected Header Data Count 1024, got %d', headerDataCount);
                end
            end
            
            % Read raw IQ data (interleaved 32-bit integers)
            rawData = fread(fPtr, [2, dataBlockSize], 'int32');
            in_data = complex(rawData(1, :), rawData(2, :));
            
            % Reshape into (RangeBins x NFFT)
            Header(beam_No).BeamData(:, :, InCohIntegration) = reshape(in_data, [nRangeBins, nNFFT]);
        end
    end
    fclose(fPtr);
end