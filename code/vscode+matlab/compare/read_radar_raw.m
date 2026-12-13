function Header = read_radar_raw(filepath)
% READ_RADAR_RAW Self-contained binary parser for 205 MHz ST Radar .raw files.
%
% Output:
%   Header : Array of 5 structs, one for each beam direction.

    fPtr = fopen(filepath, 'rb');
    if fPtr == -1
        error('Cannot open raw radar file: %s', filepath);
    end

    % Check number of beams at byte offset 120
    fseek(fPtr, 120, 'bof');
    beam_count = double(fread(fPtr, 1, 'int16'));
    fseek(fPtr, 0, 'bof');

    if isempty(beam_count) || beam_count <= 0
        fclose(fPtr);
        error('Invalid beam count in radar file: %s', filepath);
    end

    Header = struct([]);

    for b = 1:beam_count
        hdrBytes = fread(fPtr, 1024, 'uint8=>uint8');
        if length(hdrBytes) < 1024
            break;
        end

        magicNum = double(typecast(hdrBytes(1:2), 'int16'));
        if magicNum ~= 369
            fclose(fPtr);
            error('Invalid Magic Number (%d). Expected 369.', magicNum);
        end

        Header(b).m_sNumOfRangeBins         = double(typecast(hdrBytes(3:4), 'int16'));
        Header(b).m_fBaudLength_us          = double(typecast(hdrBytes(5:8), 'single'));
        Header(b).m_sNFFT                   = double(typecast(hdrBytes(9:10), 'int16'));
        Header(b).m_sNumOfCohIntegrations   = double(typecast(hdrBytes(11:12), 'int16'));
        Header(b).m_sNumOfInCohIntegrations = double(typecast(hdrBytes(13:14), 'int16'));
        Header(b).m_fIntrPulsePeriod_us     = double(typecast(hdrBytes(17:20), 'single'));
        Header(b).m_fAzimuth                = double(typecast(hdrBytes(685:688), 'single'));
        Header(b).m_fOffZenith              = double(typecast(hdrBytes(689:692), 'single'));

        if Header(b).m_sNumOfInCohIntegrations <= 0
            Header(b).m_sNumOfInCohIntegrations = 1;
        end

        nBins = Header(b).m_sNumOfRangeBins;
        nNFFT = Header(b).m_sNFFT;
        nInCoh = Header(b).m_sNumOfInCohIntegrations;
        blockSize = nBins * nNFFT;

        Header(b).BeamData = zeros(nBins, nNFFT, nInCoh);

        for inCoh = 1:nInCoh
            if inCoh ~= 1
                [~, cnt] = fread(fPtr, 1024, 'int8');
                if cnt ~= 1024, break; end
            end
            rawData = fread(fPtr, [2, blockSize], 'int32');
            in_data = complex(rawData(1, :), rawData(2, :));
            Header(b).BeamData(:, :, inCoh) = reshape(in_data, [nBins, nNFFT]);
        end
    end
    fclose(fPtr);
end
