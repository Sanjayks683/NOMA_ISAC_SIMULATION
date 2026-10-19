function meta = reproducibility_seed(study, part)
% REPRODUCIBILITY_SEED Fixed random streams for the core simulation studies.
% The long image and mission studies retain their documented scene seeds.
% Resetting at each entry makes a study independent of previously run jobs.
    if nargin < 2, part = 'default'; end
    switch study
        case 'main'
            seed = 41001;
        case 'link'
            parts = {'flat', 'multipath', 'iterflat', 'itermultipath', 'sensing'};
            idx = find(strcmp(part, parts), 1);
            if isempty(idx), error('reproducibility_seed:Part', 'Unknown link part: %s.', part); end
            seed = 42000 + idx;
        case 'impairment'
            if strcmp(part, 'comm'), seed = 43001;
            elseif strcmp(part, 'sensing'), seed = 43002;
            else, error('reproducibility_seed:Part', 'Unknown impairment part: %s.', part);
            end
        case 'clutter'
            seed = 44001;
        case 'window'
            seed = 45001;
        case 'sar_model_check'
            seed = 46001;
        otherwise
            error('reproducibility_seed:Study', 'Unknown study: %s.', study);
    end
    rng(seed, 'twister');
    meta = struct('study', study, 'part', part, 'seed', seed, ...
        'generator', 'twister', 'matlab_version', version);
end
