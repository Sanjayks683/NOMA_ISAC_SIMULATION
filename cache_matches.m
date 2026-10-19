function [ok, why] = cache_matches(file, fp)
% CACHE_MATCHES True if a cached raw file was made by this configuration and code.
%
%   [ok, why] = cache_matches(file, fp) loads only the variable cache_fp from
%   file and compares it with fp (cache_fingerprint). why says what differs:
%   a missing file or fingerprint, the configuration, or the files whose
%   source changed.
    ok = false;
    if ~exist(file, 'file')
        why = 'no cached file';
        return;
    end
    if ~ismember('cache_fp', who('-file', file))
        why = 'cached file has no fingerprint (made before fingerprints, or by other code)';
        return;
    end
    old = load(file, 'cache_fp');
    old = old.cache_fp;
    ok = isequaln(old, fp);
    if ok
        why = '';
    elseif ~isequaln(old.setup, fp.setup)
        why = 'configuration differs';
    else
        changed = setxor(old.files, fp.files);
        common = intersect(old.files, fp.files);
        for i = 1:numel(common)
            if ~isequal(old.code{strcmp(old.files, common{i})}, fp.code{strcmp(fp.files, common{i})})
                changed{end+1} = common{i}; %#ok<AGROW>
            end
        end
        why = ['source changed: ', strjoin(changed, ', ')];
    end
end
