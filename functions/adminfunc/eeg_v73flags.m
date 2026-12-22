% EEG_V73FLAGS - return MAT-file v7.3 flags for SAVE (-nocompression on R2017a+)

function flags = eeg_v73flags()

persistent cachedFlags
if isempty(cachedFlags)
    if ismatlab && exist('verLessThan', 'file') && ~verLessThan('matlab', '9.2')
        cachedFlags = { '-v7.3' '-nocompression' };
    else
        cachedFlags = { '-v7.3' };
    end
end
flags = cachedFlags;
