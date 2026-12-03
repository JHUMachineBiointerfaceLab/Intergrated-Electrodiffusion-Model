function [cvs] = CalcCVs(t, V, xC)

    assert(size(V, 2) == 2)
    assert(length(xC) == 2)
    assert(length(t) == size(V, 1))

    min_ap_threshold = -10;

    [~, starts] = findpeaks(V(:,1), ...
        "MinPeakHeight", min_ap_threshold, ...
        "MinPeakProminence", 10);
    [~, ends] = findpeaks(V(:,2), ...
        "MinPeakHeight", min_ap_threshold, ...
        "MinPeakProminence", 10);
    
    % For each start, find the first end that has a later value
    cleanEnds = zeros(size(starts));
    endIdx = 1;
    for ii = 1:numel(starts)
        while ends(endIdx) < starts(ii)
            endIdx = endIdx + 1;
        end
        cleanEnds(ii) = ends(endIdx);
    end
    
    % Make sure we filled the entire vector
    assert(cleanEnds(end) ~= 0)
    
    dx = xC(end) - xC(1);
    dt = t(cleanEnds) - t(starts);
    cvs = 10 * (dx ./ dt);
end