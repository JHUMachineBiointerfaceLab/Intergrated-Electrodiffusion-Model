function writeSurfaceMatrixCsv(S, outPath)
% writeSurfaceMatrixCsv
%
% Writes assembled time x compartment surface matrix to CSV.
%
% First column:
%   t_ms
%
% Other columns:
%   comp_<number>

outPath = string(outPath);

varNames = strings(1, numel(S.compartments) + 1);
varNames(1) = "t_ms";

for k = 1:numel(S.compartments)
    varNames(k+1) = "comp_" + string(S.compartments(k));
end

M = [S.timesMs(:), S.values];

T = array2table(M, "VariableNames", cellstr(varNames));
writetable(T, outPath);

end
