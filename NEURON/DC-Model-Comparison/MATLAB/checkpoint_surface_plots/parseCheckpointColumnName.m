function info = parseCheckpointColumnName(colName)
% parseCheckpointColumnName
%
% Parses checkpoint snapshot column names of the form:
%   fiberName_comp123_variableName
%
% Example:
%   bellinger_aFiber_comp110_Vm_mV
%
% Returns struct:
%   info.isValid
%   info.fiber
%   info.compartment
%   info.variable

colName = char(colName);

info = struct();
info.isValid = false;
info.fiber = "";
info.compartment = NaN;
info.variable = "";

tok = regexp(colName, "^(?<fiber>.+)_comp(?<compartment>\d+)_(?<variable>.+)$", "names", "once");

if isempty(tok)
    return;
end

info.isValid = true;
info.fiber = string(tok.fiber);
info.compartment = str2double(tok.compartment);
info.variable = string(tok.variable);

end
