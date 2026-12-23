function designs = designSchedule(parameters, span)
%DESIGNSCHEDULE One output-feedback design per speed in parameters.output.designSpeeds_mps.
for speedIndex = numel(parameters.output.designSpeeds_mps):-1:1
    designs(speedIndex) = wing.span.outputDesign(parameters.output.designSpeeds_mps(speedIndex), ...
        parameters, span);
end
end
