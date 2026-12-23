function designs = designSchedule(p, s)
%DESIGNSCHEDULE One output-feedback design per speed in p.output.designSpeeds_mps.
for k = numel(p.output.designSpeeds_mps):-1:1
    designs(k) = wing.span.outputDesign(p.output.designSpeeds_mps(k), p, s);
end
end
