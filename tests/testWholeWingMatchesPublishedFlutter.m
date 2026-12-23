function testWholeWingMatchesPublishedFlutter()
%TESTWHOLEWINGMATCHESPUBLISHEDFLUTTER The undamped finite-element wing flutters within 1% of the
%   published Goland wing speed and 3% of its frequency, and halving the element size moves the speed by
%   less than 0.1%.
p = wing.defaultParameters();
p.span.dampingRatio = 0;
[speed, frequency] = flutter(p);
assert(abs(speed / p.span.publishedFlutterSpeed_mps - 1) < 0.01, 'flutter at %.1f m/s', speed);
assert(abs(frequency / p.span.publishedFlutterFrequency_radps - 1) < 0.03, 'flutter at %.1f rad/s', frequency);
p.span.elements = 2 * p.span.elements;
finer = flutter(p);
assert(abs(finer / speed - 1) < 1e-3, 'the finer mesh gives %.2f m/s', finer);
end

function [speed, frequency] = flutter(p)
s = wing.span.structure(p);
[speed, frequency] = wing.model.flutterPoint(p, @(U) wingOnly(wing.span.wingModel(U, p, s)));
end

function model = wingOnly(full)
kept = 1:full.index.flap - 1;
model.A = full.A(kept, kept);
end
