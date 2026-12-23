function testWholeWingMatchesPublishedFlutter()
%TESTWHOLEWINGMATCHESPUBLISHEDFLUTTER The undamped finite-element wing flutters within 1% of the
%   published Goland wing speed and 3% of its frequency, and halving the element size moves the
%   speed by less than 0.1%.
parameters = wing.defaultParameters();
parameters.span.dampingRatio = 0;
[speed, frequency] = flutter(parameters);
assert(abs(speed / parameters.span.publishedFlutterSpeed_mps - 1) < 0.01, 'flutter at %.1f m/s', ...
    speed);
assert(abs(frequency / parameters.span.publishedFlutterFrequency_radps - 1) < 0.03, ...
    'flutter at %.1f rad/s', frequency);
parameters.span.elements = 2 * parameters.span.elements;
finer = flutter(parameters);
assert(abs(finer / speed - 1) < 1e-3, 'the finer mesh gives %.2f m/s', finer);
end

function [speed, frequency] = flutter(parameters)
span = wing.span.structure(parameters);
[speed, frequency] = wing.model.flutterPoint(parameters, ...
    @(airspeed) wingOnly(wing.span.wingModel(airspeed, parameters, span)));
end

function model = wingOnly(full)
kept = 1:full.index.flap - 1;
model.A = full.A(kept, kept);
end
