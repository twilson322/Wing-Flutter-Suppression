function testBenchmarkFlutterSpeed()
%The benchmark airfoil of Lee, Price and Wong flutters within 0.5% of its published speed index
%6.2851 with the same Wagner approximation.
parameters = wing.defaultParameters();
section = wing.model.benchmarkSection(parameters);
section.sweep.speeds_mps = 1:0.05:12;
speed = wing.model.flutterPoint(section);
assert(abs(speed / parameters.benchmark.publishedFlutterSpeed - 1) < 0.005, ...
    'benchmark flutter speed %.4f differs from %.4f', speed, ...
    parameters.benchmark.publishedFlutterSpeed);
end
