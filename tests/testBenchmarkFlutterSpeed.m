function testBenchmarkFlutterSpeed()
%The benchmark airfoil of Lee, Price and Wong flutters within 0.5% of its published speed index 6.2851
%with the same Wagner approximation.
p = wing.defaultParameters();
q = wing.model.benchmarkSection(p);
q.sweep.speeds_mps = 1:0.05:12;
speed = wing.model.flutterPoint(q);
assert(abs(speed / p.benchmark.publishedFlutterSpeed - 1) < 0.005, 'benchmark flutter speed %.4f differs from %.4f', speed, p.benchmark.publishedFlutterSpeed);
end
