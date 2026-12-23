function runStudy(studyName)
%RUNSTUDY Runs one study with the default parameters and saves it to results/.
%   'flutter'  benchmark, open-loop flutter, divergence and flap reversal (under a minute)
%   'control'  the fixed-gain LQR across speed, its margins and the rate-limit study (about 5 minutes);
%              it reads the flutter speed from results/study_flutter.mat
%   'span'        the finite-element wing's flutter point and its convergence (under a minute)
%   'output'      accelerometer feedback across airspeed (about 2 minutes)
%   'gust'        design gusts with and without control (about 2 minutes)
%   'freeplay'    limit cycles from play in the flap drive (about 2 minutes)
%   'monteCarlo'  500 wings that differ from the design (about 5 minutes)
repositoryRoot = fileparts(fileparts(mfilename('fullpath')));
addpath(repositoryRoot);
p = wing.defaultParameters();
wing.validateParameters(p);
switch studyName
    case 'flutter'
        study = wing.analysis.flutterStudy(p);
    case 'control'
        flutter = load(fullfile(repositoryRoot, 'results', 'study_flutter.mat'));
        study = wing.analysis.controlStudy(p, flutter.study.flutterSpeed);
    case 'span'
        study = wing.analysis.spanStudy(p);
    case 'output'
        study = wing.analysis.outputStudy(p);
    case 'gust'
        study = wing.analysis.gustStudy(p);
    case 'freeplay'
        study = wing.analysis.freeplayStudy(p);
    case 'monteCarlo'
        study = wing.analysis.monteCarloStudy(p);
    otherwise
        error('wing:unknownStudy', 'Unknown study ''%s''. Use ''flutter'', ''control'', ''span'', ''output'', ''gust'', ''freeplay'' or ''monteCarlo''.', studyName);
end
save(fullfile(repositoryRoot, 'results', ['study_', studyName, '.mat']), 'study', '-v7');
end
