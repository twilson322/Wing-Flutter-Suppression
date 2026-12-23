function study = monteCarloStudy(parameters)
%MONTECARLOSTUDY How far the controller, designed for the nominal wing, moves the flutter speed of
%   wings whose mass, inertia, stiffness and center of mass differ from it.
monteCarlo = parameters.monteCarlo;
nominal = wing.span.structure(parameters);
designs = wing.span.designSchedule(parameters, nominal);
speeds = 90:2:240;
controllers = arrayfun(@(speed) wing.span.scheduledController(designs, speed), speeds, ...
    'UniformOutput', false);
randn('state', monteCarlo.seed); %#ok<RAND>
draws = randn(monteCarlo.draws, 5);
study.parameters = parameters;
[study.openSpeed, study.closedSpeed] = deal(zeros(monteCarlo.draws, 1));
for n = 1:monteCarlo.draws
    variant = parameters;
    variant.section.mass_kgpm = parameters.section.mass_kgpm * ...
        (1 + monteCarlo.massSd * draws(n, 1));
    variant.section.inertiaAboutElasticAxis_kgm = ...
        parameters.section.inertiaAboutElasticAxis_kgm * (1 + monteCarlo.inertiaSd * draws(n, 2));
    variant.span.bendingStiffness_Nm2 = parameters.span.bendingStiffness_Nm2 * ...
        (1 + monteCarlo.bendingSd * draws(n, 3));
    variant.span.torsionStiffness_Nm2 = parameters.span.torsionStiffness_Nm2 * ...
        (1 + monteCarlo.torsionSd * draws(n, 4));
    variant.section.cgOffset = parameters.section.cgOffset + monteCarlo.cgSd * draws(n, 5);
    span = wing.span.structure(variant);
    study.openSpeed(n) = nan;
    study.closedSpeed(n) = speeds(end);
    for speedIndex = 1:numel(speeds)
        plant = wing.span.wingModel(speeds(speedIndex), variant, span);
        wingStates = 1:plant.index.flap - 1;
        if isnan(study.openSpeed(n)) && max(real(eig(plant.A(wingStates, wingStates)))) >= 0
            study.openSpeed(n) = speeds(speedIndex);
        end
        [~, stable] = wing.span.closedLoop(plant, controllers{speedIndex}, parameters);
        if ~stable
            study.closedSpeed(n) = speeds(speedIndex);
            break
        end
    end
end
study.draws = draws;
study.speedStep = speeds(2) - speeds(1);
end
