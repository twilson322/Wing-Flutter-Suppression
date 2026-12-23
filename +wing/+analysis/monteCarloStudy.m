function study = monteCarloStudy(p)
%MONTECARLOSTUDY How far the controller, designed for the nominal wing, moves the flutter speed of wings
%   whose mass, inertia, stiffness and center of mass differ from it.
m = p.monteCarlo;
nominal = wing.span.structure(p);
designs = wing.span.designSchedule(p, nominal);
speeds = 90:2:240;
controllers = arrayfun(@(U) wing.span.scheduledController(designs, U), speeds, 'UniformOutput', false);
randn('state', m.seed); %#ok<RAND>
draws = randn(m.draws, 5);
study.parameters = p;
[study.openSpeed, study.closedSpeed] = deal(zeros(m.draws, 1));
for n = 1:m.draws
    q = p;
    q.section.mass_kgpm = p.section.mass_kgpm * (1 + m.massSd * draws(n, 1));
    q.section.inertiaAboutElasticAxis_kgm = p.section.inertiaAboutElasticAxis_kgm * (1 + m.inertiaSd * draws(n, 2));
    q.span.bendingStiffness_Nm2 = p.span.bendingStiffness_Nm2 * (1 + m.bendingSd * draws(n, 3));
    q.span.torsionStiffness_Nm2 = p.span.torsionStiffness_Nm2 * (1 + m.torsionSd * draws(n, 4));
    q.section.cgOffset = p.section.cgOffset + m.cgSd * draws(n, 5);
    s = wing.span.structure(q);
    study.openSpeed(n) = nan;
    study.closedSpeed(n) = speeds(end);
    for k = 1:numel(speeds)
        plant = wing.span.wingModel(speeds(k), q, s);
        wingStates = 1:plant.index.flap - 1;
        if isnan(study.openSpeed(n)) && max(real(eig(plant.A(wingStates, wingStates)))) >= 0
            study.openSpeed(n) = speeds(k);
        end
        [~, stable] = wing.span.closedLoop(plant, controllers{k}, p);
        if ~stable
            study.closedSpeed(n) = speeds(k);
            break
        end
    end
end
study.draws = draws;
study.speedStep = speeds(2) - speeds(1);
end
