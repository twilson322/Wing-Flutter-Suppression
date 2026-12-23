function testParameterValidation()
%Out-of-range parameters are rejected with an error that names them, and the defaults pass.
parameters = wing.defaultParameters();
wing.validateParameters(parameters);
cases = {{'section', 'elasticAxis', 1.2}, {'flap', 'hinge', -0.5}, ...
    {'actuator', 'maxRate_radps', 0}, {'air', 'density_kgpm3', -1}};
for caseIndex = 1:numel(cases)
    variant = parameters;
    variant.(cases{caseIndex}{1}).(cases{caseIndex}{2}) = cases{caseIndex}{3};
    try
        wing.validateParameters(variant);
        error('test:noError', '%s.%s = %g was accepted', cases{caseIndex}{1}, ...
            cases{caseIndex}{2}, cases{caseIndex}{3});
    catch caught
        assert(strcmp(caught.identifier, 'wing:invalidParameter'), 'unexpected error: %s', ...
            caught.message);
        assert(~isempty(strfind(caught.message, cases{caseIndex}{2})), 'error does not name %s', ...
            cases{caseIndex}{2});
    end
end
end
