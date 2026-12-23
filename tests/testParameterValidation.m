function testParameterValidation()
%Out-of-range parameters are rejected with an error that names them, and the defaults pass.
p = wing.defaultParameters();
wing.validateParameters(p);
cases = {{'section', 'elasticAxis', 1.2}, {'flap', 'hinge', -0.5}, {'actuator', 'maxRate_radps', 0}, {'air', 'density_kgpm3', -1}};
for n = 1:numel(cases)
    q = p;
    q.(cases{n}{1}).(cases{n}{2}) = cases{n}{3};
    try
        wing.validateParameters(q);
        error('test:noError', '%s.%s = %g was accepted', cases{n}{1}, cases{n}{2}, cases{n}{3});
    catch caught
        assert(strcmp(caught.identifier, 'wing:invalidParameter'), 'unexpected error: %s', caught.message);
        assert(~isempty(strfind(caught.message, cases{n}{2})), 'error does not name %s', cases{n}{2});
    end
end
end
