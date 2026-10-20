function config=p3_resource_policy(config)
% Resource-only policy, outside the frozen physics/cache source inventory.
% Worker count follows the caller config (main-program top num_workers);
% fallback 12 only when the caller omits it; requests up to 32 are allowed.
recommended=12;limit=32;
if ~isfield(config,'num_workers'),config.num_workers=recommended;end
validateattributes(config.num_workers,{'numeric'},{'scalar','integer','positive'});
if config.num_workers>limit
    fprintf('[resource policy] requested %d workers; limited to %d\n',config.num_workers,limit);
    config.num_workers=limit;
end
% Session-local settings: do not change other MATLAB sessions/preferences.
% Refinement runs on the client for hours; an idle pool must retain its
% initialized worker directories instead of silently restarting mid-run.
s=settings;
s.parallel.client.pool.PreferredNumWorkers.TemporaryValue=config.num_workers;
s.parallel.client.pool.IdleTimeout.TemporaryValue=1440;
end
