function policy=p3_selection_policy(profile)
% Explicit opt-in trial; original validated grid and global tolerances stay intact.
if nargin<1,profile='validated';end
assert(ischar(profile)&&isrow(profile),'P3:SelectionProfile','Use validated or fast8');
policy=struct('version',1,'profile',profile,'selection_dd_um',2, ...
    'refinement_dd_um',.5,'trial',false,'sample_max_delta_TB_K',[], ...
    'refinement_trigger','frozen_v2','fallback','frozen_v2');
switch profile
    case 'validated'
    case 'fast8'
        policy.selection_dd_um=8;policy.refinement_dd_um=2;
        policy.trial=true;policy.sample_max_delta_TB_K=1;
    otherwise
        error('P3:SelectionProfile','Unknown selection profile %s',profile);
end
end
