function policy=p3_speed123_policy()
% User approved steps 1/2/3 and max 0.2 K on 2026-10-17.
% Keep original limits except for the two explicitly discussed frequencies.
policy=struct('version','speed123_v1','frequencies',[176.31 190.31], ...
    'maxTB',0.2,'medTB',0.012,'optical_dd_um',4, ...
    'approval','user: complete steps 1,2,3; maximum tolerance 0.2 K');
end
