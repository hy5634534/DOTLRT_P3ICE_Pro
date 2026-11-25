function [tasks,audit]=p3_cloud_gamma_attach(tasks,identity,group)
% Reuse only the current geometry in memory; no scene files or WRF rain number.
persistent last_key last_parameters last_audit
key=p3_hash_value({identity,group,cellfun(@(t)[t.fv t.li t.lat t.lon],tasks,'UniformOutput',false)});
if ~isequal(last_key,key)
    L=cell(numel(tasks),1);maximum=0;valid=0;
    for i=1:numel(tasks)
        t=tasks{i};L{i}=zeros(60,4);
        if all(isfinite(t.atm(:)))&&all(isfinite([t.lat t.lon]))&&all(t.atm(2:end,3)>0)
            [L{i},e]=p3_cloud_gamma_parameters(t.atm);maximum=max(maximum,e);valid=valid+1;
        end
    end
    last_key=key;last_parameters=L;
    last_audit=struct('rain_psd','original_exponential','cloud_psd','gamma','mu_cloud',2, ...
        'lambda_cloud_m_inv',213000,'mass_relative_error',maximum,'group',group,'model_valid_columns',valid);
end
audit=last_audit;
for i=1:numel(tasks),tasks{i}.cloud_gamma_parameters=last_parameters{i};end
end
