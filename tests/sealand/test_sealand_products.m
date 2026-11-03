function report=test_sealand_products()
pdir=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'functions','sealand'));
folder=fullfile(pdir,'logs','sealand_20261103');
o=jsondecode(fileread(fullfile(folder,'ocean_regression.json')));
l=jsondecode(fileread(fullfile(folder,'land_regression.json')));
old=load(o.reference_file,'freeze');new=load(o.sealand_file,'freeze');
a=old.freeze.choice_groups;b=new.freeze.choice_groups;assert(numel(a)==numel(b));
for k=1:numel(a)
    for name={'group','path','fov','line','seg4ids','valid'}
        assert(isequaln(a(k).(name{1}),b(k).(name{1})),'Final ocean habit groups differ');
    end
end
files=[{o.sealand_file},{l.cases.file}];
for k=1:numel(files)
    P=load(files{k});
    assert(p3_tb_product('reuse',files{k},P.meta_out.run_identity),'Product reload rejected');
    assert(~isequaln(P.Lat_MWRI_imag,P.Lat_MWRI_sound),'S1/S2 geometry was aliased');
    for g=1:2
        B=P.surface_states{g};assert(isequal(size(B.emissivity_v),size(B.emissivity_h)));
        land=find(B.Q.type==2&B.Q.valid);
        if ~isempty(land)
            ix=double(B.land_index(land));ev=B.emissivity_v(ix,:,:);eh=B.emissivity_h(ix,:,:);
            assert(all(isfinite([ev(:);eh(:)]))&&all([ev(:);eh(:)]>0&[ev(:);eh(:)]<=1));
        end
    end
end
rejected=false;
try,p3_tb_product('reuse',files{1},'wrong_input_identity');
catch ex,rejected=strcmp(ex.identifier,'P3:ProductIdentity');end
assert(rejected,'Changed input identity accepted');
report=struct('passed',true,'ocean_layer_habits_identical',true,'S1_S2_geometry_distinct',true, ...
    'emissivity_and_payload_reload',true,'stale_identity_rejected',true,'files_checked',numel(files));
fid=fopen(fullfile(folder,'products.json'),'w');fprintf(fid,'%s',jsonencode(report));fclose(fid);
fprintf('SEALAND_PRODUCTS_PASS ocean_habits, geometry, emissivity, reload, stale_identity\n');
end
