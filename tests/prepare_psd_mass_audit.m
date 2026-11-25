function prepare_psd_mass_audit(folder, columns)
% Reconstruct production mass inputs, replay saved IDs, never call RT.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'));
assert(~isfolder(folder));mkdir(folder);maxNumCompThreads(1);
q=load(fullfile(pdir,'tests','tp2f43f613_f495_49ac_a3f4_570274c20fc9','diagnostic.mat'),'F');
file=fullfile(fileparts(pdir),'data','snow_sea','20240113_1844_1150to1250', ...
    'DOTLRT_TB_20240113_1844_1150to1250_MPH_G16_CloudGamma.mat');
v=load(file,'freeze','meta_out','Lat_MWRI_imag','Long_MWRI_imag','Lat_MWRI_sound','Long_MWRI_sound');
D=v.meta_out.source_meta.descriptor;
assert(strcmp(D.identity,q.F.D.identity));
assert(strcmp(v.meta_out.run_config.habit_mapping.selection_family,'G16'));
assert(v.meta_out.nfail==0);
ab=load(fullfile(pdir,'data','p3_psd_branch_audit.mat'),'tab');tab=ab.tab;
groups=v.freeze.choice_groups;
for grp=1:2
    k=find([groups.group]==grp & strcmp({groups.path},'MPH'));
    assert(numel(k)==1);sel=groups(k);
    if grp==1,lat=v.Lat_MWRI_imag;lon=v.Long_MWRI_imag;
    else,lat=v.Lat_MWRI_sound;lon=v.Long_MWRI_sound;end
    assert(isequal(size(lat),[492 100]));
    if nargin>1
        requested=[1 34;260 34;268 34;columns{grp}];
        [found,j]=ismember(requested,[sel.fov(:) sel.line(:)],'rows');
        assert(all(found) && numel(unique(j))==size(requested,1));
        sel.fov=sel.fov(j);sel.line=sel.line(j);
        sel.valid=sel.valid(j);sel.seg4ids=sel.seg4ids(:,j);
        assert(numel(j)==5,'Restricted audit requires exactly five pixels per group');
    end
    ix=sub2ind(size(lat),sel.fov,sel.line);
    fprintf('MASS_AUDIT group=%d interpolate_pixels=%d\n',grp,numel(ix));
    A=p3_scene_wrf_pixels(D,lat(ix),lon(ix));ap=A.ap;
    ai=DOTLRT_atmosphere_inputs(D.scene,D.slc,ap{2},ap{4},ap{5},ap{6},ap{7}, ...
        ap{9},ap{10},ap{22},ap{8},ap{11},ap{1},ap{14},'snow_sea',0);
    np=numel(ix);atm=reshape(ai,np,60,9);pin=zeros(np,60,5);
    for i=1:np
        if ~sel.valid(i),continue;end
        R=P3_PSD_reconstruct(map(ap{7}(i,1,:)),map(ap{9}(i,1,:)), ...
            map(ap{10}(i,1,:)),map(ap{22}(i,1,:)),reshape(atm(i,2:60,3),59,1), ...
            reshape(atm(i,2:60,2),59,1)*100,map(ap{5}(i,1,:)), ...
            zeros(59,1),zeros(59,1),zeros(59,1),zeros(59,1),tab, ...
            struct('check_numeric_integrals',false),NaN(59,1));
        kk=find(R.ok);
        pin(i,kk+1,1)=R.mu(kk);pin(i,kk+1,2)=R.lam(kk);
        pin(i,kk+1,3)=R.n0_mass(kk).*R.rho_dry(kk);
        pin(i,kk+1,4)=R.Frime(kk);pin(i,kk+1,5)=R.rho_rime(kk);
        if mod(i,2000)==0,fprintf('MASS_AUDIT group=%d reconstructed=%d/%d\n',grp,i,np);end
    end
    % Saved three-column fixtures independently gate the full-scene mapping.
    if grp==1,G=q.F.groups{9};else,G=q.F.groups{23};end
    err_atm=0;err_pin=0;
    for i=1:numel(G.tasks)
        t=G.tasks{i};j=find(sel.fov==t.fv & sel.line==t.li);
        assert(numel(j)==1);
        err_atm=max(err_atm,max(abs(reshape(atm(j,:,:),60,9)-t.atm),[],'all'));
        ref=reshape(G.P3.p3inA(i,:,:),60,5);actual=reshape(pin(j,:,:),60,5);
        err_pin=max(err_pin,max(abs(actual-ref)./max(abs(ref),1e-30),[],'all'));
        assert(isequal(sel.seg4ids(:,j),G.P3.seg4ids(:,i)));
    end
    assert(err_atm<=1e-12 && err_pin<=1e-12,'P3:AuditMapping','Frozen input mapping changed');
    ids=sel.seg4ids;valid=sel.valid;fov=sel.fov;line=sel.line;
    C=G.C;lut=C.LUT9;sel_map=C.sel_map;
    proof=struct('source',file,'input_identity',D.identity,'group',grp, ...
        'sample_atm_abs_error',err_atm,'sample_pin_relative_error',err_pin, ...
        'saved_ids_identical',true,'rt_calls',0,'pixels',np);
    save(fullfile(folder,sprintf('group%d.mat',grp)),'atm','pin','ids','valid','fov','line','lut','sel_map','proof','-v7.3');
    fprintf('MASS_AUDIT_EXPORT_PASS group=%d atm_error=%.12g pin_relative_error=%.12g\n',grp,err_atm,err_pin);
    clear A ap ai atm pin;
end
end

function y=map(x)
x=x(:);y=[x(1);.5*(x(1:end-1)+x(2:end))];
end
