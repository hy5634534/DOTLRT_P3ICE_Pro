function report=test_seg4_fixed_alternatives_optics(folder)
% Three explicitly approved fixed-layer alternatives; optical diagnostics only.
assert(strcmp(getenv('P3_SEG4_ALTERNATIVE_OPTICS_APPROVED'),'1'), ...
    'P3:OpticalApproval','Fixed-layer alternative optical approval required');
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'mex'));
assert(isempty(gcp('nocreate')));maxNumCompThreads(1);
assert(~isfolder(folder));
build=jsondecode(fileread(fullfile(pdir,'logs','seg4_optical_native_build_20261114.json')));
assert(build.compiled && strcmp(build.project,pdir));
assert(strcmp(sha256(fullfile(pdir,'mex',[build.name '.' mexext])),build.mex_sha256));
production=fullfile(pdir,'mex','mex_matlab_mrt_P3ICE_TBONLY_DD8_H34_LIQPSD_V1.mexa64');
assert(strcmp(sha256(production),build.production_mex_sha256));
fn=str2func(build.name);
Q=load(fullfile(pdir,'results','seg2_optical_contributions_20261114_v1','diagnostic_inputs.mat'));
F=load(fullfile(pdir,'tests','tp2f43f613_f495_49ac_a3f4_570274c20fc9','diagnostic.mat'),'F');
source=fullfile(pdir,'results','seg4_fixed_id_optical_20261114_v3');
T=readtable(fullfile(source,'layers.csv'));
M=readtable(fullfile(source,'G16_mass_curve_comparison.csv'));
plan=jsondecode(fileread(fullfile(pdir,'logs','seg4_fixed_id_optical_audit_proposal_20261114.json')));
P=plan.frequency_plan;[~,order]=sort([P.rt_frequency_GHz]);P=P(order);
cases=[1 20 8 9;1 21 8 9;2 17 2 26];
records=cell(20,1);snapshots=cell(20,1);count=0;
max_replay=0;max_r_replay=0;max_closure=0;
cache=containers.Map('KeyType','char','ValueType','any');
oldroot=getenv('P3_SOFTMIE_CACHE_DIR');cleanup=onCleanup(@()setenv('P3_SOFTMIE_CACHE_DIR',oldroot));
for k=1:numel(P)
    ctx=P(k);C=F.F.groups{ctx.channel}.C;fr=C.frs(ctx.sideband);
    assert(fr==ctx.rt_frequency_GHz);
    A=Q.(sprintf('group%d',ctx.group));pixel=find(A.fov==268 & A.line==34);assert(isscalar(pixel));
    setenv('P3_SOFTMIE_CACHE_DIR',C.mie_cache_root);
    assert(isfile(fullfile(C.mie_cache_root,['softmie_v1_' upper(num2hex(fr)) '.bin'])));
    for j=1:size(cases,1)
        if cases(j,1)~=ctx.group,continue;end
        lev=cases(j,2);oldid=cases(j,3);newid=cases(j,4);
        savedid=double(A.ids(lev,pixel));assert(savedid==0 || savedid==oldid);
        pin=reshape(A.pin(pixel,lev,:),1,5);pin0=pin;temp=A.atm(pixel,lev,3);
        key=sprintf('%d_%d_%s',ctx.group,lev,num2hex(fr));
        if isKey(cache,key)
            pair=cache(key);before=pair{1};after=pair{2};
        else
            before=fn(fr,temp,pin,C.frequency_lut{ctx.sideband},A.sel_map,savedid);
            after=fn(fr,temp,pin,C.frequency_lut{ctx.sideband},A.sel_map,double(newid));
            reset=fn(fr,temp,pin,C.frequency_lut{ctx.sideband},A.sel_map,savedid);
            assert(isequal(before,reset),'P3:OpticalState','A-B-A mismatch');
            assert(isequal(before(1:3,:),after(1:3,:)),'P3:SegmentIsolation','Other segments changed');
            assert(isequal(pin,pin0) && before(4,1)==oldid && after(4,1)==newid);
            assert(all(isfinite(before),'all') && all(isfinite(after),'all'));
            cache(key)={before,after};
        end
        row=find(T.group==ctx.group & T.fov==268 & T.line==34 & T.level==lev ...
            & T.channel==ctx.channel & T.sideband==ctx.sideband);assert(isscalar(row));
        actual=[before(4,9) before(4,10) before(4,10)*(1-before(4,11))];
        expected=[T.absorption_after_r_m1(row) T.scattering_after_r_m1(row) T.transport_after_r_m1(row)];
        max_replay=max(max_replay,max(abs(actual./expected-1)));
        assert(max_replay<=1e-12 && abs(before(4,11)-T.g(row))<=1e-12);
        for h=1:2
            out=before;if h==2,out=after;end
            mr=find(M.group==ctx.group & M.fov==268 & M.line==34 & M.level==lev & M.candidate_id==out(4,1));
            assert(isscalar(mr));max_r_replay=max(max_r_replay,abs(out(4,5)-M.r(mr)));
            assert(max_r_replay<=1e-12);
            closure=abs(out(4,4)*out(4,5)/out(4,3)-1);max_closure=max(max_closure,closure);
            assert(closure<=1e-12);
        end
        count=count+1;snapshots{count}=struct('before',before,'after',after);
        oldtransport=before(4,10)*(1-before(4,11));newtransport=after(4,10)*(1-after(4,11));
        records{count}=struct('group',ctx.group,'fov',268,'line',34,'level',lev, ...
            'channel',ctx.channel,'sideband',ctx.sideband,'sideband_weight',ctx.sideband_weight, ...
            'rt_frequency_GHz',fr,'ARTS_frequency_GHz',ctx.ARTS_frequency_GHz, ...
            'old_id',oldid,'new_id',newid,'saved_id',savedid,'old_r',before(4,5),'new_r',after(4,5), ...
            'old_absorption_m1',before(4,9),'new_absorption_m1',after(4,9), ...
            'old_scattering_m1',before(4,10),'new_scattering_m1',after(4,10), ...
            'old_g',before(4,11),'new_g',after(4,11), ...
            'absorption_relative_change',after(4,9)/before(4,9)-1, ...
            'scattering_relative_change',after(4,10)/before(4,10)-1, ...
            'transport_relative_change',newtransport/oldtransport-1, ...
            'old_transport_m1',oldtransport,'new_transport_m1',newtransport, ...
            'old_fallback_mass_fraction',before(4,12)/before(4,3), ...
            'new_fallback_mass_fraction',after(4,12)/after(4,3));
    end
    fprintf('SEG4_ALTERNATIVE_PROGRESS channel=%d sideband=%d rows=%d RT=0\n',ctx.channel,ctx.sideband,count);
end
assert(count==20 && strcmp(sha256(production),build.production_mex_sha256));
report=struct('status','fixed_layer_alternative_optics_complete','rt_calls',0, ...
    'production_changed',false,'habit_selection_changed',false,'fixed_layer_pairs',cases, ...
    'frequency_rows',count,'max_saved_optics_relative_error',max_replay, ...
    'max_candidate_r_abs_error',max_r_replay,'max_mass_closure_relative_error',max_closure, ...
    'ABA_bitwise',true,'other_segments_bitwise',true,'native_softsphere_fallback_retained',true, ...
    'mex_sha256',build.mex_sha256,'rows',vertcat(records{:}),'native_snapshots',{snapshots}, ...
    'limits','Three fixed layers only; no new selection, RT, TB, h or accuracy conclusion. Sideband optics are not channel brightness.');
mkdir(folder);fid=fopen(fullfile(folder,'summary.json'),'w');assert(fid>=0);
closefile=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(report));
fprintf('SEG4_ALTERNATIVE_PASS rows=20 optical_replay=%.12g r_replay=%.12g closure=%.12g ABA_bitwise=1 other_segments_bitwise=1 RT=0\n',max_replay,max_r_replay,max_closure);
end

function h=sha256(file)
fid=fopen(file,'r');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));md=java.security.MessageDigest.getInstance('SHA-256');
while true,b=fread(fid,8*1024*1024,'*uint8');if isempty(b),break;end;md.update(typecast(b,'int8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
