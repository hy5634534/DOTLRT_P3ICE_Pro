function report=run_seg4_optical_audit(folder)
% Full native fixed-ID optics only. No main entry, RT, or habit reselection.
assert(strcmp(getenv('P3_SEG4_OPTICAL_APPROVED'),'1'),'P3:OpticalAuditApproval','Explicit optical audit approval required');
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(pdir,'functions'),fullfile(pdir,'mex'));
assert(isempty(gcp('nocreate')));maxNumCompThreads(1);
build=jsondecode(fileread(fullfile(pdir,'logs','seg4_optical_native_build_20261114.json')));
assert(build.compiled && strcmp(build.project,pdir));
assert(strcmp(sha256(fullfile(pdir,'mex',[build.name '.' mexext])),build.mex_sha256));
assert(~isfolder(folder));mkdir(folder);
Q=load(fullfile(pdir,'results','seg2_optical_contributions_20261114_v1','diagnostic_inputs.mat'));
F=load(fullfile(pdir,'tests','tp2f43f613_f495_49ac_a3f4_570274c20fc9','diagnostic.mat'),'F');
T=readtable(fullfile(pdir,'results','seg2_fixed_habit_optics_20261114_v1','layers.csv'));
B=readtable(fullfile(pdir,'results','fixed_habit_mass_extremes_20261114_v1','layers.csv'));
B=B(B.segment==4,:);assert(height(B)==115 && height(T)==1680);
fn=str2func(build.name);
val=struct('seg2_rows',height(T),'max_optical_relative_error',0,'max_g_abs_error',0, ...
    'max_seg2_r_abs_error',0,'seg4_layers',115,'max_seg4_r_abs_error',0);
% Interface and state checks use the same validated physical input.
C=F.F.groups{9}.C;A=Q.group1;i=find(A.fov==260 & A.line==34);lev=24;
pin=reshape(A.pin(i,lev,:),1,5);temp=A.atm(i,lev,3);sid=A.ids(lev,i);
D=native(fn,89,temp,pin,C.frequency_lut{1},A.sel_map,sid,C.mie_cache_root);
bad=false;
try
    unused=fn(89,temp,pin,C.frequency_lut{1},A.sel_map,35); %#ok<NASGU>
catch e
    bad=contains(e.message,'P3OPT: seg4 ID outside');
end
assert(bad,'P3:OpticalIDGuard','Illegal ID35 was not rejected');
Zpin=pin;Zpin(3)=0;
Z=native(fn,89,temp,Zpin,C.frequency_lut{1},A.sel_map,sid,C.mie_cache_root);
assert(all(Z(:,[2:4 6:14])==0,'all') && all(Z(:,5)==1));
D34=native(fn,89,temp,pin,C.frequency_lut{1},A.sel_map,34,C.mie_cache_root);
assert(D34(4,1)==34);
catalog=jsondecode(fileread(fullfile(pdir,'data','habit_lut_arts34_v1.mat.json')));
ice_sphere=find(catalog.arts_ids==24);assert(isscalar(ice_sphere) && catalog.nbin(ice_sphere)==200);
Dsphere=native(fn,89,temp,pin,C.frequency_lut{1},A.sel_map,ice_sphere,C.mie_cache_root);
assert(Dsphere(4,1)==ice_sphere);
D0=native(fn,89,temp,pin,C.frequency_lut{1},A.sel_map,0,C.mie_cache_root);
assert(D0(4,1)==s3id(pin,A.sel_map));
again=native(fn,89,temp,pin,C.frequency_lut{1},A.sel_map,sid,C.mie_cache_root);
assert(isequal(D,again),'P3:OpticalState','A-B-A optical state changed');
val.invalid_ID35_rejected=true;val.ID0_and_ID34=true;val.ice_sphere_200_bins=true;
val.zero_ice_reset=true;val.ABA_bitwise=true;
fprintf('OPTICAL_INTERFACE_PASS ID0_ID34_ID35=1 sphere200=1 zero_reset=1 ABA_bitwise=1 RT=0\n');
% Group by physical frequency so the native four-slot cache is reused.
T=sortrows(T,{'rt_frequency_GHz','group','fov','line','level','habit_id','channel','sideband'});
cache=containers.Map('KeyType','char','ValueType','any');
for row=1:height(T)
    C=F.F.groups{T.channel(row)}.C;
    [A,~,pin,temp,sid]=inputrow(Q,T.group(row),T.fov(row),T.line(row),T.level(row));
    h=T.habit_id(row);fr=C.frs(T.sideband(row));
    key=sprintf('%d_%d_%d_%d_%s_%d',T.group(row),T.fov(row),T.line(row),T.level(row),num2hex(fr),h);
    if isKey(cache,key),out=cache(key);
    else
        sel=A.sel_map;sel(1,[4 5 8])=h;
        out=native(fn,fr,temp,pin,C.frequency_lut{T.sideband(row)},sel,sid,C.mie_cache_root);
        cache(key)=out;
    end
    assert(out(2,1)==h);
    actual=[out(2,9) out(2,10) out(2,10)*(1-out(2,11))];
    expected=[T.absorption_after_r_m1(row) T.scattering_after_r_m1(row) T.transport_scattering_after_r_m1(row)];
    assert(all(expected>0));
    val.max_optical_relative_error=max(val.max_optical_relative_error,max(abs(actual./expected-1)));
    val.max_g_abs_error=max(val.max_g_abs_error,abs(out(2,11)-T.g(row)));
    val.max_seg2_r_abs_error=max(val.max_seg2_r_abs_error,abs(out(2,5)-T.r(row)));
    assert(val.max_optical_relative_error<=1e-12 && val.max_g_abs_error<=1e-12 && val.max_seg2_r_abs_error<=1e-12, ...
        'P3:OpticalSeg2Replay','Independent known seg2 optics mismatch');
    if mod(row,200)==0 || row==height(T)
        fprintf('OPTICAL_SEG2_REPLAY rows=%d/%d relative_error=%.12g\n',row,height(T),val.max_optical_relative_error);
    end
end
clear cache;
% All 115 r checks pass before any seg4 contribution report is assembled.
for row=1:height(B)
    [A,~,pin,temp,sid]=inputrow(Q,B.group(row),B.fov(row),B.line(row),B.level(row));
    ch=9;if B.group(row)==2,ch=23;end
    C=F.F.groups{ch}.C;
    out=native(fn,C.frs(1),temp,pin,C.frequency_lut{1},A.sel_map,sid,C.mie_cache_root);
    assert(out(4,1)==B.habit_id(row));
    val.max_seg4_r_abs_error=max(val.max_seg4_r_abs_error,abs(out(4,5)-B.r_8um(row)));
    assert(val.max_seg4_r_abs_error<=1e-12,'P3:OpticalSeg4Replay','Known seg4 r mismatch');
end
fprintf('OPTICAL_VALIDATION_PASS seg2_relative=%.12g seg4_r_abs=%.12g RT=0\n', ...
    val.max_optical_relative_error,val.max_seg4_r_abs_error);
writejson(fullfile(folder,'validation.json'),val);
plan=jsondecode(fileread(fullfile(pdir,'logs','seg4_fixed_id_optical_audit_proposal_20261114.json')));
records=cell(2000,1);segments=zeros(4,14,2000);count=0;
% Frequency-major order preserves the exact source frequency while sharing H/V.
P=plan.frequency_plan;[~,order]=sort([P.rt_frequency_GHz]);P=P(order);
cache=containers.Map('KeyType','char','ValueType','any');
for k=1:numel(P)
    ctx=P(k);C=F.F.groups{ctx.channel}.C;fr=C.frs(ctx.sideband);
    assert(fr==ctx.rt_frequency_GHz);
    indices=find(B.group==ctx.group);
    for idx=1:numel(indices)
        row=indices(idx);
        [A,i,pin,temp,sid]=inputrow(Q,B.group(row),B.fov(row),B.line(row),B.level(row));
        lev=B.level(row);z=reshape(A.atm(i,:,1),60,1);dz=diff([z;2*z(end)-z(end-1)])*1000;
        assert(all(dz>0));
        key=sprintf('%d_%d_%d_%d_%s',B.group(row),B.fov(row),B.line(row),lev,num2hex(fr));
        if isKey(cache,key),out=cache(key);
        else
            out=native(fn,fr,temp,pin,C.frequency_lut{ctx.sideband},A.sel_map,sid,C.mie_cache_root);cache(key)=out;
        end
        assert(abs(out(4,5)-B.r_8um(row))<=1e-12 && out(4,1)==B.habit_id(row));
        count=count+1;segments(:,:,count)=out;
        mass_error=0;if out(4,3)>0,mass_error=abs(out(4,4)*out(4,5)/out(4,3)-1);end
        assert(mass_error<=1e-12);
        fb=0;if out(4,3)>0,fb=out(4,12)/out(4,3);end
        records{count}=struct('group',ctx.group,'channel',ctx.channel,'sideband',ctx.sideband, ...
            'rt_frequency_GHz',fr,'ARTS_frequency_GHz',ctx.ARTS_frequency_GHz, ...
            'sideband_weight',ctx.sideband_weight,'fov',B.fov(row),'line',B.line(row),'level',lev, ...
            'saved_seg4_id',sid,'habit_id',out(4,1),'temperature_K',temp,'pressure_hPa',A.atm(i,lev,2), ...
            'Frime',pin(4),'rho_rime_kgm3',pin(5),'layer_thickness_m',dz(lev), ...
            'r',out(4,5),'P3_mass_kgm3',out(4,3),'fallback_mass_fraction',fb, ...
            'absorption_before_r_m1',out(4,6),'scattering_before_r_m1',out(4,7), ...
            'absorption_after_r_m1',out(4,9),'scattering_after_r_m1',out(4,10),'g',out(4,11), ...
            'transport_after_r_m1',out(4,10)*(1-out(4,11)), ...
            'tau_absorption',out(4,9)*dz(lev),'tau_scattering',out(4,10)*dz(lev), ...
            'tau_transport',out(4,10)*(1-out(4,11))*dz(lev), ...
            'tau_all_ice_absorption',sum(out(:,9))*dz(lev), ...
            'tau_all_ice_transport',sum(out(:,10).*(1-out(:,11)))*dz(lev), ...
            'temperature_clamped',out(4,13),'mass_closure_relative_error',mass_error);
    end
    fprintf('OPTICAL_SEG4_PROGRESS channel=%d sideband=%d records=%d RT=0\n',ctx.channel,ctx.sideband,count);
end
segments=segments(:,:,1:count);R=struct2table(vertcat(records{1:count}));writetable(R,fullfile(folder,'layers.csv'));
report=struct('status','fixed_G16_optics_complete','rt_calls',0,'default_changed',false, ...
    'seg4_layers',115,'frequency_resolved_rows',count,'validation',val,'mex_sha256',build.mex_sha256, ...
    'native_softsphere_fallback_retained',true,'frequency_plan',plan.frequency_plan, ...
    'max_mass_closure_relative_error',max(R.mass_closure_relative_error), ...
    'max_fallback_mass_fraction',max(R.fallback_mass_fraction), ...
    'limits','Fixed sample and native optical audit only; no liquid/gas optics, RT, brightness or h; sideband optical means are diagnostics');
save(fullfile(folder,'diagnostic.mat'),'segments','R','report','-v7.3');
writejson(fullfile(folder,'summary.json'),report);
fprintf('OPTICAL_AUDIT_PASS layers=115 rows=%d seg2_relative=%.12g seg4_r=%.12g RT=0\n',count,val.max_optical_relative_error,val.max_seg4_r_abs_error);
end

function [A,i,pin,temp,sid]=inputrow(Q,group,fv,li,level)
A=Q.(sprintf('group%d',group));i=find(A.fov==fv & A.line==li);assert(isscalar(i));
pin=reshape(A.pin(i,level,:),1,5);temp=A.atm(i,level,3);sid=A.ids(level,i);
end

function out=native(fn,fr,temp,pin,L,sel,sid,root)
assert(isfile(fullfile(root,['softmie_v1_' upper(num2hex(fr)) '.bin'])),'P3:OpticalCacheMissing','Shared source table missing');
setenv('P3_SOFTMIE_CACHE_DIR',root);
out=fn(fr,temp,pin,L,sel,double(sid));assert(isequal(size(out),[4 14]) && all(isfinite(out),'all'));
end

function h=s3id(p,M)
fr=p(4);rho=p(5);
if fr<M(2,9)||fr>M(2,10),h=M(2,8);
elseif fr<M(2,3),h=M(2,4);
elseif fr<M(2,5),h=M(2,6);
elseif rho>=M(2,11),h=M(2,7);
else,h=M(2,6);
end
end

function writejson(file,x)
assert(~isfile(file));fid=fopen(file,'w');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));fprintf(fid,'%s',jsonencode(x));
end

function h=sha256(file)
fid=fopen(file,'r');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));md=java.security.MessageDigest.getInstance('SHA-256');
while true,b=fread(fid,8*1024*1024,'*uint8');if isempty(b),break;end;md.update(typecast(b,'int8'));end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2)',1,[]));
end
