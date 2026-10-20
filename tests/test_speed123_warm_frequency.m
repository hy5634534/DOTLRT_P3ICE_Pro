function report=test_speed123_warm_frequency(freq)
% Warm one remaining frequency and compare H/V to immutable prior regression.
pdir=fileparts(fileparts(mfilename('fullpath')));
addpath(pdir,fullfile(pdir,'tests'),fullfile(pdir,'functions'),fullfile(pdir,'functions','vendor'),fullfile(pdir,'mex'));
maxNumCompThreads(1);F=all_frequency_fixture();name='mex_matlab_mrt_P3ICE_MPH_FAST_CACHE_V1';
md5=p3_file_md5(fullfile(pdir,'mex',[name '.mexa64']));
root=fullfile(pdir,'scratch','softmie_tables_v1',md5);if ~isfolder(root),mkdir(root);end
setenv('P3_SOFTMIE_CACHE_DIR',root);
work=tempname(fullfile(pdir,'scratch'));mkdir(work);cwd=pwd;guard=onCleanup(@()cd(cwd));cd(work);
if any(abs(freq-[164.75 166.25])<1e-9),lut=F.L4.habit_lut;gc=F.L4.gcorr_lut;
else,[lut,gc]=p3_lut_at_frequency(F.bank,freq);end
fv=F.columns(1,1);li=F.columns(1,2);ap=F.ap;sf=zeros(9,3);
for a=1:9
    ang=(a-1)*10;[~,r]=calcemis(freq,ang,0,1,[ap{14}(fv,li) F.f5],[ap{12}(fv,li) ap{13}(fv,li)],ap{19}(fv,li));
    sf(a,:)=[ang r(1) r(2)];
end
fn=str2func(name);out=cell(1,8);t=tic;
[out{:}]=fn(407,F.observation.obs.Zen(fv,li),1,[freq 0 0 200 .05],8,9,sf,60,F.atmosphere{1}, ...
    0,1,F.p3in{1},0,lut,gc,[0 0 0 0],F.sel,F.ids{1});seconds=toc(t);
q=jsondecode(fileread(fullfile(pdir,'results','all_high_frequency_regression_v1.mat.json')));
f=q.frequencies(abs([q.frequencies.freq]-freq)<1e-9);old=f.records(1);
assert(isequal(old.column(:)',[fv li])&&strcmp(old.mode,'S1'));
assert(isequal(out{1}(:),old.fast_HV(:)),'P3:WarmFrequencyMismatch','Cached native differs at freq=%g',freq);
report=struct('passed',true,'freq',freq,'HV_bitwise',true,'max_delta_K',0,'cold_seconds',seconds);
fprintf('SPEED123_WARM_FREQUENCY_PASS freq=%g max_delta_K=0 seconds=%.3f\n',freq,seconds);
end
