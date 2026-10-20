function test_channel_routes()
pdir=fileparts(fileparts(mfilename('fullpath')));addpath(fullfile(pdir,'functions'));
C=p3_channel_routes([9 23 26]);
assert(isequal([C.grp],[1 2 2]));assert(isequal([C.obsidx],[9 13 16]));
assert(isequal(C(1).freqs,89)&&isequal(C(2).freqs,[164.75 166.25]));
assert(isequal(C(3).freqs,[176.31 190.31])&&isequal(C(3).skip_sb,2));
bad={[],NaN,Inf,0,27,-9,9.1,[9 9],1:26,10,24,25};
for ch=setdiff(1:26,[9 23 26]),bad{end+1}=ch;end
for k=1:numel(bad)
    rejected=false;
    try,p3_channel_routes(bad{k});catch,rejected=true;end
    assert(rejected,'Unsupported or malformed request was accepted.');
end
fprintf('CHANNEL_ROUTES_PASS: valid routes/sideband semantics and all unsupported channels rejected\n');
end
