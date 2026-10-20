function test_rt_batch_assembly()
% Execute the production assembly block with a deterministic RT substitute.
% Exercises its actual serial/parfor slicing without expensive radiation calls.
pdir=fileparts(fileparts(mfilename('fullpath')));
s=fileread(p3_test_scene('archive_file','DOTLRT_FY3G_MWRI_Main_Ver8_batch_MPH.m'));
beg=strfind(s,'            batchRows=cell(numel(idx),1);');
fin=strfind(s,'            for k=1:numel(idx), doneMap(');
assert(isscalar(beg)&&isscalar(fin));
code=strrep(s(beg:fin-1),'mph_rt_px(','stub_rt(');
code=strrep(code,'parfor k=1:numel(idx)','parfor (k=1:numel(idx),0)');
for flag_parallel=[false true]
    for np=[7 49200]
        taskIn=num2cell((1:np)');
        P3=struct('p3inA',zeros(np,1),'seg4ids',zeros(1,np));
        tline=[]; twrf=[]; CHUNK=min(2000,max(3,floor(np/2)));
        for channel=[9 23]
            rtC=struct('ch',channel); rows=cell(0,24); r=99; %#ok<NASGU>
            for batch=1:ceil(np/CHUNK)
                idx=(batch-1)*CHUNK+1:min(batch*CHUNK,np);
                eval(code);
            end
            assert(isequal(size(rows),[np 24]));
            assert(isequal(cell2mat(rows(:,1)),(1:np)'));
            assert(all(cell2mat(rows(:,2))==channel));
        end
    end
end
fprintf('RT_BATCH_ASSEMBLY_PASS: serial/parfor(0), 49200/2000, short final batch, channel switch\n');
end

function row=stub_rt(i,~,~,rtC,~,~)
row=repmat({0},1,24);row{1}=i;row{2}=rtC.ch;
end
