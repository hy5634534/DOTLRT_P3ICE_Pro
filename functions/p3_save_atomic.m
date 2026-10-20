function p3_save_atomic(filename,contents)
% Publish complete MAT only. Callers must version immutable artifacts.
folder=fileparts(filename);if ~isfolder(folder),mkdir(folder);end
tmp=[tempname(folder) '.mat'];
guard=onCleanup(@()remove_tmp(tmp));
save(tmp,'-struct','contents','-v7.3');
[ok,msg]=movefile(tmp,filename);assert(ok,'P3:SaveFailed','%s',msg);
end
function remove_tmp(f)
if isfile(f),delete(f);end
end
