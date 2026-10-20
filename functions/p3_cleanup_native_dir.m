function p3_cleanup_native_dir(native_root)
% native_root is created with tempname('/dev/shm') by this run, never a user path.
if strcmp(fileparts(native_root),'/dev/shm')&&isfolder(native_root)
    rmdir(native_root,'s');
end
end
