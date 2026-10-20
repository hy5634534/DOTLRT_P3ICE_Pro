function test_pixel_interpolation()
% Execute the production local helper, compare with the former scalar fallback.
pdir=fileparts(fileparts(mfilename('fullpath')));
s=fileread(fullfile(pdir,'functions','p3_wrf_to_pixels.m'));
first=strfind(s,'function [out,fo]=p3i2(');assert(isscalar(first));
body=strrep(s(first:end),'function [out,fo]=p3i2(','function [out,fo]=pixel_helper_under_test(');
folder=tempname;mkdir(folder);addpath(folder);guard=onCleanup(@()clean(folder));
fid=fopen(fullfile(folder,'pixel_helper_under_test.m'),'w');fprintf(fid,'%s',body);fclose(fid);
[x,y]=meshgrid(1:6,1:5);f=x+2*y;
qx=[0;1;2.2;3.3;6;8;3.1];qy=[2;1;2.1;3.7;5;4;2.3];
for with_nan=[false true]
    if with_nan,f(3,3)=NaN;end
    expected=interp2(x,y,f,qx,qy,'linear');outside=isnan(expected);
    for i=find(outside)'
        expected(i)=interp2(x,y,f,qx(i),qy(i),'nearest');
    end
    [got,flags]=pixel_helper_under_test(f,x,y,qx,qy);
    assert(isequaln(got,expected)&&isequal(flags,outside));
end
fprintf('PIXEL_INTERPOLATION_PASS: vector fallback equals legacy scalar evaluation; exterior/NaN flags retained\n');
end
function clean(folder)
rmpath(folder);rmdir(folder,'s');
end
