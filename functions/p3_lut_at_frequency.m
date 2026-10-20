function [lut,gcorr]=p3_lut_at_frequency(bank,freq)
% Give each legacy frequency slot the SAME actual-frequency optics. This
% bypasses its fixed nearest-node selector without changing the frozen MEX.
ix=find(abs(bank.freqs5/1e9-freq)<1e-9);
assert(isscalar(ix),'P3:MissingFrequencyOptics','No explicit optics at %.12g GHz',freq);
nb=size(bank.habit_lut,1);nh=size(bank.habit_lut,3);
lut=zeros(nb,47,nh);gcorr=zeros(nb,15,nh);lut(:,1:2,:)=bank.habit_lut(:,1:2,:);
optics=bank.habit_lut(:,2+(ix-1)*9+(1:9),:);
correction=bank.gcorr_lut(:,(ix-1)*3+(1:3),:);
for f=1:5
    lut(:,2+(f-1)*9+(1:9),:)=optics;
    gcorr(:,(f-1)*3+(1:3),:)=correction;
end
end
