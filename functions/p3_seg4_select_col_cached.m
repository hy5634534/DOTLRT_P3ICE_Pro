function B = p3_seg4_select_col_cached(fv, li, p3in, HL, meta, THR_COV, THR_MPSD, TIE_REL, dd)
% p3_seg4_select_col  单柱逐层 seg4 选择 (v2 算法: 生产等效网格, 冻结阈值/并列)
% 与 p3_seg4_align.m 同源 (dm=(mu+1)/lam; dlo/dhi=dm/50..dm*50 夹 [2e-6,0.08];
%   dd=2e-6 中点档; r_blend; Dveq log10 逐档插值)。0 RT。返回逐层表:
%   level,Frime,rho_rime,mu,lam,n0,dm_m,dhi_m,Dcr_m,choice_habit,choice_r_s4a,
%   choice_cov_s4a,flag_fallback,min_M_rho_psd_s4a,M2_M_rho_psd_s4a,Mall_s4a_kgm3
if nargin<9,dd=2e-6;end
validateattributes(dd,{'numeric'},{'scalar','real','finite','positive'});
rows={};
for lv=1:59
  mu=p3in(lv+1,1); lam=p3in(lv+1,2); n0=p3in(lv+1,3);
  Fr=p3in(lv+1,4); rr=p3in(lv+1,5);
  if ~(mu>=0) || ~(lam>0) || n0<=0, continue; end
  [ch,cr,cc,fl,mn,m2v,dm,dhi,Dcr,m4]=p3_seg4_select_layer_cached(Fr,rr,mu,lam,n0,HL,meta, ...
    THR_COV,THR_MPSD,TIE_REL,dd);
  if isempty(ch), continue; end
  rows(end+1,:)={lv,Fr,rr,mu,lam,n0,dm,dhi,Dcr,ch,cr,cc,fl,mn,m2v,m4}; %#ok<AGROW>
end
if isempty(rows)   % 无有效 seg4 层 (无冰/全层 Frime=0/覆盖外): 返回 0 行表 (不改变任何选择规则)
  B=array2table(zeros(0,16),'VariableNames',{'level','Frime','rho_rime','mu','lam','n0','dm_m','dhi_m', ...
    'Dcr_m','choice_habit','choice_r_s4a','choice_cov_s4a','flag_fallback', ...
    'min_M_rho_psd_s4a','M2_M_rho_psd_s4a','Mall_s4a_kgm3'});
  return;
end
B=cell2table(rows,'VariableNames',{'level','Frime','rho_rime','mu','lam','n0','dm_m','dhi_m', ...
  'Dcr_m','choice_habit','choice_r_s4a','choice_cov_s4a','flag_fallback', ...
  'min_M_rho_psd_s4a','M2_M_rho_psd_s4a','Mall_s4a_kgm3'});
end
