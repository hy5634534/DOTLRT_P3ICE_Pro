function R = P3_PSD_reconstruct(q, N, qrim, brim, T, p, qv, refl_dbz, dice_wrf, qr, nr, tab, opt, rho_ice_wrf)
% P3_PSD_reconstruct  按本次 wrfout 实际执行的 P3 双矩分支重建冰相 PSD
%
% 分支依据（rsl.out.0000: "Reading table 1 [5.4_2momI]"；wrfout 无 zitot 变量）：
%   mp_physics=50, WRF V4.5, trplMomI=.false. → log_3momentIce=.false.
%   → 三矩闭合 compute_mu_3moment 与 zitot 相关代码本次均未执行；
%   → mu 由查表第 14 列 (mu_i_save) 直接给出（表生成时用 diagnostic_mui：
%      小粒子支 Heymsfield(2003): mu=0.076*(lam*0.01)^0.8-2 [=0.0019*lam^0.8-2], min(mu,6);
%      大粒子支 mu=0.25*(Dmvd_mm-0.2)*max(1,1+0.00842*(rho-400))*Fr; 最终 [0,20] 截断）；
%   → lambda 由查表第 13 列 (lambda_i) 直接给出（表生成时按 q/N 质量匹配扫描求解）；
%   → n0 = q/M_int（质量闭合优先，表生成代码逐字复现）。
%
% 本模块对模式输出量只做"独立核对"（不参与 mu 求解，无循环验证）：
%   D_ICE 核对   : wrfout D_ICE  vs 查表第 11 列 dmm（模式 diag: diag_di=f1pr15=dmm 列）
%   REFL 核对    : wrfout REFL_10CM vs 0.1892*第 9 列 refl*N*rho（扣除 ze_rain 后）
%   RHO_ICE 核对 : wrfout RHO_ICE vs 查表第 12 列 rhomm（模式 diag: diag_rhoi=f1pr16=rhomm 列）
%   QNICE 核对   : ∫N(D)dD = n0*Γ(μ+1)/λ^(μ+1) vs QNICE（表生成时 λ 按 q/N 匹配，理论闭合至扫描分辨率）
%   QICE 核对    : ∫m(D)N(D)dD = n0*M_int vs QICE（n0 定义即闭合）
%
% 输入（每层 1 列向量，nz 个 WRF 模式层，混合比均 per-kg-dry-air）:
%   q QICE [kg/kg] / N QNICE [#/kg] / qrim QIR [kg/kg] / brim QIB [m3/kg]
%   T 绝对温度 [K] / p 气压 [Pa] / qv QVAPOR [kg/kg] / refl_dbz [dBZ] / dice_wrf [m]
%   qr QRAIN [kg/kg] / nr QNRAIN [#/kg]（仅 ze_rain 扣除用）
%   tab: p3_read_lookup_table_2mom 的输出 struct
%   opt: .flag_mu_closure 1=本机双矩(查表mu) 0=论文/Heymsfield 关系全粒径对照(截断[0,6], λ 扫描求解)
%        .Dmin/.Dmax/.nbin 数值积分网格(默认 2um/8cm/40000, 同表生成) .refl_gate=0.5
%   rho_ice_wrf: wrfout RHO_ICE（可选核对量）
%
% 纯诊断：不调用 Mie/ARTS/mex，不修改 DOTLRT 正演，不改变任何亮温计算。

if nargin < 14 || isempty(rho_ice_wrf), rho_ice_wrf = NaN(size(q)); end
if nargin < 13 || isempty(opt), opt = struct(); end
if ~isfield(opt,'Dmin'),  opt.Dmin  = 2e-6;   end
if ~isfield(opt,'Dmax'),  opt.Dmax  = 0.08;   end
if ~isfield(opt,'nbin'),  opt.nbin  = 40000;  end
if ~isfield(opt,'flag_mu_closure'), opt.flag_mu_closure = 1; end
if ~isfield(opt,'refl_gate'), opt.refl_gate = 0.5; end
if ~isfield(opt,'check_numeric_integrals'), opt.check_numeric_integrals = true; end

% ---------------- 本机 P3 常数（module_mp_p3.f90 / create_p3_lookupTable_1.f90-v5.4） ----------------
qsmall = 1.e-14; nsmall = 1.e-16;
rho_rimeMin = 50.; rho_rimeMax = 900.;
cs = 0.0121;  ds = 1.9;  dg = 3.;          % m = cs*D^ds (Hogan et al. 2012 标定, MKS)
rho_small = 900.;                          % 小冰段密度 (表生成: cs1 = pi/6*900)
dcrit = (pi*rho_small/(6.*cs))^(1./(ds-3.));   % D_th
Rd = 287.06; ep_2 = 0.622;
ze_factor = 0.1892;                         % = 0.176/0.93 (|Ki|^2/|Kw|^2)
% 2-moment diagnostic_mui 参数（create_p3_lookupTable_1.f90:1754-1792）
Di_thres_mm = 0.2; mu_lo = 0.; mu_hi = 20.; mu_hi_small = 6.;
% 论文/Heymsfield 关系（= 本机小粒子支; λ 单位 m^-1; 论文限幅 0-6）
paper_mu_rel = @(lam) min(max(0.0019.*lam.^0.8 - 2., mu_lo), mu_hi_small);
% λ 扫描参数（表生成: lam = 1.0013**ii*10, ii=1..11000; 限幅器 Dm_max=0.04 m, Dm_min=2e-6 m）
Dm_max = 0.04; Dm_min = 2.e-6;

nz = numel(q);
R = struct();

% ---------------- Step 1: calc_bulkRhoRime 逐字复现 ----------------
qrim_p = qrim; brim_p = brim;
rho_rime = zeros(nz,1);
for k = 1:nz
    if brim_p(k) >= 1.e-15
        rho_rime(k) = qrim_p(k)/brim_p(k);
        if rho_rime(k) < rho_rimeMin
            rho_rime(k) = rho_rimeMin; brim_p(k) = qrim_p(k)/rho_rime(k);
        elseif rho_rime(k) > rho_rimeMax
            rho_rime(k) = rho_rimeMax; brim_p(k) = qrim_p(k)/rho_rime(k);
        end
    else
        qrim_p(k) = 0.; brim_p(k) = 0.; rho_rime(k) = 0.;
    end
    if qrim_p(k) > q(k) && rho_rime(k) > 0.
        qrim_p(k) = q(k); brim_p(k) = qrim_p(k)/rho_rime(k);
    end
    if qrim_p(k) < qsmall
        qrim_p(k) = 0.; brim_p(k) = 0.;
    end
end
Frime = zeros(nz,1);
ok = q >= qsmall & N >= nsmall;
Frime(ok) = qrim_p(ok)./q(ok);
Frime(qrim_p < qsmall) = 0.;

% ---------------- 干空气密度 ----------------
e_vap   = qv.*p./(ep_2+qv);
rho_dry = (p-e_vap)./(Rd.*T);
Ntot_m3 = N.*rho_dry;                  % [#/m3]
IWC_gm3 = q.*rho_dry*1000.;            % [g/m3]

% ---------------- ze 分解（REFL 核对用, diag 链复现） ----------------
ze_total = 10.^(refl_dbz/10.)*1.e-18;  % [m6/m3]
lamr = zeros(nz,1); ze_rain = zeros(nz,1);
for k = 1:nz
    if qr(k) >= qsmall
        lamr(k) = (pi*1000.*max(nr(k),nsmall)./qr(k)).^(1./3.);   % get_rain_dsd2, mu_r=0
        ze_rain(k) = rho_dry(k).*max(nr(k),nsmall).*720./lamr(k).^6;
        ze_rain(k) = max(ze_rain(k), 1.e-22);
    end
end
ze_ice = max(ze_total - ze_rain, 1.e-22);
refl_cond_ok = ze_ice >= opt.refl_gate.*ze_rain;   % 雨污染门控（仅用于 refl 核对的报告分层）

% ---------------- 查表索引与 3D 线性插值（复现 find_lookupTable_indices_1a + access_lookup_table） ----------------
function [ff,iF,fr_,jr,fq,iq] = tab_indices2(Fr, rho_r, qN)
    ff = Fr*3.+1.; iF = floor(ff);
    ff = min(max(ff,1.),4.); iF = max(1,min(iF,3));
    if rho_r <= 650.
        fr_ = (rho_r-50.)*0.005+1.;
    else
        fr_ = (rho_r-650.)*0.004+4.;
    end
    jr = floor(fr_);
    fr_ = min(max(fr_,1.),5.); jr = max(1,min(jr,4));
    fq = (log10(qN)+18.)*3.444606-10.; iq = floor(fq);
    fq = min(max(fq,1.),50.); iq = max(1,min(iq,49));
end

function v = tab_interp2(tab, Fr, rho_r, qN, icol)
    [ff,iF,fr_,jr,fq,iq] = tab_indices2(Fr, rho_r, qN);
    A = tab.itab(jr,iF,iq,icol)   + (fq-iq).*(tab.itab(jr,iF,iq+1,icol)  -tab.itab(jr,iF,iq,icol));
    A2 = tab.itab(jr,iF+1,iq,icol)+(fq-iq).*(tab.itab(jr,iF+1,iq+1,icol)-tab.itab(jr,iF+1,iq,icol));
    t1 = A + (ff-iF).*(A2-A);
    B = tab.itab(jr+1,iF,iq,icol)   + (fq-iq).*(tab.itab(jr+1,iF,iq+1,icol)  -tab.itab(jr+1,iF,iq,icol));
    B2 = tab.itab(jr+1,iF+1,iq,icol)+(fq-iq).*(tab.itab(jr+1,iF+1,iq+1,icol)-tab.itab(jr+1,iF+1,iq,icol));
    t2 = B + (ff-iF).*(B2-B);
    v = t1 + (fr_-jr).*(t2-t1);
end

% ---------------- Step 2: PSD 参数（本机双矩: 查表直取; 论文对照: μ(λ) 扫描求解） ----------------
mu_solved = zeros(nz,1); lam_tab = zeros(nz,1);
dmm_tab = zeros(nz,1); rhomm_tab = zeros(nz,1); refl_tab = zeros(nz,1);
N_bounds_lo = zeros(nz,1); N_bounds_hi = zeros(nz,1);
mu_src = zeros(nz,1);   % 1=本机查表mu 2=论文关系

for k = 1:nz
    if ~ok(k), continue; end
    qN = q(k)/N(k); Fr = Frime(k); rr = rho_rime(k);
    if opt.flag_mu_closure
        % 本机双矩分支: 全部参数直接取自查表（模式运行时刻同样只做查表插值）
        mu_solved(k) = tab_interp2(tab, Fr, rr, qN, 14);
        lam_tab(k)   = tab_interp2(tab, Fr, rr, qN, 13);
        mu_src(k) = 1;
    else
        % 论文/Heymsfield 关系对照（全粒径; 限幅[0,6]; λ 按 q/N 质量匹配扫描, 同表生成逻辑）
        lam = paper_lambda_solve(Fr, rr, qN, Dm_max, Dm_min, paper_mu_rel);
        mu_solved(k) = paper_mu_rel(lam);
        lam_tab(k) = lam;
        mu_src(k) = 2;
    end
    dmm_tab(k)   = tab_interp2(tab, Fr, rr, qN, 11);
    rhomm_tab(k) = tab_interp2(tab, Fr, rr, qN, 12);
    refl_tab(k)  = tab_interp2(tab, Fr, rr, qN, 9);
    N_bounds_hi(k) = tab_interp2(tab, Fr, rr, qN, 7).*q(k);
    N_bounds_lo(k) = tab_interp2(tab, Fr, rr, qN, 8).*q(k);
end

function lam = paper_lambda_solve(Fr, rho_r, qN, Dm_max, Dm_min, murel)
    % 复现表生成的 λ 扫描（lam=1.0013^ii*10, ii=1..11000, λ 限幅器, μ(λ) 关系）
    [~,Dc2,Dc3,cgp,c4,~] = regime_params(Fr, rho_r);
    lams = 1.0013.^(1:11000).*10.;
    mus = murel(lams);
    lams = max(lams, (mus+1.)./Dm_max);
    lams = min(lams, (mus+1.)./Dm_min);
    mus = murel(lams);
    % 质量匹配: M_int(lam,mu)*lam^(mu+1)/Γ(mu+1) ≈ qN（表生成 qdum 逻辑）
    [R1,R2,R3,R4] = intgrl_section_scan(lams, mus, Fr, rho_r);
    qdum = lams.^(mus+1.)./gamma(mus+1.).*(pi/6.*900.*R1 + 0.0121.*R2 + cgp.*R3 + c4.*R4);
    [~,ii] = min(abs(qdum - qN));
    lam = lams(ii);
    lam = max(lam, (murel(lam)+1.)/Dm_max);
    lam = min(lam, (murel(lam)+1.)/Dm_min);
end

function [R1,R2,R3,R4] = intgrl_section_scan(lams, mus, Fr, rho_r)
    % 向量化分段不完全 Gamma（表生成 intgrl_section 复现）; Fr/rho_r 决定四段参数
    [Dc1,Dc2,Dc3,cgp,c4,d4] = regime_params(Fr, rho_r);
    a1 = mus+3.+1; R1 = lams.^(-a1).*gamma(a1).*(gammainc(Dc1.*lams,a1,'lower'));
    a2 = mus+1.9+1; R2 = lams.^(-a2).*gamma(a2).*(gammainc(Dc2.*lams,a2,'lower')-gammainc(Dc1.*lams,a2,'lower'));
    a3 = mus+3.+1; R3 = lams.^(-a3).*gamma(a3).*(gammainc(Dc3.*lams,a3,'lower')-gammainc(Dc2.*lams,a3,'lower'));
    a4 = mus+d4+1; R4 = lams.^(-a4).*gamma(a4).*(1-gammainc(Dc3.*lams,a4,'lower'));
end

% ---------------- Step 3: m(D) 四段与临界粒径（表生成公式复现, 与矩分支无关） ----------------
function [Dc1,Dc2,Dc3,cgp,c4,d4] = regime_params(Fr, rr)
    Dc1 = (pi*900./(6.*0.0121))^(1./(1.9-3.));
    if Fr == 0
        Dc2 = 1.e6; Dc3 = 1.e6; c4 = 0.0121; d4 = 1.9; cgp = rr*pi/6.;
    elseif Fr == 1
        cgp = rr*pi/6.;
        Dc2 = (0.0121/cgp)^(1./(3.-1.9)); Dc3 = 1.e6; c4 = cgp; d4 = 3.;
    else
        cgp0 = rr*pi/6.;
        for it = 1:200
            Dg = (0.0121/cgp0)^(1./(3.-1.9));
            Dc = ((1.+Fr/(1.-Fr))*0.0121/cgp0)^(1./(3.-1.9));
            rhodep = 1./(Dc-Dg)*6.*0.0121/(pi*(1.9-2.))*(Dc^(1.9-2.)-Dg^(1.9-2.));
            cgp1 = rr*pi/6.*Fr + rhodep*(1.-Fr)*pi/6.;
            if abs((cgp1-cgp0)/cgp1) < 0.01, cgp0 = cgp1; break; end
            cgp0 = cgp1;
        end
        cgp = cgp0; Dc2 = (0.0121/cgp)^(1./(3.-1.9));
        Dc3 = ((1.+Fr/(1.-Fr))*0.0121/cgp)^(1./(3.-1.9));
        c4 = 0.0121*(1.+Fr/(1.-Fr)); d4 = 1.9;
    end
end

Dth = dcrit*ones(nz,1); Dgr = zeros(nz,1); Dcr = zeros(nz,1);
cgp_v = zeros(nz,1); csr_v = zeros(nz,1); dsr_v = zeros(nz,1);
for k = 1:nz
    if ~ok(k), continue; end
    [~,Dgr(k),Dcr(k),cgp_v(k),csr_v(k),dsr_v(k)] = regime_params(Frime(k), rho_rime(k));
end

% ---------------- Step 4: 分段不完全 Gamma 积分 (intgrl_section 复现) ----------------
function [R1,R2,R3,R4] = intgrl_section(lam,mu,d1,d2,d3,d4,Dc1,Dc2,Dc3)
    a1 = mu+d1+1; R1 = lam^(-a1)*gamma(a1)*(gammainc(Dc1*lam,a1,'lower'));
    a2 = mu+d2+1; R2 = lam^(-a2)*gamma(a2)*(gammainc(Dc2*lam,a2,'lower')-gammainc(Dc1*lam,a2,'lower'));
    a3 = mu+d3+1; R3 = lam^(-a3)*gamma(a3)*(gammainc(Dc3*lam,a3,'lower')-gammainc(Dc2*lam,a3,'lower'));
    a4 = mu+d4+1; R4 = lam^(-a4)*gamma(a4)*(1-gammainc(Dc3*lam,a4,'lower'));
end

M_int = zeros(nz,1); N_psd = zeros(nz,1); n0_mass = zeros(nz,1); n0_num = zeros(nz,1);
mass_psd = zeros(nz,1); dice_mw_num = zeros(nz,1); rhomm_num = zeros(nz,1); dice_500 = zeros(nz,1);
for k = 1:nz
    if ~ok(k) || lam_tab(k)<=0, continue; end
    mu = mu_solved(k); lam = lam_tab(k);
    [R1,R2,R3,R4] = intgrl_section(lam,mu, 3.,ds,dg,dsr_v(k), Dth(k),Dgr(k),Dcr(k));
    M_int(k) = pi/6.*900.*R1 + cs.*R2 + cgp_v(k).*R3 + csr_v(k).*R4;
    n0_mass(k) = q(k)/M_int(k);
    n0_num(k)  = N(k)*lam^(mu+1.)/gamma(mu+1.);
    N_psd(k)   = n0_mass(k)*gamma(mu+1.)/lam^(mu+1.);
    mass_psd(k)= n0_mass(k)*M_int(k);
    [R1p,R2p,R3p,R4p] = intgrl_section(lam,mu, 4.,ds+1.,dg+1.,dsr_v(k)+1., Dth(k),Dgr(k),Dcr(k));
    dice_mw_num(k) = (pi/6.*900.*R1p + cs.*R2p + cgp_v(k).*R3p + csr_v(k).*R4p)/M_int(k);
    [R1v,R2v,R3v,R4v] = intgrl_section(lam,mu, 3.,2.*ds-3.,2.*dg-3.,2.*dsr_v(k)-3., Dth(k),Dgr(k),Dcr(k));
    sum7 = ((pi/6.*900.)^2*R1v + cs^2*R2v + cgp_v(k)^2*R3v + csr_v(k)^2*R4v)/(pi/6.);
    rhomm_num(k) = sum7/M_int(k);
    dice_500(k) = (q(k)*6./(N(k)*500.*pi)).^(1./3.);
end

err_N    = (N_psd - N)./max(N,nsmall);
err_mass = (mass_psd - q)./q;

% ---------------- 独立核对量（模式输出 vs 重建; 均不参与 mu 求解） ----------------
% D_ICE 核对: 查表第 11 列 dmm vs wrfout D_ICE（模式 diag: diag_di=f1pr15）
err_dice_tab_wrf = dmm_tab - dice_wrf;
% 解析口径质量加权粒径（同一 PSD 的独立重算, 验证 dmm 列定义）
err_dice_mw_num  = dice_mw_num - dice_wrf;
% dmm 列定义核对: 查表 dmm vs 解析重算（同表同 PSD 应一致）
err_dmm_def = dmm_tab - dice_mw_num;
% rhomm 列定义核对 + RHO_ICE 核对
err_rhomm_def = rhomm_tab - rhomm_num;
err_rho_ice_wrf = rhomm_tab - rho_ice_wrf;
% REFL 核对: 0.1892*refl列*N*rho vs ze_ice（wrfout refl_10cm 扣除雨）
ze_pred = ze_factor.*refl_tab.*N.*rho_dry;
err_ze_rel = (ze_pred - ze_ice)./max(ze_ice,1.e-30);

% ---------------- 数值积分验证（对照解析 + 收敛测试） ----------------
function [Mn, Mm, Dmw] = numeric_integrate(mu, lam, cs1v,ds1v,cs2v,ds2v,cs3v,ds3v,cs4v,ds4v,Dc1,Dc2,Dc3, Dgrid)
    dD = Dgrid(2)-Dgrid(1);
    ND = Dgrid.^mu .* exp(-lam*Dgrid);
    mD = zeros(size(Dgrid));
    mD(Dgrid<=Dc1) = cs1v*Dgrid(Dgrid<=Dc1).^ds1v;
    r2 = Dgrid>Dc1 & Dgrid<=Dc2; mD(r2) = cs2v*Dgrid(r2).^ds2v;
    r3 = Dgrid>Dc2 & Dgrid<=Dc3; mD(r3) = cs3v*Dgrid(r3).^ds3v;
    r4 = Dgrid>Dc3;               mD(r4) = cs4v*Dgrid(r4).^ds4v;
    Mn = sum(ND)*dD;
    Mm = sum(mD.*ND)*dD;
    Dmw= sum(mD.*Dgrid.*ND)*dD/Mm;
end

% Convergence checks are diagnostics, never inputs to the PSD above.
% Default retains all checks; production may skip repeated per-pixel checks
% after bitwise equivalence of every non-diagnostic output is verified.
if opt.check_numeric_integrals
dd_fixed = 2e-6;
D_grid = ((1:opt.nbin)'-0.5)*dd_fixed;
conv = struct();
conv_grids = [1e-6 2e-6 4e-6];
conv.Mint_rel = zeros(nz,3); conv.Npsd_rel = zeros(nz,3);
for k = 1:nz
    if ~ok(k) || lam_tab(k)<=0, continue; end
    mu = mu_solved(k); lam = lam_tab(k);
    [MnA,MmA,~] = numeric_integrate(mu,lam, pi/6.*900.,3., cs,ds, cgp_v(k),dg, csr_v(k),dsr_v(k), Dth(k),Dgr(k),Dcr(k), D_grid);
    conv.Mint_rel(k,2) = abs(MmA-M_int(k))/abs(M_int(k));
    conv.Npsd_rel(k,2) = abs(n0_mass(k)*MnA-N_psd(k))/abs(N_psd(k));
    for ig = [1 3]
        dg_ = conv_grids(ig);
        nbg = round(opt.Dmax/dg_);
        Dg_ = (0.5+(0:nbg-1)')*dg_;
        [~,Mmg,~] = numeric_integrate(mu,lam, pi/6.*900.,3., cs,ds, cgp_v(k),dg, csr_v(k),dsr_v(k), Dth(k),Dgr(k),Dcr(k), Dg_);
        conv.Mint_rel(k,ig) = abs(Mmg-M_int(k))/abs(M_int(k));
    end
end
conv.Dgrid = D_grid; conv.grids = conv_grids;

conv.performed=true;
else
    conv=struct('Mint_rel',NaN(nz,3),'Npsd_rel',NaN(nz,3), ...
        'Dgrid',[],'grids',[1e-6 2e-6 4e-6],'performed',false);
end

% ---------------- 组装输出 ----------------
R.q = q; R.N = N; R.qrim_p = qrim_p; R.brim_p = brim_p;
R.T = T; R.p = p; R.qv = qv; R.qr = qr; R.nr = nr; R.refl_dbz = refl_dbz;
R.rho_dry = rho_dry; R.Ntot_m3 = Ntot_m3; R.IWC_gm3 = IWC_gm3;
R.Frime = Frime; R.rho_rime = rho_rime;
R.Dth = Dth; R.Dgr = Dgr; R.Dcr = Dcr; R.cgp = cgp_v; R.csr = csr_v; R.dsr = dsr_v;
R.mu = mu_solved; R.lam = lam_tab; R.n0_mass = n0_mass; R.n0_num = n0_num;
R.mu_where = mu_src;
R.dmm_tab = dmm_tab; R.rhomm_tab = rhomm_tab; R.refl_tab = refl_tab;
R.M_int = M_int; R.N_psd = N_psd; R.mass_psd = mass_psd;
R.err_N = err_N; R.err_mass = err_mass;
R.N_bounds_lo = N_bounds_lo; R.N_bounds_hi = N_bounds_hi;
R.dice_tab = dmm_tab; R.dice_wrf = dice_wrf; R.dice_mw_num = dice_mw_num; R.dice_500 = dice_500;
R.err_dice_tab_wrf = err_dice_tab_wrf;
R.err_dice_mw_num  = err_dice_mw_num;
R.err_dmm_def = err_dmm_def;
R.err_rhomm_def = err_rhomm_def;
R.err_rho_ice_wrf = err_rho_ice_wrf;
R.ze_total = ze_total; R.ze_rain = ze_rain; R.ze_ice = ze_ice;
R.ze_pred = ze_pred; R.err_ze_rel = err_ze_rel;
R.rho_ice_wrf = rho_ice_wrf;
R.refl_cond_ok = refl_cond_ok;
R.ok = ok; R.conv = conv;
R.opt = opt;
R.const = struct('qsmall',qsmall,'nsmall',nsmall,'rho_rimeMin',rho_rimeMin,'rho_rimeMax',rho_rimeMax, ...
                 'cs',cs,'ds',ds,'dg',dg,'rho_small_ice',rho_small,'dcrit',dcrit,'Di_thres_mm',Di_thres_mm, ...
                 'mu_bounds_small',[mu_lo mu_hi_small],'mu_bounds',[mu_lo mu_hi], ...
                 'ze_factor',ze_factor,'Rd',Rd);
end
