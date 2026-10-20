!!!可参考Tian Miao的论文理解该文件中的代码!!!
    
    !!!用MIE理论计算散射系数，用于归一化相矩阵!!!
! 方案4：预计算单粒子Mie散射相矩阵表，供(θs,θi,φ)循环查表（避免逐角度重复Mie级数）
module mie_scat_data
    implicit none
    integer, parameter :: MIE_D_NUM = 46
    integer, parameter :: MIE_NANG = 181
    real(8), save :: D_node_scat(MIE_D_NUM)
    real(8), save :: nD_scat(MIE_D_NUM)
    real(8), save :: scat_mat(MIE_D_NUM, MIE_NANG, 4)   ! [|S1|^2, |S2|^2, Re(S1S2*), -Im(S1S2*)]
end module mie_scat_data

    subroutine KsMieMatrix(freq,temp,level,eps,density,R,phase,scale)
    use variables
    implicit none
    real(8) :: freq,R,temp,density
    double complex :: eps
    integer:: scale,phase,level
    
    
    real(8) :: a1,b1,theta_s,theta_i
    real(8),dimension(max_num_quad_angles) :: node,weight1,smu
    real(8),dimension(2,2) :: Mie_PM
    real(8),dimension(max_num_quad_angles,max_num_quad_angles) :: Pvv,Pvh,Phv,Phh
    integer :: i,j
    
   ! nangover2 = nang/2
    
    a1 = 0d0   !Theta from 0 to pi
    b1 = pi
    
    scale = 1000 ! 待定
    
    !!!计算角度在0到pi范围内的结点和权值!!!
    do i=1,nangover2
        node(i) = a1+(b1-a1)*(nodes(i)+1.0d0)/2.0d0
        smu(i) = sin(node(i))
    end do
    
    do i=1,nangover2
        weight1(i)=global_weight(i)*(b1-a1)/2.0d0
    end do
    !!!结束计算结点和权值!!!
    
    !!!在每个入射角和出射角上计算MIE相矩阵值!!!
    do i=1,nangover2
        theta_s = node(i)
        do j=1,nangover2
            theta_i = node(j)
            call MiePM_R_Phi3(theta_s,theta_i,freq,temp,level,eps,density,R,phase,Mie_PM)  !待定
            Mie_PM = Mie_PM/1d6*dble(scale)   !SCALE = 1000 待定
            Pvv(i,j) = Mie_PM(1,1);  Pvh(i,j) = Mie_PM(2,1)
            Phv(i,j) = Mie_PM(1,2);  Phh(i,j) = Mie_PM(2,2)  
   
        end do
        !!!计算垂直和水平散射系数，参考Tian Miao的论文!!!
        Ksv(i) = sum((Pvv(i,1:nangover2)+Pvh(i,1:nangover2))*smu(1:nangover2)*weight1(1:nangover2))
        Ksh(i) = sum((Phv(i,1:nangover2)+Phh(i,1:nangover2))*smu(1:nangover2)*weight1(1:nangover2))
    end do
    !write(*,*) 'Ksv=',Ksv
       
    return     
    end subroutine KsMieMatrix
    
    !!!计算归一化的相矩阵!!!
    subroutine Mie_phase(freq,temp,level,density,R,phase,scale)
    use variables
    use mie_scat_data
    implicit none
    real(8) :: freq,temp,density,R
    double complex :: eps,d_eps
    integer:: scale,phase,level
    
    real(8) :: a1,b1,smu,theta_s,theta_i,mD
    real(8),dimension(max_num_quad_angles) :: node,weight1,angle
    real(8),dimension(2,2) :: Mie_PM
    integer :: i,j
    
   ! nangover2 = nang/2
    
    a1 = 0d0   
    b1 = 1d0
    
    !scale = 1000 ! 待定

	if(density < 1.0d-15)  then
		mie_ph = 0
		return 
	end if
    
    do i=1,nangover2
        node(i) = a1+(b1-a1)*(nodes(i)+1.0d0)/2.0d0
        angle(i) = acos(node(i))
    end do
    
    
    do i=1,nangover2
        weight1(i)=global_weight(i)*(b1-a1)/2.0d0
    end do
   
    
    !!!计算介电常数!!!
      if(phase<3) then
          CALL h2o_liq_diel_d(freq,temp,eps,d_eps)
      else if(phase == 3) then
          CALL h2o_ice_diel_new( freq, DMIN1(273.15d0,temp),eps, d_eps)
      else 
          CALL h2omixeddiel_d( freq, temp, phase  ,eps, d_eps)
      end if
    
      !!!计算散射系数!!!
    ! 预计算单粒子Mie散射相函数表（方案4：一次算好，内层只查表）
    call compute_Mie_scat_mat(freq,temp,level,eps,density,R,phase)
    call KsMieMatrix(freq,temp,level,eps,density,R,phase,scale)
    
    do i=1,nangover2
        theta_s = angle(i)
        !theta_s = angle_array(i)*pi/180.0d0
        do j=1,nangover2
            theta_i = angle(j)
            !theta_i = angle_array(j)*pi/180.0d0
            call MiePM_R_Phi3(theta_s,theta_i,freq,temp,level,eps,density,R,phase,Mie_PM)  !待定
            Mie_PM = Mie_PM/1d6*dble(scale)   !SCALE = 1000 待定
            !!!MIE相矩阵归一化!!!
            Pvv_mie(i,j) = Mie_PM(1,1)/Ksv(i)
            Pvh_mie(i,j) = Mie_PM(2,1)/Ksv(i)
            Phv_mie(i,j) = Mie_PM(1,2)/Ksh(i)
            Phh_mie(i,j) = Mie_PM(2,2)/Ksh(i)  
        end do
    end do
    
!    do i=1,nangover2
!        theta_s = angle(i)
!        !theta_s = angle_array(i)*pi/180.0d0
!        do j=1,nangover2
!            theta_i = pi-angle(j)
!            !theta_i = angle_array(j)*pi/180.0d0
!            call MiePM_R_Phi3(theta_s,theta_i,freq,temp,eps,mD,density,R,phase,Mie_PM)  !待定
!            Mie_PM = Mie_PM/1d6*dble(scale)   !SCALE = 1000 待定
!            Pvh_mie(i,j) = Mie_PM(1,1)/Ksv(i)
!            !Pvh_mie(i,j) = Mie_PM(2,1)/Ksv(i)
!            Phv_mie(i,j) = Pvh_mie(i,j)
!            !Phh_mie(i,j) = Mie_PM(2,2)/Ksh(i)  
!        end do
!    end do    
    
    mie_ph(1:nangover2,1:nangover2) = Pvv_mie(1:nangover2,1:nangover2)
    mie_ph(1:nangover2,nangover2+1:nang) = Pvh_mie(1:nangover2,1:nangover2)
    mie_ph(nangover2+1:nang,1:nangover2) = Phv_mie(1:nangover2,1:nangover2)
    mie_ph(nangover2+1:nang,nangover2+1:nang) = Phh_mie(1:nangover2,1:nangover2)
   
    printval =  mie_ph(1:8,1:8) 

    
    return
    
    
    end subroutine Mie_phase
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!计算MIE相矩阵元素值!!!!!!!!!!!!!!!!!!!!!!!    
    subroutine MiePM_R_Phi3(theta_s,theta_i,freq,temp,level,eps,density,R,phase,Mie_PM)
    use variables
    use mie_scat_data
    implicit none
    real(8)::theta_i,theta_s,freq,R,temp,density
    double complex :: eps
    real(8),dimension(2,2) :: Mie_PM
    integer :: phase,level
    
    integer :: i,j
    real(8) :: a1,b1,phi,cos_ang,ang,scatAng
    integer :: idx
    real(8),dimension(max_num_quad_angles) :: node1,weight1
    real(8),dimension(max_num_quad_angles,MIE_D_NUM) :: p11,p22,p33,p34
    real(8),dimension(max_num_quad_angles) :: mP_11,mP_22,mP_33,mP_34
    real(8),dimension(4,4) :: LPL1,LPL,Li,Ls,mP
    real(8),dimension(max_num_quad_angles) :: mP_11t,mP_12t,mP_21t,mP_22t
    real(8),dimension(4) :: sum1,sum2,sum5,sum6
    
    a1 = 0d0
    b1 = 2d0*pi   !Phi from 0 to 2*pi
    
    do i=1,nangover2
        node1(i) = a1+(b1-a1)*(nodes(i)+1.0d0)/2.0d0
        weight1(i)=global_weight(i)*(b1-a1)/2.0d0
    end do
    
    do i=1,nangover2
        phi = node1(i)
        cos_ang=cos(theta_i)*cos(theta_s)+sin(theta_i)*sin(theta_s)*cos(phi)
        ang=acos(cos_ang)
        scatAng=ang*180.0d0/pi
        idx = idint(scatAng)+1
        if(idx < 1) idx = 1
        if(idx > MIE_NANG) idx = MIE_NANG
        ! 查表得到单粒子散射相函数（方案4：替代逐角度Mie级数计算）
        do j=1,MIE_D_NUM
            p11(i,j) = scat_mat(j,idx,1)
            p22(i,j) = scat_mat(j,idx,2)
            p33(i,j) = scat_mat(j,idx,3)
            p34(i,j) = scat_mat(j,idx,4)
        end do
        call trap_integral(D_node_scat,p11(i,:)*nD_scat,MIE_D_NUM,mP_11(i))
        call trap_integral(D_node_scat,p22(i,:)*nD_scat,MIE_D_NUM,mP_22(i))
        call trap_integral(D_node_scat,p33(i,:)*nD_scat,MIE_D_NUM,mP_33(i))
        call trap_integral(D_node_scat,p34(i,:)*nD_scat,MIE_D_NUM,mP_34(i))
        
        mP = 0d0
        mP(1,1) = mP_11(i); mP(2,2) = mP_22(i); mP(3,3) = mP_33(i)
        mP(3,4) = mP_34(i); mP(4,3) = -mP_34(i); mP(4,4) = mP_33(i)
        
        call TranMatrix(theta_i,theta_s,phi,Li,Ls)
        LPL1 = matmul(Ls,mP)
        LPL = matmul(LPL1,Li)
        
        mP_11t(i) = LPL(1,1); mP_12t(i) = LPL(1,2)
        mP_21t(i) = LPL(2,1); mP_22t(i) = LPL(2,2)
    end do
    
    sum1 = weight1(1:4)*mP_11t(1:4); sum2 = weight1(1:4)*mP_12t(1:4)
    sum5 = weight1(1:4)*mP_21t(1:4); sum6 = weight1(1:4)*mP_22t(1:4)
    
    Mie_PM(1,1) = sum(sum1); Mie_PM(1,2) = sum(sum2)
    Mie_PM(2,1) = sum(sum5); Mie_PM(2,2) = sum(sum6)
    return
    end subroutine MiePM_R_Phi3
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
    !!!!!!!!!!!!!!!!!!!计算旋转矩阵!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    subroutine TranMatrix(theta_i,theta_s,phi,Li,Ls)
    use variables
    implicit none
    
    real(8),intent(in):: theta_s,theta_i,phi
    real(8),dimension(4,4),intent(out)::Li,Ls
    
    real(8) :: mu,smu,Sa1,Sa2,cos_i1,sin_i1,cos_i2,sin_i2,cos_2i1,sin_2i1,cos_2i2,sin_2i2
    
    
    mu = cos(theta_i)*cos(theta_s)+sin(theta_i)*sin(theta_s)*cos(phi)
    smu = sqrt(1d0-mu**2)
    
    
    !!!Cosines and sines of the surface angle i2, which faces theta_i 
    cos_i2 = (cos(theta_i)*sin(theta_s)-cos(theta_s)*sin(theta_i)*cos(phi))/smu
    
    if (phi > 0d0 .AND. phi < pi)  then
        Sa2 = acos(cos_i2)
    else
        Sa2 = 2d0*pi - acos(cos_i2)
    end if
    
    sin_i2 = sin(Sa2)
    cos_2i2 = 2d0*cos_i2**2-1d0
    sin_2i2 = 2d0*sin_i2*cos_i2
    
    
    !!!Cosines and sines of the surface angle i1, which faces theta_s  
    cos_i1 = (cos(theta_s)*sin(theta_i)-cos(theta_i)*sin(theta_s)*cos(phi))/smu
    
    if(phi > 0d0 .and. phi < pi)  then
        Sa1 = acos(cos_i1)
    else
        Sa1 = 2d0*pi - acos(cos_i1)
    end if
    
    sin_i1 = sin(Sa1)
    cos_2i1 = 2d0*cos_i1**2-1d0
    sin_2i1 = 2d0*sin_i1*cos_i1   
    
    !!!All elements of the L matrix (scattering angle, i2)    
    !!!tian miao那本书中式(2.23)，这里根据式(2.22)把负号算进去了
    Ls(1,1) = cos_i2**2; Ls(1,2) = sin_i2**2; Ls(1,3) = -sin_2i2/2d0; Ls(1,4) = 0d0!!!多语句写在同一行时，必须加";"
    Ls(2,1) = Ls(1,2);   Ls(2,2) = Ls(1,1);   Ls(2,3) = -Ls(1,3);   Ls(2,4) = 0d0
    Ls(3,1) = sin_2i2;   Ls(3,2) = -Ls(3,1);  Ls(3,3) = cos_2i2;    Ls(3,4) = 0d0
    Ls(4,1) = 0d0;         Ls(4,2) = 0d0;         Ls(4,3) = 0d0;          Ls(4,4) = 1d0
    
    !!!All elements of the L matrix (incident angle, i1)
    Li(1,1) = cos_i1**2; Li(1,2) = sin_i1**2; Li(1,3) = -sin_2i1/2d0; Li(1,4) = 0d0
    Li(2,1) = Li(1,2);   Li(2,2) = Li(1,1);   Li(2,3) = -Li(1,3);   Li(2,4) = 0d0
    Li(3,1) = sin_2i1;   Li(3,2) = -Li(3,1);  Li(3,3) = cos_2i1;    Li(3,4) = 0d0
    Li(4,1) = 0d0;         Li(4,2) = 0d0;         Li(4,3) = 0d0;          Li(4,4) = 1d0
   
    
    !print *, "tranmatrix successfully"
    
    return 
    
    
    end subroutine TranMatrix
    
    !!!计算MIE散射理论推导的散射振幅函数中π_n 和τ_n!!!
    subroutine AngFunc_GL(theta,theta_p,phi,nmax,pin,taun)
    use variables
    implicit none
    
    real(8),intent(in)::theta,theta_p,phi
    integer,intent(in)::nmax
    real(8) :: pin(*),taun(*)
    
    real(8) :: mu
    integer :: j
    
    mu = cos(theta)*cos(theta_p)+sin(theta)*sin(theta_p)*cos(phi)
    
    !!!Use pi_0 =0 and pi_1 = 1 to first compute pi_2 = 3cos(theta)
    !!!Then use pi_1, pi_2, tau_1, tau_2 as starting values for the iteration 
    pin(1) = 1d0; pin(2) = 3d0*mu                  
    taun(1) = mu; taun(2) = 3d0*(2d0*mu**2-1d0)  
    
    do j=3,nmax
        pin(j) = (2d0*dble(j)-1d0)/(dble(j)-1d0)*mu*pin(j-1) - dble(j)/(dble(j)-1d0)*pin(j-2)
        taun(j) = dble(j)*mu*pin(j) - (dble(j)+1d0)*pin(j-1)
    end do
    
    !print *, "angfunc_gl successfully"
    return
    end subroutine AngFunc_GL
    
    !!!计算散射振幅函数中系数a_n 和b_n!!!
    subroutine MieSC(m,x,size,Mie_an,Mie_bn)
    use variables
    implicit none
    real(8), INTENT( IN) :: x
    DOUBLE COMPLEX  , INTENT( IN) :: m
    integer,intent(in) :: size
    double complex,intent(out) :: Mie_an(size),Mie_bn(size)



    INTEGER          :: n, nmax
    real(8) :: x2
    DOUBLE COMPLEX   :: y, a1, a2, b1, d, wn, wnm1, wnm2          &
                       , an, smalan, smalbn, smlan0, smlbn0, an_new            
 
    DOUBLE COMPLEX  , PARAMETER :: iz=(0.d0,1.d0)

    INTEGER         , PARAMETER :: outfile=6

!---------------------------------

  y =m*x
  x2=x*x
  
!                    Mie recursion
!-------------------------------------------------
   n   =1
   nmax=size

   wnm1=DCMPLX(DSIN(x),DCOS(x))
   wnm2=-iz*wnm1
   wn  =wnm1/x-wnm2


   a1=EXP(-2*iz*y)
   an=-1.0d0/y+1.0d0/(1.0d0/y-iz*(1.0d0+a1)/(1.0d0-a1))


   d=an/m+1.0d0/x
   smalan=(d*DREAL(wn)-DREAL(wnm1))/(d*wn-wnm1)
   Mie_an(1)=smalan

   d=an*m+1.0d0/x
   smalbn=(d*DREAL(wn)-DREAL(wnm1))/(d*wn-wnm1)
   Mie_bn(1)=smalbn

    DO
      n=n+1
      wnm2=wnm1
      wnm1=wn
      smlan0=smalan
      smlbn0=smalbn


      wn=(2.0d0*n-1.0d0)/x*wnm1-wnm2

      an_new   =-n/y+1.0d0/(n/y-an)

      an   = an_new

      d=an/m+n/x
     smalan=(d*DREAL(wn)-DREAL(wnm1))/(d*wn-wnm1)
     Mie_an(n)=smalan

      d=an*m+n/x
     smalbn=(d*DREAL(wn)-DREAL(wnm1))/(d*wn-wnm1)
     Mie_bn(n)=smalbn

      IF( n >= nmax ) EXIT
    END DO

    
    return 
    end subroutine MieSC
   
    subroutine IWCtopnd_MH97(iwc,temp,D,dNdD)
        implicit none
        real(8), INTENT( IN) :: iwc,temp,D
        real(8), INTENT( OUT) :: dNdD
        
        real(8),parameter :: ice_den=0.91d6 !g/m^3
        real(8) :: a_mu,b_mu,a_seg,b_seg,PI
        real(8),parameter :: coeff_aamu = 5.2
        real(8),parameter :: coeff_bamu = 0.0013
        real(8),parameter :: coeff_abmu = 0.026
        real(8),parameter :: coeff_bbmu = -1.2d-3
        real(8),parameter :: coeff_aaseg = 0.47
        real(8),parameter :: coeff_baseg = 2.1d-3
        real(8),parameter :: coeff_abseg = 0.018
        real(8),parameter :: coeff_bbseg = -2.1d-4   
        real(8),parameter :: IWC_a = 0.252
        real(8),parameter :: IWC_b = 0.837
        real(8) :: IWCT,IWC0,IWCs100,IWCl100,alphas100,Ns100,a2_fac
        real(8) :: dNdD1,dNdD2
        real(8) :: da2_fac,dmul100,dsigmal100,dalphas100,dIWCl100,dIWCs100,mul100,sigmal100
        dNdD1=0d0
        dNdD2=0d0
        
        if(iwc .eq. 0.0d0) then
            return
        end if
        
        PI=4.0d0*DATAN(1.d0)
        a_mu = coeff_aamu + coeff_bamu*(temp-273.15)
        b_mu = coeff_abmu +coeff_bbmu*(temp-273.15)
        a_seg = coeff_aaseg + coeff_baseg*(temp-273.15)
        b_seg = coeff_abseg + coeff_bbseg*(temp-273.15)
        
        IWCT = iwc
        IWCs100 = min(IWCT,IWC_a*IWCT**IWC_b)
        IWCl100 = IWCT - IWCs100
        
        alphas100 = -4.99d-3-0.0494*log10(IWCs100)
    
            dalphas100 = -0.0494*dIWCs100/(log(10d0)*IWCs100)
    
        
        if (alphas100 >0 )  then
            Ns100 = 6*IWCs100 * alphas100**5.0/( PI*ice_den*24 )!micron^-5
            dNdD1 = 1d18 * Ns100*D*exp( -alphas100*D )!micron^-4 -> m^-3 micron^-1
            
        end if
        
        if (IWCl100>0.) then
            mul100=a_mu+b_mu*log10 ( IWCl100 )
            sigmal100=a_seg+b_seg*log10 ( IWCl100 )
            
        
                dmul100 = b_mu*dIWCl100/(log(10.0)*IWCl100)
                dsigmal100 = b_seg*dIWCl100/(log(10.0)*IWCl100)
        
            
            if ( (mul100>0.) .and. (sigmal100>0.) ) then
                a2_fac = PI**1.5 * ice_den*sqrt(2.0) * exp( 3*mul100+4.5 * sigmal100**2 ) * sigmal100 
                dNdD2 = 1d18 * 6*IWCl100 / (a2_fac*D) *  &
                        exp ( -0.5 * (( log ( D )-mul100 ) /sigmal100)**2 )
        
            end if
        end if
        dNdD = ( dNdD1+dNdD2 ) *1d6!m^-3 m^-1
        
        return 
        end subroutine IWCtopnd_MH97
        
        subroutine IWCtopnd_gamma_dsb(a0,k0,xwc,D,dNdD)
        implicit none
        real(8), INTENT( IN) :: a0,k0,D,xwc
        real(8), INTENT( OUT) :: dNdD
        
        real(8) :: No,Lambda
        
        dNdD = 0d0
       
        if(xwc == 0) then
            return
        end if
        ! convert um to mm
        !D = D * 1d-3
        No = k0/2.0d0*1.0d3        !m^-4
        lambda = 500.0d0/a0        !unit of a0 is mm, lambda here should be m^-1.
        dNdD = dble(No)*exp(-lambda*D*1.0d-6) !m-3m-1
        
        return 
        end subroutine IWCtopnd_gamma_dsb

        subroutine IWCtopnd_gamma(a0,k0,xwc,D,dNdD)
        implicit none
        real(8), INTENT( IN) :: a0,k0,D,xwc
        real(8), INTENT( OUT) :: dNdD
        
        real(8) :: No,Lambda
        
        dNdD = 0d0
        
        if(xwc == 0) then
            return
        end if
        ! convert um to mm
        !D = D * 1d-3
        No = k0*1.0d3        !m^-4
        lambda = 1000.0d0/a0        !unit of a0 is mm, lambda here should be m^-1.
        dNdD = dble(No)*exp(-lambda*D*1.0d-6) !m-3m-1
            
        return 
        end subroutine IWCtopnd_gamma
        
        ! field 07year tropical regime psd,graupel use this psd in rttov 
        ! this function calculate the field tropical partical size distribution in 2007
        ! input:
        !   XWC:partical content, unit :g/m^3
        !   m(D)=alpha*D^beta
        !   temp_in:temperature in cloud,unit:K
        !   D_in:partical size,unit:um
        ! output:
        !   ND:partical number in size D,unit:m^-4
        subroutine  psd_field07(XWC,alpha,beta,temp_in,D_in,ND)
            implicit none
            real(8), INTENT(IN) :: XWC,alpha,beta,temp_in,D_in
            real(8), INTENT(OUT) :: ND
            real(8) :: Mn,An,Bn,Cn,M2,M3,x,phi23,D,temp
            ! unit transfer,D:um-->m,temperature:K-->0C
            D=D_in*1.0d-6
            temp=temp_in-273.15d0
            ! calcualate the M2
            if(beta==2)then 
                M2=XWC/alpha
            else 
            ! n=beta,calculate the M2
                Mn=XWC/alpha
                An=exp(13.6-7.76*beta+0.479*beta**2)
                Bn=-0.0361+0.0151*beta+0.00149*beta**2
                Cn=0.807+0.00581*beta+0.0457*beta**2
                M2=(Mn/(An*exp(Bn*temp)))**(1/Cn)
            end if
            !n=3,calculate the M3
            An=exp(13.6-7.76*3+0.479*3**2)
            Bn=-0.0361+0.0151*3+0.00149*3**2
            Cn=0.807+0.00581*3+0.0457*3**2
            M3=An*exp(Bn*temp)*M2**Cn    
            ! tropical:phi23(x)=152exp(-12.4x)+3.28x^-0.78exp(-1.94x)
            ! midlatitude:phi23(x)=141exp(-16.8x)+102x^2.07exp(-4.82x)
            x=D*M2/M3
            phi23=152*exp(-12.4*x)+3.28*(x**-0.78)*exp(-1.94*x)
            ! calculate the ND after calculated phi23,M2,M3
            ND=(phi23*M2**4)/M3**3
        end subroutine psd_field07
!!!方案4：预计算单粒子Mie散射相函数表 scat_mat(D, 181角度, 4) 与粒径分布 nD(D)
    subroutine compute_Mie_scat_mat(freq,temp,level,eps,density,R,phase)
    use variables
    use mie_scat_data
    implicit none
    real(8) :: freq,temp,density,R
    double complex :: eps
    integer :: level,phase

    integer,parameter :: NMAX_MAX = 200
    real(8) :: lambda,k,x,D,ang,mu
    double complex :: m,f11,f22,s_1,s_2
    integer :: i,j,nmax,kk
    real(8) :: pin(NMAX_MAX),taun(NMAX_MAX),n2(NMAX_MAX),pn(NMAX_MAX),tn(NMAX_MAX)
    double complex :: Mie_an(NMAX_MAX),Mie_bn(NMAX_MAX)
    integer :: n(NMAX_MAX)

    D_node_scat = (/10,30,60,100,130,160,200,230,260,300,330,360,400,450,500,600,700,800,900,1100,&
    1300,1400,1600,2000,2200,2500,3000,3300,3700,4300,4900,5600,6500,7400,8500,9800,11000,12000,&
    13000,14000,15000,16000,17000,18000,19000,20000/)

    lambda = 3d2/freq      ! wave length (in mm)
    k      = 2d0*pi/lambda
    m      = sqrt(eps)

    ! 粒径分布 nD（只依赖 D、密度、温度、相态，与散射角/方位角无关）
    do j=1,MIE_D_NUM
        D = D_node_scat(j)
        if(phase == 1) then
            call IWCtopnd_gamma(atm_inp%prof(level)%cloud_liq_a0,atm_inp%prof(level)%cloud_liq_k0,density,D,nD_scat(j))
        else if(phase == 2) then
            call IWCtopnd_gamma(atm_inp%prof(level)%cloud_rn_a0,atm_inp%prof(level)%cloud_rn_k0,density,D,nD_scat(j))
        else if(phase == 3) then !MH97
            call IWCtopnd_MH97(density,temp,D,nD_scat(j))
        else if(phase == 4) then
            call psd_field07(density,alpha_snow_Mie,beta_snow_Mie,temp,D,nD_scat(j))
        else !graupel
            call psd_field07(density,alpha_graupel_Mie,beta_graupel_Mie,temp,D,nD_scat(j))
        end if
        nD_scat(j)=nD_scat(j)*1d-6 !m-4 ---> m-3um-1
    end do

    ! 单粒子散射相函数表：每个粒径D先算一次a_n,b_n，再扫181个散射角
    do j=1,MIE_D_NUM
        D = D_node_scat(j)
        x = pi*D*1d-3/lambda
        nmax = int2(x+4.05d0*x**0.333333d0+2)
        call MieSC(m,x,nmax,Mie_an,Mie_bn)
        n(1:nmax) = (/(kk,kk=1,nmax)/)
        n2(1:nmax) = (2.0d0*dble(n(1:nmax))+1d0)/(dble(n(1:nmax))*(dble(n(1:nmax))+1d0))
        do i=1,MIE_NANG
            ang = dble(i-1)*pi/180.0d0
            mu = cos(ang)
            pin(1) = 1d0; pin(2) = 3d0*mu
            taun(1) = mu; taun(2) = 3d0*(2d0*mu**2-1d0)
            do kk=3,nmax
                pin(kk) = (2.0d0*dble(kk)-1d0)/(dble(kk)-1d0)*mu*pin(kk-1) - dble(kk)/(dble(kk)-1d0)*pin(kk-2)
                taun(kk) = dble(kk)*mu*pin(kk) - (dble(kk)+1d0)*pin(kk-1)
            end do
            pn(1:nmax) = n2(1:nmax)*pin(1:nmax)
            tn(1:nmax) = n2(1:nmax)*taun(1:nmax)
            s_1 = sum(Mie_an(1:nmax)*pn(1:nmax)+Mie_bn(1:nmax)*tn(1:nmax))
            s_2 = sum(Mie_an(1:nmax)*tn(1:nmax)+Mie_bn(1:nmax)*pn(1:nmax))
            f11 = cmplx(0d0,1d0/k)*s_1
            f22 = cmplx(0d0,1d0/k)*s_2
            scat_mat(j,i,1) = abs(f11)**2
            scat_mat(j,i,2) = abs(f22)**2
            scat_mat(j,i,3) = real(f11*conjg(f22))
            scat_mat(j,i,4) = -imag(f11*conjg(f22))
        end do
    end do
    return
    end subroutine compute_Mie_scat_mat
