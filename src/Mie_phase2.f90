    subroutine Mie_phase(freq,eps,mD,R,scale)
    use variables
    implicit none
    real(8) :: freq,mD,R
    double complex :: eps
    integer:: scale
    
    real(8) :: a1,b1,smu,theta_s,theta_i
    real(8),dimension(max_num_quad_angles) :: node,weight1
    real(8),dimension(4,4) :: Mie_PM
    integer :: i,j
    
   ! nangover2 = nang/2
    
    a1 = 0d0   !Theta from 0 to pi
    b1 = pi
    
    !scale = 1000 ! 待定
    
    do i=1,nangover2
        node(i) = a1+(b1-a1)*(nodes(i)+1.0d0)/2.0d0
    end do
    
    do i=1,nangover2
        weight1(i)=global_weight(i)*(b1-a1)/2.0d0
    end do
    
    do i=1,nangover2
        theta_s = node(i)
        do j=1,nangover2
            theta_i = node(j)
            call MiePM_R_Phi3(theta_s,theta_i,freq,eps,mD,R,Mie_PM)  !待定
            Mie_PM = Mie_PM/1d6*dble(scale)   !SCALE = 1000 待定
            Pvv_mie(i,j) = Mie_PM(1,1);  Pvh_mie(i,j) = Mie_PM(2,1)
            Phv_mie(i,j) = Mie_PM(1,2);  Phh_mie(i,j) = Mie_PM(2,2)  
  
        end do
    end do
    !!!待定（范围需修改,对比Hg）
    mie_ph(1:nangover2,1:nangover2) = Pvv_mie(1:nangover2,1:nangover2)
    mie_ph(1:nangover2,nangover2+1:nang) = Pvh_mie(1:nangover2,1:nangover2)
    mie_ph(nangover2+1:nang,1:nangover2) = Phv_mie(1:nangover2,1:nangover2)
    mie_ph(nangover2+1:nang,nangover2+1:nang) = Phh_mie(1:nangover2,1:nangover2)

    printval =  mie_ph(1:8,1:8) 
    
    
    return
    
    
    end subroutine Mie_phase
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    
    subroutine MiePM_R_Phi3(theta_s,theta_i,freq,eps,mD,R,Mie_PM)
    use variables
    implicit none
    real(8)::theta_i,theta_s,freq,mD,R
    double complex :: eps
    real(8),dimension(4,4) :: Mie_PM
    
    integer :: i,j,No,kk
    
    real(8) :: lambda,k,a1,b1,a2,b2,phi,Lambda_MP,D
    real(8),dimension(max_num_quad_angles) :: node1,weight1,node2,weight2
    double complex :: m
    real(8),dimension(max_num_quad_angles) :: nD,x
    integer,dimension(max_num_quad_angles) :: nmax
    real(8),dimension(max_num_quad_angles,max_num_quad_angles)::p11,p22,p33,p34
    real(8),dimension(max_num_quad_angles) :: mP_11,mP_22,mP_33,mP_34
    
    real(8),dimension(4,4) :: LPL1,LPL,Li,Ls,mP=0
    real(8),dimension(max_num_quad_angles) :: mP_11t,mP_12t,mP_13t,mP_14t, &
                                              mP_21t,mP_22t,mP_23t,mP_24t, &
                                              mP_31t,mP_32t,mP_33t,mP_34t, &
                                              mP_41t,mP_42t,mP_43t,mP_44t
    real(8),dimension(4) :: sum1,sum2,sum3,sum4,sum5,sum6,sum7,sum8,&
                            sum9,sum10,sum11,sum12,sum13,sum14,sum15,sum16

    real(8) :: mP11,mP12,mP13,mP14,mP21,mP22,mP23,mP24, &
               mP31,mP32,mP33,mP34,mP41,mP42,mP43,mP44
    
    real(8),allocatable :: pin(:),taun(:)
    double complex,allocatable :: Mie_an(:),Mie_bn(:)
    integer,allocatable :: n(:)
    real(8),allocatable :: n2(:),pn(:),tn(:)
    double complex :: s_1,s_2,f11,f22
    
    !!! Based on given frequency (in GHz) and permittivity 
    lambda = 3d2/freq      ! wave length (in cm)
    k      = 2d0*pi/lambda    ! wave number
    m      = dconjg(sqrt(eps))      !complex refractive index    
    
    a1 = 0d0
    b1 = 2d0*pi   !Phi from 0 to 2*pi 
    
   ! nangover2 = nang/2
    
    do i=1,nangover2
        node1(i) = a1+(b1-a1)*(nodes(i)+1.0d0)/2.0d0
    end do
    
    do i=1,nangover2
        weight1(i)=global_weight(i)*(b1-a1)/2.0d0
    end do  
    
    a2 = 0d0
    b2 = 15d0*mD
    
    do i=1,nangover2
        node2(i) = a2+(b2-a2)*(nodes(i)+1d0)/2d0
    end do
    
    do i=1,nangover2
        weight2(i)=global_weight(i)*(b2-a2)/2d0
    end do   
    
    do i=1,nangover2
        phi = node1(i)
        call TranMatrix(theta_i,theta_s,phi,Li,Ls) !待定
        do j=1,nangover2
            D = node2(j)
            
            No = 8000 
            !Lambda_MP = 4.1d0*R**(-0.21)    !(mm^-1) 
            !nD(j) =dble(No)*exp(-Lambda_MP*D)
            nD(j) = 2.18d6*exp(-4.61*D)
            
            x(j) = pi*D/lambda   !% x=ka=2*pi/lambda * a = pi*D/lambda
            nmax(j) = int(2d0+x(j)+4d0*x(j)**(1d0/3d0))
            !nmax(j) = 3

            allocate(pin(nmax(j)))!!!动态分配
            allocate(taun(nmax(j)))
            allocate(Mie_an(nmax(j)))
            allocate(Mie_bn(nmax(j)))
            allocate(n(nmax(j)))
            allocate(n2(nmax(j)))
            allocate(pn(nmax(j)))
            allocate(tn(nmax(j)))
            
            call AngFunc_GL(theta_s,theta_i,phi,nmax(j),pin,taun) !待定  数值没有问题
            call MieSC(m,x(j),nmax(j),Mie_an,Mie_bn) !待定  数值没有问题

            
            n = (/(kk,kk=1,nmax(j))/)
            n2 = (2.0d0*dble(n)+1d0)/(dble(n)*(dble(n)+1d0))
            pn = n2*pin
            tn = n2*taun


            
            s_1 = sum(Mie_an*pn+Mie_bn*tn)
            s_2 = sum(Mie_an*tn+Mie_bn*pn)
            f11 = cmplx(0d0,1d0/k)*s_1
            f22 = cmplx(0d0,1d0/k)*s_2

            
            p11(i,j) = abs(f11)**2
            p22(i,j) = abs(f22)**2
            p33(i,j) = real(f11*conjg(f22))
            p34(i,j) = -imag(f11*conjg(f22))            

            
            deallocate(tn)
            deallocate(pn)
            deallocate(n2)
            deallocate(n) 
            deallocate(Mie_bn)
            deallocate(Mie_an)
            deallocate(taun)
            deallocate(pin)          
            
        end do
        

        
        mP_11(i) = sum(weight2(1:4)*p11(i,1:4)*nD(1:4))  !%tian miao 那本书中式(2.46)！！！！！！！！！！！！！！！！！！！！！！！！！！
        mP_22(i) = sum(weight2(1:4)*p22(i,1:4)*nD(1:4))  !%！！！！！Mie phase matrix元素！！！！！！！
        mP_33(i) = sum(weight2(1:4)*p33(i,1:4)*nD(1:4))
        mP_34(i) = sum(weight2(1:4)*p34(i,1:4)*nD(1:4)) 


        
        mP(1,1) = mP_11(i); mP(2,2) = mP_22(i);  mP(3,3) = mP_33(i)!数值没有问题
        mP(3,4) = mP_34(i); mP(4,3) = -mP_34(i); mP(4,4) = mP_33(i)
        
        
        
        LPL1 = matmul(Ls,mP)  !Ls数值没有问题
        LPL = matmul(LPL1,Li)
        
        
        mP_11t(i) = LPL(1,1); mP_12t(i) = LPL(1,2); mP_13t(i) = LPL(1,3); mP_14t(i) = LPL(1,4)
        mP_21t(i) = LPL(2,1); mP_22t(i) = LPL(2,2); mP_23t(i) = LPL(2,3); mP_24t(i) = LPL(2,4)   
        mP_31t(i) = LPL(3,1); mP_32t(i) = LPL(3,2); mP_33t(i) = LPL(3,3); mP_34t(i) = LPL(3,4)
        mP_41t(i) = LPL(4,1); mP_42t(i) = LPL(4,2); mP_43t(i) = LPL(4,3); mP_44t(i) = LPL(4,4)        
        
    end do
    
    testval1(1:4) = mP_11t(1:4);testval1(5:8) = mP_22t(1:4)
    testval2(1:4) = mP_33t(1:4);testval2(5:8) = mP_44t(1:4)
    
    !print *,mP_11(1:8)
   
    
    !！！！！！！！！！！！！！！！tian miao 那本书中式(2.32)！！！！！！！！！！！！！！
    sum1 = weight1(1:4)*mP_11t(1:4) ; sum2 = weight1(1:4)*mP_12t(1:4)
    sum3 = weight1(1:4)*mP_13t(1:4) ; sum4 = weight1(1:4)*mP_14t(1:4)
    sum5 = weight1(1:4)*mP_21t(1:4) ; sum6 = weight1(1:4)*mP_22t(1:4)
    sum7 = weight1(1:4)*mP_23t(1:4) ; sum8 = weight1(1:4)*mP_24t(1:4)
    sum9 = weight1(1:4)*mP_31t(1:4) ; sum10 = weight1(1:4)*mP_32t(1:4)
    sum11 = weight1(1:4)*mP_33t(1:4); sum12 = weight1(1:4)*mP_34t(1:4)
    sum13 = weight1(1:4)*mP_41t(1:4); sum14 = weight1(1:4)*mP_42t(1:4)
    sum15 = weight1(1:4)*mP_43t(1:4); sum16 = weight1(1:4)*mP_44t(1:4)

    !sumtest = mP_11t(1:8)
    
    Mie_PM(1,1) = sum(sum1); Mie_PM(1,2) = sum(sum2) 
    Mie_PM(1,3) = sum(sum3); Mie_PM(1,4) = sum(sum4) 
    Mie_PM(2,1) = sum(sum5); Mie_PM(2,2) = sum(sum6) 
    Mie_PM(2,3) = sum(sum7); Mie_PM(2,4) = sum(sum8)
    Mie_PM(3,1) = sum(sum9); Mie_PM(3,2) = sum(sum10)
    Mie_PM(3,3) = sum(sum11); Mie_PM(3,4) = sum(sum12)
    Mie_PM(4,1) = sum(sum13); Mie_PM(4,2) = sum(sum14) 
    Mie_PM(4,3) = sum(sum15); Mie_PM(4,4) = sum(sum16)  

    !mp8 = Mie_PM
    
    return
    
    end subroutine MiePM_R_Phi3
    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!   
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    
    subroutine TranMatrix(theta_i,theta_s,phi,Li,Ls)
    use variables
    implicit none
    
    real(8),intent(in):: theta_s,theta_i,phi
    real(8),dimension(4,4),intent(out)::Li,Ls
    
    real(8) :: mu,smu,Sa1,Sa2,cos_i1,sin_i1,cos_i2,sin_i2,cos_2i1,sin_2i1,cos_2i2,sin_2i2
    
    !real(8) :: Ls11,Ls12,Ls13,Ls14,Ls21,Ls22,Ls23,Ls24
    !real(8) :: Ls31,Ls32,Ls33,Ls34,Ls41,Ls42,Ls43,Ls44
    
    !real(8) :: Li11,Li12,Li13,Li14,Li21,Li22,Li23,Li24
    !real(8) :: Li31,Li32,Li33,Li34,Li41,Li42,Li43,Li44
    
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
    
    
    subroutine MieSC(m,x,size,Mie_an,Mie_bn)
    use variables
    implicit none
    double complex :: m
    real(8) :: x
    integer :: size
    double complex :: Mie_an(size),Mie_bn(size)
    
    double complex :: z
    real(8) :: mode_z,xs
    integer :: nmax,nmx,i,j,max_z
    integer,allocatable :: n(:),ns(:)
    real(8),allocatable :: sbess1(:),sbess2(:),p1x(:),ch1x(:)
    double complex,allocatable :: shank1(:),gs1x(:),dnx(:),dn(:),da(:),db(:)

    !m = 2.2166
    !x = 0.0937
    
    z = m*x
    mode_z = abs(z)
    nmax = int(2d0+x+4d0*x**(1d0/3d0))+1
    !nmax = 3
    max_z = max(nmax,int(mode_z))
    nmx = int(max_z+16)
    
    allocate(n(nmax))
    allocate(ns(nmax))
    allocate(sbess1(nmax))
    allocate(sbess2(nmax))
    allocate(shank1(nmax))
    allocate(p1x(nmax))
    allocate(ch1x(nmax))
    allocate(gs1x(nmax))
    allocate(dnx(nmx))
    allocate(dn(nmax))
    allocate(da(nmax))
    allocate(db(nmax))
    
    n = (/(i, i=1,nmax)/)  !两对括号都不能省略
    ns = n + 0.5  !此处有待商榷
    
    xs = sqrt(0.5d0*pi/x)
    
    sbess1 = xs*bessel_jn(n,x)!待定
    sbess2 = xs*bessel_yn(n,x)

    
    shank1 = cmplx(sbess1,sbess2)
    
    p1x(1) = sin(x)/x
    p1x(2:nmax) = sbess1(1:nmax-1)
    ch1x(1) = -cos(x)/x
    ch1x(2:nmax) = sbess2(1:nmax-1)
    
    gs1x = cmplx(p1x,ch1x)
    
    dnx(nmx) = cmplx(0d0,0d0)
    
    do j=nmx,2,-1
        dnx(j-1) = dble(j)/z-1/(dnx(j)+dble(j)/z)
    end do
    
    dn = dnx(1:nmax)
    da = dn*m+n/x
    db = dn/m+n/x
    


    if(nmax <= size)  then
       Mie_an(1:nmax)=(db*sbess1-p1x)/(db*shank1-gs1x)
       Mie_bn(1:nmax)=(da*sbess1-p1x)/(da*shank1-gs1x)
       Mie_an(nmax+1:size) = 0
    else
       Mie_an(1:size)=(db(1:size)*sbess1(1:size)-p1x(1:size))/(db(1:size)*shank1(1:size)-gs1x(1:size))
       Mie_bn(1:size)=(da(1:size)*sbess1(1:size)-p1x(1:size))/(da(1:size)*shank1(1:size)-gs1x(1:size))
    end if
    
    deallocate(db) 
    deallocate(da)
    deallocate(dn)
    deallocate(dnx)
    deallocate(gs1x)
    deallocate(ch1x)
    deallocate(p1x)
    deallocate(shank1)
    deallocate(sbess2)
    deallocate(sbess1)
    deallocate(ns)
    deallocate(n) 

    !testval1(1:size) = real(Mie_an)
    !testval2(1:size) = imag(Mie_an)

    
    !print *, "miesc successfully"
    
    return 
    end subroutine MieSC

