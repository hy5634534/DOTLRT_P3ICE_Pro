!this subroutine is used to calculate the extinction, absorbtion , Asymmetry factor g of one lelve cloud
!only calculate the snow and graupel here
!calculate theory Method:Mie
!input: 
!   freq:frequency, unit:GHz
!   temp:temperature: unit:K
!   phase:4:snow,5:graupel
!output:
!   abs:absortion efficiency factor, unti:Np/km
!   sca: scattering effciency factor, unit:Np/km
!   g:Asymmetry factor,Mie phase matrix dont neeed, So initial g=0 here,this dont influence anything
!added by hqz,2022.11.8

subroutine cld_ext_abs_g_Mie(freq,temp,density,phase,abs,sca,g)
    use variables, only : pi,nodes,global_weight,nangover2,max_num_angles,alpha_snow_Mie,beta_snow_Mie,&
    alpha_graupel_Mie,beta_graupel_Mie
    implicit none
    real(8) ,intent(in) :: freq,temp,density
    integer ,intent(in) :: phase
    real(8) ,intent(out) :: abs,sca,g
    DOUBLE COMPLEX :: epsil,depsil_dt,ref_cpl
    real(8) :: x,D_weight(max_num_angles),lamda
    real(8) :: alpha_mie,beta_mie
    integer :: node_i

    integer,parameter :: D_num=46
    real(8),dimension(D_num) :: D_node,ND,fext,fsca,fabs,qsca,qabs

    !initial the var
    sca=0d0;abs=0d0;g=0d0;
    if(density==0d0)then 
        return
    end if

    !set the trap integral node
    D_node=(/10,30,60,100,130,160,200,230,260,300,330,360,400,450,500,600,700,800,900,1100,&
    1300,1400,1600,2000,2200,2500,3000,3300,3700,4300,4900,5600,6500,7400,8500,9800,11000,12000,&
    13000,14000,15000,16000,17000,18000,19000,20000/)

    !calculate the lamda
    lamda = 3d5/freq      ! wave length (in um),background meduim is air, refractive index appriximate to be 1

    !calculate the alpha and beta of sphere
    if(phase==4)then 
        alpha_mie=alpha_snow_Mie
        beta_mie=beta_snow_Mie
    else if(phase==5)then
        alpha_mie=alpha_graupel_Mie
        beta_mie=beta_graupel_Mie
    else 
        return
    end if
    
    !calculate the complex permittivity
    call h2omixeddiel_d(freq,temp,phase,epsil,depsil_dt)
    !calculate the complex refractive index
    ref_cpl=sqrt(epsil)
    
    do node_i=1,D_num
        !call Mie subroutine to calculate qext, qabs(unit in m^2), g
        x=pi*D_node(node_i)/lamda     !x:size parameter,D_node shoulde in um
        !it is extinction efficiency factor in bhmie's output 
        call BHMIE(x,ref_cpl,2,fext(node_i),fsca(node_i),g) 
        call psd_field07(density,alpha_mie,beta_mie,temp,D_node(node_i),ND(node_i))
    end do

    !calculate the qabs
    fabs=fext-fsca
    where(fabs<0)fabs=0
    !transfer the efficient factor to section(unit:m^2)
    qabs=fabs*(pi/4*(1d-6*D_node)**2)
    qsca=fsca*(pi/4*(1d-6*D_node)**2)
    !gaussi integral
    ND=ND*1d-6    !m^-3m^-1 ---> m^-3um^-1  
    call trap_integral(D_node,qabs*ND,D_num,abs)
    call trap_integral(D_node,qsca*ND,D_num,sca)
    abs=abs*1d3   !unit transfer:Np/m -> NP/km
    sca=sca*1d3
    ! abs=1d3*sum(D_weight*qabs*ND);   !unit:NP/km
    ! sca=1d3*sum(D_weight*qsca*ND);   !unti:Np/km
    
end subroutine cld_ext_abs_g_Mie

! ----------------------------------------use field 07 psd start----------------------------------------------------------------
! subroutine cld_ext_abs_g_Mie(freq,temp,density,phase,abs,sca,g)
!     use variables, only : pi,nodes,global_weight,nangover2,max_num_angles,alpha_snow_Mie,beta_snow_Mie,&
!     alpha_graupel_Mie,beta_graupel_Mie
!     implicit none
!     real(8) ,intent(in) :: freq,temp,density
!     integer ,intent(in) :: phase
!     real(8) ,intent(out) :: abs,sca,g
!     DOUBLE COMPLEX :: epsil,depsil_dt,ref_cpl
!     real(8) :: x,D_weight(max_num_angles),lamda
!     real(8) :: alpha_mie,beta_mie
!     integer :: node_i

!     integer,parameter :: D_num=46
!     real(8),dimension(D_num) :: D_node,ND,fext,fsca,fabs,qsca,qabs

!     !initial the var
!     sca=0d0;abs=0d0;g=0d0;
!     if(density==0d0)then 
!         return
!     end if

!     !set the trap integral node
!     D_node=(/10,30,60,100,130,160,200,230,260,300,330,360,400,450,500,600,700,800,900,1100,&
!     1300,1400,1600,2000,2200,2500,3000,3300,3700,4300,4900,5600,6500,7400,8500,9800,11000,12000,&
!     13000,14000,15000,16000,17000,18000,19000,20000/)

!     !calculate the lamda
!     lamda = 3d5/freq      ! wave length (in um),background meduim is air, refractive index appriximate to be 1

!     !calculate the alpha and beta of sphere
!     if(phase==4)then 
!         alpha_mie=alpha_snow_Mie
!         beta_mie=beta_snow_Mie
!     else if(phase==5)then
!         alpha_mie=alpha_graupel_Mie
!         beta_mie=beta_graupel_Mie
!     else 
!         return
!     end if
    
!     !calculate the complex permittivity
!     call h2omixeddiel_d(freq,temp,phase,epsil,depsil_dt)
!     !calculate the complex refractive index
!     ref_cpl=sqrt(epsil)
    
!     do node_i=1,D_num
!         !call Mie subroutine to calculate qext, qabs(unit in m^2), g
!         x=pi*D_node(node_i)/lamda     !x:size parameter,D_node shoulde in um
!         !it is extinction efficiency factor in bhmie's output 
!         call BHMIE(x,ref_cpl,2,fext(node_i),fsca(node_i),g) 
!         call psd_field07(density,alpha_mie,beta_mie,temp,D_node(node_i),ND(node_i))
!     end do

!     !calculate the qabs
!     fabs=fext-fsca
!     where(fabs<0)fabs=0
!     !transfer the efficient factor to section(unit:m^2)
!     qabs=fabs*(pi/4*(1d-6*D_node)**2)
!     qsca=fsca*(pi/4*(1d-6*D_node)**2)
!     !gaussi integral
!     ND=ND*1d-6    !m^-3m^-1 ---> m^-3um^-1  
!     call trap_integral(D_node,qabs*ND,D_num,abs)
!     call trap_integral(D_node,qsca*ND,D_num,sca)
!     abs=abs*1d3   !unit transfer:Np/m -> NP/km
!     sca=sca*1d3
!     ! abs=1d3*sum(D_weight*qabs*ND);   !unit:NP/km
!     ! sca=1d3*sum(D_weight*qsca*ND);   !unti:Np/km
    
! end subroutine cld_ext_abs_g_Mie
! ----------------------------------------use field 07 psd start----------------------------------------------------------------