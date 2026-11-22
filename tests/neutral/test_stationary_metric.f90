program test_stationary_metric
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan,ieee_positive_inf
  use precision_mod, only: wp
  use stationary_metric_mod, only: stationary_point, prepare_stationary_point, stationary_response, linearized_ricci
  use neutral_result_mod, only: NEUTRAL_OK, NEUTRAL_BAD_INPUT,NEUTRAL_LINEAR_FAILURE
  use test_utils, only: assert_true, assert_near, max_or_nan, test_summary
  implicit none
  type(stationary_point) :: point
  real(wp) :: r, mu, sn, cot, potentials(4,6), field(6), zero(6), huu, tr, f, Omega,eta,euler_residual
  complex(wp) :: h(4,4), dh(4,4,4), ddh(4,4,4,4), ricci(4,4), expected(4,4)
  complex(wp) :: grad(4), hess(4,4), equations(4,4), velocity(4)
  complex(wp) :: velocity_gradient(4,2),plus(4),minus(4)
  complex(wp), parameter :: ii=(0._wp,1._wp)
  integer :: m, a,b,c,d,status
  real(wp) :: L_field(6)
  real(wp) :: full_fields(6,6)

  r=1.3_wp; mu=0.37_wp; sn=sqrt(1._wp-mu**2); cot=mu/sn; Omega=0.08_wp
  potentials=0._wp; zero=0._wp
  do m=2,5
    call prepare_stationary_point(r,mu,potentials,Omega,m,0._wp,0._wp,0._wp,point,status)
    call assert_true('flat vacuum metric accepted',status==NEUTRAL_OK)
    call assert_near('inverse metric',0._wp,max_or_nan([abs(matmul(point%g,point%gi)- &
      reshape([1._wp,0._wp,0._wp,0._wp,0._wp,1._wp,0._wp,0._wp, &
      0._wp,0._wp,1._wp,0._wp,0._wp,0._wp,0._wp,1._wp],[4,4]))]),1.e-14_wp)
    f=r**m*sn**m
    field=[f,m*f/r,m*cot*f,m*(m-1)*f/r**2,m*m*cot*f/r,(m*m*cot**2-m/sn**2)*f]
    ! A harmonic Newtonian potential is vacuum in all components, not just tt.
    call stationary_response(point,m,[0._wp,0._wp,0._wp],field,zero,equations,velocity,huu,tr,status)
    call assert_true('vacuum response accepted',status==NEUTRAL_OK)
    call assert_near('harmonic Newtonian perturbation',0._wp,max_or_nan([abs(equations)])/f,1.e-11_wp)
    call check_conformal_identity()
    ! Fluid normalization and gauge73+88 contractions on a rotating background.
    potentials(4,1)=0.01_wp
    call prepare_stationary_point(r,mu,potentials,Omega,m,0.02_wp,0.001_wp,0.1_wp,point,status)
    call assert_true('fluid point accepted',status==NEUTRAL_OK)
    call stationary_response(point,m,[f,field(2),field(3)],field,zero,equations,velocity,huu,tr,status, &
      field(4:6),velocity_gradient,euler_residual)
    call assert_true('fluid response accepted',status==NEUTRAL_OK)
    call assert_near('velocity normalization',0._wp,abs(sum(point%uc*velocity)+0.5_wp*huu)/f,1.e-12_wp)
    call assert_near('gauge73+88 H',-2._wp*f*(1._wp+2._wp*point%g(4,4)*(Omega-0.01_wp)**2*point%u(1)**2),huu,1.e-11_wp)
    call assert_near('gauge73+88 trace',-4._wp*f,tr,1.e-11_wp)
    call assert_near('scaled Euler residual',0._wp,euler_residual,1.e-12_wp)
    eta=1.e-5_wp
    call sample_velocity(r+eta,acos(mu),m,plus)
    call sample_velocity(r-eta,acos(mu),m,minus)
    call assert_near('radial velocity derivative',0._wp,norm2(abs((plus-minus)/(2._wp*eta)- &
      velocity_gradient(:,1)))/norm2(abs(velocity_gradient(:,1))),2.e-7_wp)
    call sample_velocity(r,acos(mu)+eta,m,plus)
    call sample_velocity(r,acos(mu)-eta,m,minus)
    call assert_near('theta velocity derivative',0._wp,norm2(abs((plus-minus)/(2._wp*eta)- &
      velocity_gradient(:,2)))/norm2(abs(velocity_gradient(:,2))),2.e-7_wp)
    potentials=0._wp
  end do
  m=3
  call sample_fields(r,acos(mu),m,potentials,field,L_field)
  call prepare_stationary_point(r,mu,potentials,Omega,m,0.02_wp,0.001_wp,0.1_wp,point,status)
  call assert_true('nonconstant background accepted',status==NEUTRAL_OK)
  f=field(1)
  call check_conformal_identity()
  call stationary_response(point,m,field(1:3),field,L_field,equations,velocity,huu,tr,status, &
    field(4:6),velocity_gradient,euler_residual)
  call assert_true('nonzero L response accepted',status==NEUTRAL_OK)
  call assert_near('nonconstant scaled Euler residual',0._wp,euler_residual,1.e-12_wp)
  call sample_velocity(r+eta,acos(mu),m,plus,.true.)
  call sample_velocity(r-eta,acos(mu),m,minus,.true.)
  call assert_near('nonconstant radial velocity derivative',0._wp,norm2(abs((plus-minus)/(2._wp*eta)- &
    velocity_gradient(:,1)))/norm2(abs(velocity_gradient(:,1))),2.e-7_wp)
  call sample_velocity(r,acos(mu)+eta,m,plus,.true.)
  call sample_velocity(r,acos(mu)-eta,m,minus,.true.)
  call assert_near('nonconstant theta velocity derivative',0._wp,norm2(abs((plus-minus)/(2._wp*eta)- &
    velocity_gradient(:,2)))/norm2(abs(velocity_gradient(:,2))),2.e-7_wp)
  do m=2,5
    call sample_fields(r,acos(mu),m,potentials,field,L_field,full_fields)
    call prepare_stationary_point(r,mu,potentials,Omega,m,0.02_wp,0.001_wp,0.1_wp,point,status)
    call stationary_response(point,m,field(1:3),field,L_field,equations,velocity,huu,tr,status, &
      field(4:6),velocity_gradient,euler_residual,full_fields=full_fields)
    call assert_true('full Euler gradient accepted',status==NEUTRAL_OK)
    call sample_velocity(r+eta,acos(mu),m,plus,.true.,.true.)
    call sample_velocity(r-eta,acos(mu),m,minus,.true.,.true.)
    call assert_near('full radial velocity derivative',0._wp,norm2(abs((plus-minus)/(2._wp*eta)- &
      velocity_gradient(:,1)))/norm2(abs(velocity_gradient(:,1))),2.e-7_wp)
    call sample_velocity(r,acos(mu)+eta,m,plus,.true.,.true.)
    call sample_velocity(r,acos(mu)-eta,m,minus,.true.,.true.)
    call assert_near('full theta velocity derivative',0._wp,norm2(abs((plus-minus)/(2._wp*eta)- &
      velocity_gradient(:,2)))/norm2(abs(velocity_gradient(:,2))),2.e-7_wp)
  end do
  potentials=0._wp
  call prepare_stationary_point(0._wp,mu,potentials,Omega,3,0._wp,0._wp,0._wp,point,status)
  call assert_true('coordinate centre refused',status==NEUTRAL_BAD_INPUT)
  call prepare_stationary_point(r,1._wp,potentials,Omega,3,0._wp,0._wp,0._wp,point,status)
  call assert_true('coordinate axis refused',status==NEUTRAL_BAD_INPUT)
  call prepare_stationary_point(r,mu,potentials,0._wp,3,0._wp,0._wp,0._wp,point,status)
  call assert_true('zero spin refused',status==NEUTRAL_BAD_INPUT)
  call prepare_stationary_point(r,mu,potentials,Omega,3,-1._wp,0._wp,0._wp,point,status)
  call assert_true('negative density refused',status==NEUTRAL_BAD_INPUT)
  call prepare_stationary_point(r,mu,potentials,Omega,3,0.02_wp,0.001_wp,0._wp,point,status)
  call assert_true('zero fluid sound speed refused',status==NEUTRAL_BAD_INPUT)
  call prepare_stationary_point(r,mu,potentials,Omega,3,0.02_wp,0.001_wp,-0.1_wp,point,status)
  call assert_true('negative sound speed refused',status==NEUTRAL_BAD_INPUT)
  ! Finite potentials whose geometry overflows give a partly NaN Euler matrix, which maxval would not see.
  potentials(3,1)=400._wp
  call prepare_stationary_point(0.6_wp,0.3_wp,potentials,Omega,3,0.02_wp,0.001_wp,0.1_wp,point,status)
  call assert_true('overflowed Euler matrix refused',status/=NEUTRAL_OK)
  potentials=0._wp
  call prepare_stationary_point(r,mu,potentials,Omega,3,0.02_wp,0.001_wp,0.1_wp,point,status)
  call stationary_response(point,4,zero(1:3),zero,zero,equations,velocity,huu,tr,status)
  call assert_true('mismatched Fourier mode refused',status==NEUTRAL_BAD_INPUT)
  call stationary_response(point,3,zero(1:3),zero,zero,equations,velocity,huu,tr,status,velocity_gradient=velocity_gradient)
  call assert_true('missing U second derivatives refused',status==NEUTRAL_BAD_INPUT)
  field=zero; field(1)=ieee_value(0._wp,ieee_positive_inf)
  call stationary_response(point,3,zero(1:3),field,zero,equations,velocity,huu,tr,status)
  call assert_true('infinite response field refused',status==NEUTRAL_BAD_INPUT)
  call prepare_stationary_point(r,mu,potentials,1.e-9_wp,2,0.02_wp,0.001_wp,0.1_wp,point,status)
  call assert_true('Newtonian m2 resonant inversion refused',status==NEUTRAL_LINEAR_FAILURE)
  potentials(1,1)=ieee_value(0._wp,ieee_quiet_nan)
  call prepare_stationary_point(r,mu,potentials,Omega,3,0._wp,0._wp,0._wp,point,status)
  call assert_true('nonfinite metric refused',status==NEUTRAL_BAD_INPUT)
  call check_six_field_reference()
  call test_summary('test_stationary_metric')
contains
  subroutine check_six_field_reference()
    real(wp) :: fields(6,6), trial(6), q(4,6), header(7), reference(2,10), error, worst
    real(wp) :: hh, tt, er
    complex(wp) :: eq(4,4), v(4), vg(4,2), ref
    type(stationary_point) :: sample
    integer, parameter :: first(10)=[1,1,1,1,2,2,2,3,3,4], second(10)=[1,2,3,4,2,3,4,3,4,4]
    integer :: unit, cases, item, component, mode, info, ios

    open(newunit=unit,file='tests/neutral/six_field_points.dat',status='old',action='read',iostat=ios)
    call assert_true('six-field Wolfram reference opened',ios==0)
    if (ios/=0) return
    read(unit,*) cases
    call assert_true('six-field reference covers five points per m',cases==20)
    worst=0._wp
    do item=1,cases
      read(unit,*,iostat=ios) header,q,fields,trial,reference
      call assert_true('six-field reference row read',ios==0)
      if (ios/=0) exit
      mode=nint(header(1))
      call prepare_stationary_point(header(2),header(3),q,header(4),mode,header(5),header(6),header(7),sample,info)
      call assert_true('six-field reference point accepted',info==NEUTRAL_OK)
      if (info/=NEUTRAL_OK) cycle
      call stationary_response(sample,mode,trial(1:3),fields(:,1),fields(:,4),eq,v,hh,tt,info, &
        delta_U_second=trial(4:6),velocity_gradient=vg,euler_residual=er,full_fields=fields)
      call assert_true('six-field reference response accepted',info==NEUTRAL_OK)
      call assert_near('six-field scaled Euler residual',0._wp,er,1.e-12_wp)
      do component=1,10
        ref=cmplx(reference(1,component),reference(2,component),wp)
        ! Relative1e-10 with absolute1e-12 floor for O(1) field amplitudes.
        error=abs(eq(first(component),second(component))-ref)/max(abs(ref),0.01_wp)
        worst=max_or_nan([worst,error])
      end do
      if (header(5)+header(6)>0._wp) then
        call assert_near('six-field normalization',0._wp,abs(sum(sample%uc*v)+0.5_wp*hh)/max(1._wp,abs(hh)),1.e-12_wp)
      end if
    end do
    close(unit)
    print '(a,es24.16)','six-field pointwise maximum relative difference (absolute floor1e-12): ',worst
    call assert_near('six-field ten-component Wolfram identity',0._wp,worst,1.e-10_wp)
    fields=0._wp; fields(1,5)=ieee_value(0._wp,ieee_quiet_nan)
    call stationary_response(point,3,zero(1:3),zero,zero,eq,v,hh,tt,info,full_fields=fields)
    call assert_true('six-field nonfinite new amplitude refused',info==NEUTRAL_BAD_INPUT)
  end subroutine check_six_field_reference

  subroutine check_conformal_identity()
    ! Independent conformal identity in four dimensions: dR=-2 Hess(f)-g Box(f).
    grad=[(0._wp,0._wp),cmplx(field(2),0._wp,wp),cmplx(field(3),0._wp,wp),ii*m*f]
    hess=0._wp
    hess(2,2)=field(4); hess(2,3)=field(5); hess(3,2)=field(5); hess(3,3)=field(6)
    hess(:,4)=ii*m*grad; hess(4,:)=hess(:,4); hess(4,4)=-m*m*f
    do a=1,4
      do b=1,4
        expected(a,b)=-2._wp*(hess(a,b)-sum(point%connection(:,a,b)*grad))
        h(a,b)=2._wp*f*point%g(a,b)
        do c=1,4
          dh(a,b,c)=2._wp*(grad(c)*point%g(a,b)+f*point%dg(a,b,c))
          do d=1,4
            ddh(a,b,c,d)=2._wp*(hess(c,d)*point%g(a,b)+grad(c)*point%dg(a,b,d)+ &
              grad(d)*point%dg(a,b,c)+f*point%ddg(a,b,c,d))
          end do
        end do
      end do
    end do
    call linearized_ricci(point,h,dh,ddh,ricci)
    do a=1,4
      do b=1,4
        do c=1,4
          do d=1,4
            expected(a,b)=expected(a,b)-point%g(a,b)*point%gi(c,d)* &
              (hess(c,d)-sum(point%connection(:,c,d)*grad))
          end do
        end do
      end do
    end do
    call assert_near('conformal Ricci identity',0._wp,max_or_nan([abs(ricci-expected)])/f,2.e-11_wp)
  end subroutine check_conformal_identity

  subroutine sample_velocity(rr,theta,m,v,varying,six_field)
    real(wp), intent(in) :: rr,theta
    integer, intent(in) :: m
    complex(wp), intent(out) :: v(4)
    logical, intent(in), optional :: varying
    logical, intent(in), optional :: six_field
    type(stationary_point) :: sample
    real(wp) :: q(4,6),h(6),ll(6),hh,tt,ff,ct
    real(wp) :: fields(6,6)
    integer :: info
    q=0._wp; q(4,1)=0.01_wp
    ff=rr**m*sin(theta)**m; ct=cos(theta)/sin(theta)
    h=[ff,m*ff/rr,m*ct*ff,m*(m-1)*ff/rr**2,m*m*ct*ff/rr,(m*m*ct**2-m/sin(theta)**2)*ff]
    ll=0._wp
    if (present(varying)) then
      if (varying) call sample_fields(rr,theta,m,q,h,ll)
    end if
    call prepare_stationary_point(rr,cos(theta),q,Omega,m,0.02_wp,0.001_wp,0.1_wp,sample,info)
    if (info/=NEUTRAL_OK) error stop 'sample point refused'
    if (present(six_field)) then
      call sample_fields(rr,theta,m,q,h,ll,fields)
      call stationary_response(sample,m,h(1:3),h,ll,equations,v,hh,tt,info,full_fields=fields)
    else
      call stationary_response(sample,m,h(1:3),h,ll,equations,v,hh,tt,info)
    end if
    if (info/=NEUTRAL_OK) error stop 'sample response refused'
  end subroutine sample_velocity

  subroutine sample_fields(rr,theta,m,q,h,ll,fields)
    real(wp), intent(in) :: rr,theta
    integer, intent(in) :: m
    real(wp), intent(out) :: q(4,6),h(6),ll(6)
    real(wp), intent(out), optional :: fields(6,6)
    real(wp), parameter :: aa(4)=[0.02_wp,-0.01_wp,0.01_wp,0.002_wp]
    real(wp), parameter :: bb(4)=[0.005_wp,0.003_wp,0.004_wp,0.0008_wp]
    real(wp) :: x,sn,ff,ct
    x=cos(theta); sn=sin(theta); ct=x/sn
    q(:,1)=rr**2*(aa+bb*x*x); q(4,1)=q(4,1)+0.01_wp
    q(:,2)=2._wp*rr*(aa+bb*x*x); q(:,3)=-2._wp*bb*rr**2*x*sn
    q(:,4)=2._wp*(aa+bb*x*x); q(:,5)=-4._wp*bb*rr*x*sn
    q(:,6)=2._wp*bb*rr**2*(1._wp-2._wp*x*x)
    ff=rr**m*sn**m
    h=[ff,m*ff/rr,m*ct*ff,m*(m-1)*ff/rr**2,m*m*ct*ff/rr,(m*m*ct**2-m/sn**2)*ff]
    ff=0.03_wp*rr**(m+1)*sn**m
    ll=[ff,(m+1)*ff/rr,m*ct*ff,m*(m+1)*ff/rr**2,m*(m+1)*ct*ff/rr,(m*m*ct**2-m/sn**2)*ff]
    if (present(fields)) then
      fields(:,1)=h; fields(:,2)=0.3_wp*h; fields(:,3)=-0.7_wp*h
      fields(:,4)=ll; fields(:,5)=0.05_wp*ll; fields(:,6)=-0.2_wp*ll
    end if
  end subroutine sample_fields
end program test_stationary_metric
