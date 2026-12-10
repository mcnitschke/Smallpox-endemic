! Uses mathematically exact binomial, multinomial and Poisson distributions,
!
! Input files: Q.txt (m x m), Area.txt (m values), Populations.txt (m values),
!              Coord.txt (m x 2, longitude then latitude), Pref.txt (m values).
! The Area.txt value count defines m. Files are headerless, numeric ASCII;
! Q and Coord have one patch per row. Vectors can be rows or columns.
! Compile: gfortran -O3 -march=native -fopenmp -fwrapv -ffree-line-length-none End_fortran_text.f90 -o End_fortran_text
! Run:     ./End_fortran_text Q.txt Area.txt Populations.txt Coord.txt Pref.txt 10 25000 10 20261012 scalar
!          file1 file2 file3 file4 file5 [NR L threads seed tau_mode]
! Per-realisation .bin files are created temporarily, then archived losslessly
! into a single realisations.tar.gz file. Original .bin structure is retained
! inside the archive for compatibility with earlier results.
!
! CAUTION: 'scalar' and 'column' reflect two different uploaded/library
! versions of MATLAB adaptive_tau. They are NOT equivalent models.
module ndr_port
  use, intrinsic :: iso_fortran_env, only: real64, real32, int32, int64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: initialise_model, run_realisation, m, qnew, mu, area, populations
  integer :: m = 0
  real(real64), allocatable :: qnew(:,:), mu(:), area(:), populations(:)
  integer, allocatable :: dest_id(:,:), ndest(:)
  real(real64), allocatable :: dest_cond(:,:)
  real(real64), parameter :: pi = 3.1415926535897932384626433832795_real64
  real(real64), parameter :: beta=0.334_real64, delta=0.6_real64
  ! Gamma-distributed latent and infectious waiting times.
  ! Latent: shape 40, mean 11.6 days, variance 11.6**2/40 = 3.364 days**2.
  ! Infectious: shape 18, mean 18.49 days.
  ! Convert continuous Gamma waiting times into daily exit hazards by
  ! rounding to the nearest whole day (rather than taking the ceiling).
  ! This preserves the specified mean durations in the daily simulation.
  integer, parameter :: shape_e=40, shape_i=18
  real(real64), parameter :: mean_e=11.6_real64, mean_i=18.49_real64
  real(real64), parameter :: scale_e=mean_e/real(shape_e,real64)
  real(real64), parameter :: scale_i=mean_i/real(shape_i,real64)
  ! Force exit from the last cohort; omitted Gamma tail is below 1e-10.
  integer, parameter :: max_e_age=28, max_i_age=61
  real(real64), parameter :: rho=0.2_real64, natural_rate=0.0001096_real64
  real(real64), parameter :: p_natural=1.0_real64-exp(-natural_rate)
  real(real64), parameter :: eps_tau=0.03_real64
contains
  subroutine die(msg)
    character(*), intent(in) :: msg
    write(*,'(a)') 'ERROR: '//msg
    error stop 1
  end subroutine

  ! Number of numeric entries in the area vector determines patch count.
  ! This accepts either a column or a row vector (or whitespace-separated lines).
  integer function count_values(filename) result(n)
    character(*), intent(in) :: filename
    integer :: u, ios, a, b, l
    character(len=262144) :: line
    real(real64) :: value
    n=0
    open(newunit=u,file=filename,status='old',action='read',form='formatted',iostat=ios)
    if (ios/=0) call die('Cannot open '//filename)
    do
      read(u,'(A)',iostat=ios) line
      if (ios<0) exit
      if (ios/=0) call die('Problem reading '//filename)
      l=len_trim(line)
      a=1
      do while (a<=l)
        if (line(a:a)==' ' .or. line(a:a)==achar(9) .or. line(a:a)==',') then
          a=a+1
          cycle
        end if
        b=a
        do while (b<=l)
          if (line(b:b)==' ' .or. line(b:b)==achar(9) .or. line(b:b)==',') exit
          b=b+1
        end do
        read(line(a:b-1),*,iostat=ios) value
        if (ios/=0) call die('Non-numeric entry in '//filename)
        if (.not.ieee_is_finite(value)) call die('Non-finite entry in '//filename)
        n=n+1
        a=b
      end do
    end do
    close(u)
  end function

  subroutine read_vector(filename,values)
    character(*),intent(in) :: filename
    real(real64),intent(out) :: values(:)
    integer :: u,ios
    open(newunit=u,file=filename,status='old',action='read',form='formatted',iostat=ios)
    if (ios/=0) call die('Cannot open '//filename)
    read(u,*,iostat=ios) values
    if (ios/=0) call die('Missing or invalid values in '//filename)
    close(u)
    if (.not.all(ieee_is_finite(values))) call die('Non-finite values in '//filename)
  end subroutine

  subroutine read_matrix(filename,values)
    character(*),intent(in) :: filename
    real(real64),intent(out) :: values(:,:)
    integer :: u,ios,i
    character(len=262144) :: line
    open(newunit=u,file=filename,status='old',action='read',form='formatted',iostat=ios)
    if (ios/=0) call die('Cannot open '//filename)
    do i=1,size(values,1)
      read(u,'(A)',iostat=ios) line
      if (ios/=0) call die('Missing row in '//filename)
      read(line,*,iostat=ios) values(i,:)
      if (ios/=0) call die('Invalid row in '//filename)
    end do
    close(u)
    if (.not.all(ieee_is_finite(values))) call die('Non-finite values in '//filename)
  end subroutine

  subroutine initialise_model(qfile,areafile,popfile,coordfile,preffile)
    character(*), intent(in) :: qfile,areafile,popfile,coordfile,preffile
    integer :: i, j, k
    real(real64), allocatable :: q(:,:), coord(:,:), pref(:)
    real(real64) :: d, w, sumq, numerator, row_total, fht, fhc, tail
    m=count_values(areafile)
    if (m<1) call die('Area input has no numeric values')
    allocate(q(m,m),area(m),populations(m),coord(m,2),pref(m))
    call read_matrix(qfile,q)
    call read_vector(areafile,area)
    call read_vector(popfile,populations)
    call read_matrix(coordfile,coord)
    call read_vector(preffile,pref)
    if (any(area<=0.0_real64) .or. any(populations<=0.0_real64)) &
       call die('Area and population values must be positive')
    if (any(q<0.0_real64) .or. any(pref<0.0_real64)) call die('Invalid negative Q or Pref')
    allocate(qnew(m,m),mu(m),dest_id(m,m),dest_cond(m,m),ndest(m))
    ! DistanceDecayZ: distance-decay scaled adjacent movements, and epsilon
    ! preference-weighted long-distance movements where Q(i,j) <= 0, j/=i.
    do i=1,m
       sumq=sum(q(i,:))
       if (sumq<=0.0_real64) call die('A row of raw Q has zero total: MATLAB MoveScale undefined')
       numerator=0.0_real64
       do j=1,m
          d=haversine(coord(i,2),coord(i,1),coord(j,2),coord(j,1))
          w=exp(-0.0160_real64*d)
          numerator=numerator+q(i,j)*w
          qnew(i,j)=q(i,j)*w
          if (q(i,j)<=0.0_real64 .and. i/=j) qnew(i,j)=qnew(i,j)+0.01_real64*pref(j)*w
       end do
       row_total=sum(qnew(i,:))
       if (row_total<=0.0_real64) call die('Distance-decay row has zero destination weight')
       qnew(i,:)=qnew(i,:)/row_total
       fht=((0.25_real64*(populations(i)/6.0_real64))**0.75_real64)/populations(i)
       fhc=((0.8_real64 *(populations(i)/6.0_real64))**0.75_real64)/populations(i)
       mu(i)=(8.0_real64/365.0_real64*fht+1.0_real64/730.0_real64*fhc)*(numerator/sumq)
       if (mu(i)<0.0_real64 .or. mu(i)>1.0_real64) call die('A movement binomial probability is outside [0,1]')
       ! List of nonzero destinations, and conditional binomial probabilities.
       ! The final nonzero category receives all remaining movers.
       ndest(i)=0
       do j=1,m
         if (qnew(i,j)<=0.0_real64) cycle
         ndest(i)=ndest(i)+1
         dest_id(ndest(i),i)=j
       end do
       tail=1.0_real64
       do k=1,ndest(i)
         j=dest_id(k,i)
         if (k==ndest(i)) then
           dest_cond(k,i)=1.0_real64
         else
           dest_cond(k,i)=min(1.0_real64,max(0.0_real64,qnew(i,j)/tail))
         end if
         tail=tail-qnew(i,j)
       end do
    end do
  end subroutine

  real(real64) function haversine(lat1,lon1,lat2,lon2) result(d)
    real(real64), intent(in) :: lat1,lon1,lat2,lon2
    real(real64) :: a, x, y
    x=(lat2-lat1)*pi/180.0_real64
    y=(lon2-lon1)*pi/180.0_real64
    a=sin(x/2)**2+cos(lat1*pi/180.0_real64)*cos(lat2*pi/180.0_real64)*sin(y/2)**2
    a=max(0.0_real64,min(1.0_real64,a))
    d=6371.0_real64*2.0_real64*atan2(sqrt(a),sqrt(1.0_real64-a))
  end function

  ! Fortran intrinsic generator: independent reproducible per-realisation seed
  ! on gfortran, but not the MATLAB mrg32k3a/substream sequence.
  subroutine seed_rng(base,realisation)
    integer(int64),intent(in) :: base
    integer,intent(in) :: realisation
    integer,allocatable :: s(:)
    integer :: n,i
    integer(int64) :: z
    call random_seed(size=n)
    allocate(s(n))
    z=modulo(base+104729_int64*int(realisation,int64),2147483647_int64)
    do i=1,n
      z=modulo(16807_int64*max(1_int64,z),2147483647_int64)
      s(i)=int(z)
    end do
    call random_seed(put=s)
  end subroutine

  real(real64) function uniform_open() result(u)
    call random_number(u)
    if (u<=0.0_real64) u=tiny(1.0_real64)
    if (u>=1.0_real64) u=nearest(1.0_real64,-1.0_real64)
  end function

  real(real64) function normal_draw() result(v)
    real(real64) :: u1,u2
    u1=uniform_open()
    u2=uniform_open()
    v=sqrt(-2.0_real64*log(u1))*cos(2.0_real64*pi*u2)
  end function

  recursive real(real64) function gamma_draw(shape) result(x)
    real(real64),intent(in) :: shape
    real(real64) :: d,c,z,v,u
    if (shape<=0.0_real64) call die('Gamma shape must be positive')
    if (shape<1.0_real64) then
      x=gamma_draw(shape+1.0_real64)*uniform_open()**(1.0_real64/shape)
      return
    end if
    ! Marsaglia-Tsang method for a Gamma(shape,scale=1) variate.
    d=shape-1.0_real64/3.0_real64
    c=1.0_real64/sqrt(9.0_real64*d)
    do
      z=normal_draw()
      v=1.0_real64+c*z
      if (v<=0.0_real64) cycle
      v=v*v*v
      u=uniform_open()
      if (u<1.0_real64-0.0331_real64*z**4) exit
      if (log(u)<0.5_real64*z*z+d*(1.0_real64-v+log(v))) exit
    end do
    x=d*v
  end function

  integer(int64) function binomial_draw(n,p) result(k)
    integer(int64),intent(in) :: n
    real(real64),intent(in) :: p
    integer(int64) :: nn, a
    real(real64) :: pp, x, ga, gb
    logical :: flipped
    if (n<=0 .or. p<=0.0_real64) then
      k=0
      return
    end if
    if (p>=1.0_real64) then
      k=n
      return
    end if
    pp=p
    nn=n
    flipped=(pp>0.5_real64)
    if (flipped) pp=1.0_real64-pp
    k=0_int64
    ! A beta-splitting sampler: order statistic of n uniforms. Exact
    ! binomial distribution in real arithmetic, O(log(n)) gamma draws.
    do while (nn>32_int64)
      a=nn/2_int64+1_int64
      ga=gamma_draw(real(a,real64))
      gb=gamma_draw(real(nn-a+1_int64,real64))
      x=ga/(ga+gb)
      if (pp<x) then
        nn=a-1_int64
        if (x>0.0_real64) pp=pp/x
      else
        k=k+a
        nn=nn-a
        if (x<1.0_real64) pp=(pp-x)/(1.0_real64-x)
      end if
      pp=max(0.0_real64,min(1.0_real64,pp))
    end do
    do a=1_int64,nn
      if (uniform_open()<pp) k=k+1_int64
    end do
    if (flipped) k=n-k
  end function

  recursive integer(int64) function poisson_draw(rate) result(k)
    real(real64),intent(in) :: rate
    integer(int64) :: a
    real(real64) :: x, v
    if (rate<=0.0_real64) then
      k=0_int64
    else if (rate<25.0_real64) then
      k=0_int64
      x=-log(uniform_open())
      do while (x<=rate)
        k=k+1_int64
        x=x-log(uniform_open())
      end do
    else
      ! Gamma-arrival split; exact Poisson law in real arithmetic.
      a=max(1_int64,int(0.875_real64*rate,int64))
      v=gamma_draw(real(a,real64))
      if (v>rate) then
        k=binomial_draw(a-1_int64,rate/v)
      else
        k=a+poisson_draw(rate-v)
      end if
    end if
  end function

  ! Distribute n visitors from resident home i to destination patches via
  ! sequential binomial draws (the multinomial law used by MATLAB mnrnd).
  subroutine distribute(arr,home,number)
    integer(int64), intent(inout) :: arr(:,:)
    integer,intent(in) :: home
    integer(int64),intent(in) :: number
    integer(int64) :: remaining, moved
    integer :: k, j
    remaining=number
    do k=1,ndest(home)
      if (remaining==0_int64) exit
      j=dest_id(k,home)
      if (k==ndest(home)) then
        moved=remaining
      else
        moved=binomial_draw(remaining,dest_cond(k,home))
      end if
      arr(home,j)=arr(home,j)+moved
      remaining=remaining-moved
    end do
  end subroutine

  subroutine move_compartment(arr)
    integer(int64), intent(inout) :: arr(:,:)
    integer(int64) :: k, returned, left, count_home
    integer :: i,j
    do i=1,m
      returned=0_int64
      do j=1,m
        if (j==i .or. arr(i,j)==0_int64) cycle
        k=binomial_draw(arr(i,j),rho)
        arr(i,j)=arr(i,j)-k
        returned=returned+k
      end do
      count_home=arr(i,i)
      left=binomial_draw(count_home,mu(i))
      arr(i,i)=arr(i,i)-left+returned
      call distribute(arr,i,left)
    end do
  end subroutine

  ! Gamma(shape,scale) survival at t days for positive integer shape.
  ! For integer shape, S(t) = exp(-x) * sum_{j=0}^{shape-1} x**j/j!,
  ! where x=t/scale. Avoid computing 1-CDF in the upper tail.
  pure real(real64) function gamma_survival(t,shape,scale) result(survival)
    real(real64),intent(in) :: t,scale
    integer,intent(in) :: shape
    real(real64) :: x,term
    integer :: j
    if (t<=0.0_real64) then
      survival=1.0_real64
      return
    end if
    x=t/scale
    term=exp(-x)
    survival=term
    do j=1,shape-1
      term=term*x/real(j,real64)
      survival=survival+term
    end do
  end function

  ! Advance an age-structured compartment by one day using a discrete
  ! (nearest-day rounded) Gamma waiting-time hazard rather than Weibull.
  subroutine advance_gamma(cohorts,hazard,exited)
    integer(int64),intent(inout) :: cohorts(:,:,0:)
    real(real64),intent(in) :: hazard(0:)
    integer(int64),intent(out) :: exited(:,:)
    integer(int64) :: n, k
    integer :: a, i, j, last
    last=ubound(cohorts,3)
    exited=0_int64
    do a=last,0,-1
      do j=1,m
        do i=1,m
          n=cohorts(i,j,a)
          if (n==0_int64) cycle
          k=binomial_draw(n,hazard(a))
          exited(i,j)=exited(i,j)+k
          cohorts(i,j,a)=0_int64
          if (a<last) cohorts(i,j,a+1)=cohorts(i,j,a+1)+n-k
        end do
      end do
    end do
  end subroutine

  subroutine run_realisation(rep, L, base_seed, tau_mode)
    integer,intent(in) :: rep,L
    integer(int64),intent(in) :: base_seed
    character(*),intent(in) :: tau_mode
    integer(int64),allocatable :: s(:,:), e(:,:), inf(:,:), r(:,:), died(:,:)
    integer(int64),allocatable :: e_age(:,:,:), i_age(:,:,:), from_e(:,:), from_i(:,:)
    integer(int64) :: sum_inf(m), nn, births, dd, ds, dr, new_exposed
    real(real32) :: es(m),is(m),dsum(m)
    real(real64) :: tau(m), clock(m), min_scalar, tau1, tau2, p, tstep
    real(real64) :: hazard_e(0:max_e_age), hazard_i(0:max_i_age)
    integer :: i,j,t,a,unit,ios
    integer(int32) :: header_m, header_t
    character(256) :: fname
    allocate(s(m,m),e(m,m),inf(m,m),r(m,m),died(m,m))
    allocate(e_age(m,m,0:max_e_age),i_age(m,m,0:max_i_age),from_e(m,m),from_i(m,m))
    s=0; e=0; inf=0; r=0; died=0; e_age=0; i_age=0
    ! Hazard at day a+1: P(exiting today | still in the cohort).
    ! Half-day boundaries turn Gamma waiting times into nearest-integer
    ! durations, avoiding the extra ~0.5 day from ceil(Gamma).
    do a=0,max_e_age
      hazard_e(a)=1.0_real64-gamma_survival(real(a,real64)+1.5_real64,shape_e,scale_e) &
                                  /gamma_survival(real(a,real64)+0.5_real64,shape_e,scale_e)
      hazard_e(a)=max(0.0_real64,min(1.0_real64,hazard_e(a)))
    end do
    do a=0,max_i_age
      hazard_i(a)=1.0_real64-gamma_survival(real(a,real64)+1.5_real64,shape_i,scale_i) &
                                  /gamma_survival(real(a,real64)+0.5_real64,shape_i,scale_i)
      hazard_i(a)=max(0.0_real64,min(1.0_real64,hazard_i(a)))
    end do
    ! The remaining tail beyond the final age is negligible (< 1e-10).
    hazard_e(max_e_age)=1.0_real64; hazard_i(max_i_age)=1.0_real64
    call seed_rng(base_seed,rep)
    do i=1,m
      ! MATLAB PopDist=round(Populations)' then S=diag(PopDist)
      s(i,i)=int(floor(populations(i)+0.5_real64),int64)
    end do
    if (m>=477) then
      e(477,477)=1_int64
      e_age(477,477,0)=1_int64
    else
      call die('Seed patch 477 outside the input patch range')
    end if
    write(fname,'("rep_",i3.3,".bin")') rep
    open(newunit=unit,file=trim(fname),access='stream',form='unformatted',status='replace',action='write',iostat=ios)
    if (ios/=0) call die('Cannot create output '//trim(fname))
    header_m=int(m,int32); header_t=0_int32
    write(unit) header_m,header_t

    do t=1,L
      ! Movement stage. Source I_movers = Binomial(I,0), so no I movement.
      call move_compartment(s)
      do a=0,max_e_age
        if (any(e_age(:,:,a)/=0_int64)) call move_compartment(e_age(:,:,a))
      end do
      e=sum(e_age,dim=3)
      call move_compartment(r)

      ! Spread stage. SumI is held fixed during all infection tau substeps.
      do j=1,m
        sum_inf(j)=sum(inf(:,j))
      end do
      clock=0.0_real64
      do
        if (.not.all(clock<1.0_real64)) exit
        tau=huge(1.0_real64)
        do j=1,m
          if (sum_inf(j)==0_int64) cycle
          do i=1,m
            if (s(i,j)==0_int64) cycle
            p=beta*real(s(i,j),real64)*real(sum_inf(j),real64)/area(j)
            if (p<=0.0_real64) cycle
            tau1=eps_tau*real(s(i,j),real64)/p
            tau2=eps_tau**2*real(s(i,j),real64)**2/p
            tau(j)=min(tau(j),tau1,tau2)
          end do
        end do
        if (tau_mode=='scalar') then
          min_scalar=minval(tau)
          tstep=max(min(min_scalar,1.0_real64-clock(1)),1.0e-6_real64)
          tau=tstep
        else
          do j=1,m
            tau(j)=max(min(tau(j),1.0_real64-clock(j)),1.0e-6_real64)
          end do
        end if
        do j=1,m
          if (sum_inf(j)==0_int64) cycle
          do i=1,m
            if (s(i,j)==0_int64) cycle
            p=beta*real(s(i,j),real64)*real(sum_inf(j),real64)/area(j)
            new_exposed=poisson_draw(p*tau(j))
            new_exposed=min(new_exposed,s(i,j))
            s(i,j)=s(i,j)-new_exposed
            e(i,j)=e(i,j)+new_exposed
            e_age(i,j,0)=e_age(i,j,0)+new_exposed
          end do
        end do
        clock=clock+tau
      end do

      ! Gamma E->I and I->(D or R), retaining the original death fraction.
      call advance_gamma(i_age,hazard_i,from_i)
      call advance_gamma(e_age,hazard_e,from_e)
      do j=1,m
        do i=1,m
          if (from_e(i,j)==0_int64 .and. from_i(i,j)==0_int64) cycle
          dd=binomial_draw(from_i(i,j),delta)
          e(i,j)=e(i,j)-from_e(i,j)
          inf(i,j)=inf(i,j)+from_e(i,j)-from_i(i,j)
          died(i,j)=died(i,j)+dd
          r(i,j)=r(i,j)+from_i(i,j)-dd
        end do
      end do
      ! Newly infectious individuals begin their I waiting time tomorrow.
      i_age(:,:,0)=i_age(:,:,0)+from_e

      ! Natural births use pre-death S+R, as in MATLAB.
      do j=1,m
        do i=1,m
          if (s(i,j)==0_int64 .and. r(i,j)==0_int64) cycle
          nn=s(i,j)+r(i,j)
          ds=binomial_draw(s(i,j),p_natural)
          dr=binomial_draw(r(i,j),p_natural)
          births=binomial_draw(nn,p_natural)
          s(i,j)=s(i,j)-ds+births
          r(i,j)=r(i,j)-dr
        end do
      end do

      do j=1,m
        es(j)=real(sum(e(:,j)),real32)
        is(j)=real(sum(inf(:,j)),real32)
        dsum(j)=real(sum(died(:,j)),real32)
      end do
      write(unit) es,is,dsum
      if (mod(t,100)==0) then
        write(*,'("realisation ",i0," day ",i0, " / ",i0)') rep,t,L
      end if
      if (all(e==0_int64) .and. all(inf==0_int64)) exit
    end do
    header_t=int(min(t,L),int32)
    write(unit,pos=5) header_t
    close(unit)
    write(*,'("completed realisation ",i0," at day ",i0)') rep,min(t,L)
  end subroutine
end module

program smallpox_fortran
  use, intrinsic :: iso_fortran_env, only: int64
  use ndr_port
  implicit none
  integer :: nr, L, nthreads, j, ios
  integer(int64) :: seed
  character(256) :: arg, qfile, areafile, popfile, coordfile, preffile, mode
  if (command_argument_count()<5) then
    write(*,'(a)') 'Usage: ./End_fortran_text Q.txt Area.txt Populations.txt Coord.txt Pref.txt [NR=10] [L=25000] [threads=10] [seed=20261012] [scalar|column]'
    stop 1
  end if
  call get_command_argument(1,qfile)
  call get_command_argument(2,areafile)
  call get_command_argument(3,popfile)
  call get_command_argument(4,coordfile)
  call get_command_argument(5,preffile)
  nr=1000; L=25000; nthreads=50; seed=20261012_int64; mode='scalar'
  if (command_argument_count()>=6) then
    call get_command_argument(6,arg); read(arg,*,iostat=ios) nr
    if (ios/=0) error stop 'Bad NR'
  end if
  if (command_argument_count()>=7) then
    call get_command_argument(7,arg); read(arg,*,iostat=ios) L
    if (ios/=0) error stop 'Bad L'
  end if
  if (command_argument_count()>=8) then
    call get_command_argument(8,arg); read(arg,*,iostat=ios) nthreads
    if (ios/=0) error stop 'Bad number of threads'
  end if
  if (command_argument_count()>=9) then
    call get_command_argument(9,arg); read(arg,*,iostat=ios) seed
    if (ios/=0) error stop 'Bad seed'
  end if
  if (command_argument_count()>=10) call get_command_argument(10,mode)
  if (trim(mode)/='scalar' .and. trim(mode)/='column') error stop 'Tau mode must be scalar or column'
  if (nr<1 .or. L<1 .or. nthreads<1) error stop 'Positive NR/L/threads required'
  call initialise_model(trim(qfile),trim(areafile),trim(popfile),trim(coordfile),trim(preffile))
  write(*,'("Patches: ",i0,", realisations: ",i0,", horizon: ",i0,", tau mode: ",a)') m,nr,L,trim(mode)
  !$omp parallel do schedule(dynamic) num_threads(nthreads) default(none) shared(nr,L,seed,mode) private(j)
  do j=1,nr
    call run_realisation(j,L,seed,trim(mode))
  end do
  !$omp end parallel do
  ! Bundle the completed realisations into ONE compressed file.
  ! Archive entries preserve the previous rep_###.bin format exactly.
  call execute_command_line('tar -czf realisations.tar.gz rep_*.bin', exitstat=ios)
  if (ios/=0) error stop 'Archiving realisations failed; original .bin files retained'
  call execute_command_line('rm -f rep_*.bin', exitstat=ios)
  if (ios/=0) error stop 'Archive created but removal of temporary .bin files failed'
  write(*,'("Archived ",i0," realisations in realisations.tar.gz")') nr
end program
