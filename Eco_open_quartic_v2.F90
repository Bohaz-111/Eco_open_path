program Eco_open_quartic
   use iso_fortran_env, only: real64, int64
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none

   ! Build: gfortran -O3 Eco_open_quartic.f90 -llapack -lblas -o Eco_open_quartic
   ! Run: ./Eco_open_quartic [Eco|Trotter [P [seed [production_steps [equil_steps]]]]]
   ! The optional seed reproduces a run with the same compiler and numerical libraries.
   integer, parameter :: dp = real64
   integer :: mode = 1, P = 32
   integer :: steps = 1000000, equil_steps = 50000
   integer, parameter :: ntraj = 10, stride = 10, ngrid = 401
   real(dp), parameter :: temp = 0.125_dp, gamma = 0.1_dp, beta = 1.0_dp/temp
   real(dp), parameter :: omega_max = 4.0_dp, pmax = 4.0_dp, pi = acos(-1.0_dp)
   integer, parameter :: nfit = ceiling(10.0_dp * beta * omega_max)
   real(dp) :: beta_n, dt, sigma2, delta, integral, closure_sum, traj_closure
   real(dp) :: decay, noise_scale
   real(dp) :: pgrid(ngrid), cos_sum(ngrid), traj_cos(ngrid), np(ngrid)
   real(dp), allocatable :: q(:), mom(:), f(:), spring_correction(:,:)
   integer :: i, traj, sums_unit, seed_size, seed_base
   integer, allocatable :: seed(:)
   character(64) :: arg, output_file, method

   if (command_argument_count() > 5) error stop 'Usage: Eco_open_quartic [Eco|Trotter [P [seed [steps [equil_steps]]]]]'
   if (command_argument_count() >= 1) then
      call get_command_argument(1, arg)
      select case (trim(arg))
      case ('Eco', 'eco')
         mode = 1
      case ('Trotter', 'trotter')
         mode = 0
      case default
         error stop 'Method must be Eco or Trotter'
      end select
   end if
   if (command_argument_count() >= 2) call integer_argument(2, P)
   if (command_argument_count() >= 4) call integer_argument(4, steps)
   if (command_argument_count() >= 5) call integer_argument(5, equil_steps)
   if (P < 1 .or. steps < stride .or. equil_steps < 0) error stop 'Invalid bead count or trajectory length'

   allocate(q(P), mom(P), f(P))
   beta_n = beta / real(P,dp)
   dt = 0.1_dp * beta_n
   decay = exp(-gamma*dt)
   noise_scale = sqrt((1.0_dp-decay*decay)/beta_n)
   sigma2 = beta_n
   method = 'Trotter'
   if (mode == 1) then
      method = 'Eco'
      allocate(spring_correction(P,P))
      call init_eco()
   end if
   write(output_file,'(A,I0,A)') trim(method)//'P', P, '_momentum.dat'

   call random_seed(size=seed_size)
   allocate(seed(seed_size))
   if (command_argument_count() >= 3) then
      call integer_argument(3, seed_base)
      do i = 1, seed_size
         seed(i) = int(modulo(int(seed_base,int64) + 37_int64*i, int(huge(1),int64)))
      end do
      call random_seed(put=seed)
   else
      call random_seed()
      call random_seed(get=seed)
   end if
   print *, 'Method, P, beta, dt: ', trim(method), P, beta, dt
   print *, 'Independent bead Langevin friction:', gamma
   print *, 'Trajectories, equilibration steps, production steps, stride: ', ntraj, equil_steps, steps, stride
   print *, 'Initial random seed vector: ', seed
   deallocate(seed)
   do i = 1, ngrid
      pgrid(i) = pmax*real(i-1,dp)/real(ngrid-1,dp)
   end do

   ! Each row saves the raw sums from a whole trajectory for uncertainty estimates.
   open(newunit=sums_unit, file='trajectory_sums.dat', status='replace', action='write')
   write(sums_unit,'(A)') '# trajectory, retained samples, closure sum, cosine sums in output grid order'
   cos_sum = 0.0_dp
   closure_sum = 0.0_dp
   do traj = 1, ntraj
      print *, 'Trajectory', traj, '/', ntraj
      flush(6)
      call init_config(q, mom)
      traj_cos = 0.0_dp
      traj_closure = 0.0_dp
      do i = 1, equil_steps + steps
         if (mode == 1) mom = mom - 0.5_dp*dt*matmul(spring_correction, q)
         call step_vv(q, mom, f, dt)
         if (mode == 1) mom = mom - 0.5_dp*dt*matmul(spring_correction, q)
         call langevin_step(mom, decay, noise_scale)
         if (i <= equil_steps .or. mod(i-equil_steps,stride) /= 0) cycle
         delta = q(P) - q(1)
         traj_cos = traj_cos + cos(pgrid*delta)
         traj_closure = traj_closure + exp(-delta**2/(2.0_dp*sigma2))
      end do
      if (.not. all(ieee_is_finite(traj_cos)) .or. .not. ieee_is_finite(traj_closure) .or. &
          traj_closure <= 0.0_dp) error stop 'Invalid endpoint estimator'
      write(sums_unit,'(2I10,*(1X,ES24.15E3))') traj, steps/stride, traj_closure, traj_cos
      cos_sum = cos_sum + traj_cos
      closure_sum = closure_sum + traj_closure
   end do
   close(sums_unit)
   np = sqrt(sigma2/(2.0_dp*pi))*exp(-0.5_dp*sigma2*pgrid**2) * cos_sum/closure_sum
   call write_two_col(trim(output_file), pgrid, np, ngrid)
   integral = (pmax/real(ngrid-1,dp))*(sum(np)-0.5_dp*(np(1)+np(ngrid)))
   print *, 'Twice the integral over the plotted interval:', 2.0_dp*integral

contains

   subroutine integer_argument(index, value)
      integer, intent(in) :: index
      integer, intent(out) :: value
      character(64) :: text
      integer :: status
      call get_command_argument(index, text, status=status)
      if (status /= 0) error stop 'Could not read command-line argument'
      read(text,*,iostat=status) value
      if (status /= 0) error stop 'Expected an integer argument'
   end subroutine integer_argument

   subroutine init_config(q, mom)
      real(dp), intent(out) :: q(:), mom(:)
      integer :: j

      q = 0.0_dp
      do j = 1, size(mom)
         mom(j) = sqrt(1.0_dp/beta_n)*randn()
      end do
   end subroutine init_config

   pure subroutine force(q, f)
      real(dp), intent(in)  :: q(:)
      real(dp), intent(out) :: f(:)
      real(dp) :: spring
      integer :: j

      f = -q-q**3

      do j = 1, size(q)-1
         spring = (q(j+1) - q(j))/beta_n**2
         f(j)   = f(j)   + spring
         f(j+1) = f(j+1) - spring
      end do
   end subroutine force

   pure subroutine step_vv(q, mom, f, dt)
      real(dp), intent(inout) :: q(:), mom(:), f(:)
      real(dp), intent(in)    :: dt
      real(dp) :: halfdt

      halfdt = 0.5_dp*dt

      call force(q, f)
      mom = mom + halfdt*f

      q   = q   + dt*mom

      call force(q, f)
      mom = mom + halfdt*f
   end subroutine step_vv

   subroutine langevin_step(mom, decay, noise_scale)
      real(dp), intent(inout) :: mom(:)
      real(dp), intent(in) :: decay, noise_scale
      real(dp) :: uniform(2*((size(mom)+1)/2))
      real(dp) :: radius((size(mom)+1)/2), phase((size(mom)+1)/2)
      integer :: pairs

      ! Box-Muller pairs give an independent normal variate for each bead.
      ! For an odd bead count the last pair contributes only its cosine.
      pairs = size(mom)/2
      call random_number(uniform)
      radius = sqrt(-2.0_dp*log(max(uniform(1::2),tiny(1.0_dp))))
      phase = 2.0_dp*pi*uniform(2::2)
      mom(1::2) = decay*mom(1::2) + noise_scale*(radius*cos(phase))
      mom(2::2) = decay*mom(2::2) + noise_scale*(radius(:pairs)*sin(phase(:pairs)))
   end subroutine langevin_step

   real(dp) function randn()
      real(dp) :: u1, u2

      call random_number(u1)
      call random_number(u2)
      u1 = max(u1, tiny(1.0_dp))
      randn = sqrt(-2.0_dp*log(u1))*cos(2.0_dp*pi*u2)
   end function randn

   subroutine write_two_col(fname, x, y, n)
      character(*), intent(in) :: fname
      real(dp),     intent(in) :: x(:), y(:)
      integer,      intent(in) :: n
      integer :: u, i

      open(newunit=u, file=fname, status='replace', action='write')
      do i = 1, n
         write(u, '(ES24.15E3,1X,ES24.15E3)') x(i), y(i)
      end do
      close(u)

      print *, 'Saved to: ', fname
   end subroutine write_two_col

   subroutine init_eco()
      ! Original handover openlm.f driver, Matsubara start (mode 2).
      real(dp) :: y(P-1), basis(P), x(nfit), fr(nfit), fs(nfit), residual(2*nfit)
      real(dp) :: xmax, fc, obj, er, es
      integer :: j, k, iterations, fit_status
      xmax = beta*omega_max
      fc = 2.0_dp*tanh(xmax/(2.0_dp*P))/xmax
      sigma2 = beta*fc
      if (P > 1) then
         do j = 1, nfit
            x(j) = (real(j,dp)-0.5_dp)*(xmax/real(nfit,dp))
            fr(j) = 0.5_dp*(x(j)/tanh(x(j))-1.0_dp)/(x(j)*x(j))
            fs(j) = 2.0_dp*tanh(x(j)/2.0_dp)/x(j)
         end do
         do k = 1, P-1
            y(k) = real(k,dp)*pi
         end do
         call lmfit(P,nfit,x,fr,fs,fc,y,residual,iterations,fit_status,obj,er,es)
         if (fit_status /= 0 .or. .not. all(ieee_is_finite(y)) .or. any(y <= 0.0_dp)) &
            error stop 'Handover QR-LM fit failed'
         print *, 'QR-LM iterations/status/objective:', iterations, fit_status, 2.0_dp*obj
         print *, 'RMS fractional errors (gyration, endpoint):', er, es
      end if
      print *, 'Endpoint Gaussian variance:', sigma2

      spring_correction = 0.0_dp
      do k = 1, P-1
         do j = 1, P
            basis(j) = sqrt(2.0_dp/real(P,dp))*cos(pi*(real(j,dp)-0.5_dp)*real(k,dp)/P)
         end do

         do j = 1, P
            spring_correction(:,j) = spring_correction(:,j)+(y(k)/beta)**2*basis*basis(j)
         end do
      end do

      ! K_Eco - K_Trotter: correction kicks preserve the original force/VV routines.
      do j = 1, P-1
         spring_correction(j,j) = spring_correction(j,j) - 1.0_dp/beta_n**2
         spring_correction(j+1,j+1) = spring_correction(j+1,j+1) - 1.0_dp/beta_n**2
         spring_correction(j,j+1) = spring_correction(j,j+1) + 1.0_dp/beta_n**2
         spring_correction(j+1,j) = spring_correction(j+1,j) + 1.0_dp/beta_n**2
      end do

      if (P > 1) print *, 'Largest fitted spring frequency:', maxval(y)/beta

      ! Columns: cosine normal-mode index k, Trotter frequency, fitted Eco frequency.
      open(unit=20, file='Eco_modes.dat', status='replace', action='write')
      write(20,'(I6,2(1X,ES24.15E3))') 0, 0.0_dp, 0.0_dp
      do k = 1, P-1
         write(20,'(I6,2(1X,ES24.15E3))') k, &
            2.0_dp*sin(pi*real(k,dp)/(2.0_dp*real(P,dp)))/beta_n, y(k)/beta
      end do
      close(20)
   end subroutine init_eco

end program Eco_open_quartic

! From handover_for_bohaz/openlm.f (free-form continuation syntax).
      subroutine lmfit (n,m,x,fr,fs,fc,y,r,nit,istat,obj,er,es)
      implicit real(8) (a-h,o-z)
      dimension x(m),fr(m),fs(m),y(n-1),r(2*m)
!
!=======================================================================
!  Minimize the combined R^2 and S^2 least-squares objective in u.
!  Each parity block is ordered independently through cumulative gaps.
!  Input y is the starting spectrum; output y is the fitted spectrum.
!=======================================================================
!
      allocatable :: u(:),ut(:),yt(:),q(:),qt(:),rt(:),amat(:,:)
      allocatable :: step(:),grad(:),cnorm(:)
!
      nf=n-1
      allocate (u(nf),ut(nf),yt(nf),q(nf),qt(nf),rt(2*m))
      allocate (amat(2*m,nf),step(nf),grad(nf),cnorm(nf))
      do k=1,min(2,nf)
         delt=y(k)
         u(k)=log(delt)
      enddo
      do k=3,nf
         delt=y(k)-y(k-2)
         u(k)=log(delt)
      enddo
      call mapgp (n,u,y,q)
      call model (n,m,x,fr,fs,fc,y,r,obj,er,es)
      alam=1.d-3
      sp=obj
      iprec=0
      nit=0
      istat=2
      do iter=1,50000
         call jacob (n,m,x,fr,fs,y,q,amat)
         grad=matmul(transpose(amat),r)
         pgnrm=maxval(abs(grad))
         if (pgnrm.le.1.d-8) then
            if (iter.eq.1.or.abs(sp-obj).le. &
     &           1.d-10*max(abs(sp),1.d-30)) then
               istat=0
               nit=iter-1
               exit
            endif
         endif
         sp=obj
         call lmstep (nf,m,amat,r,alam,step,pred,cnorm,istep)
         if (istep.ne.0) then
            istat=1
            nit=iter-1
            exit
         endif
         iacc=0
         do itry=1,60
            ut=u+step
            if (maxval(ut).gt.340.d0) then
               alam=alam*4.d0
               call lmstep (nf,m,amat,r,alam,step,pred,cnorm,istep)
               if (istep.ne.0) exit
               cycle
            endif
            call mapgp (n,ut,yt,qt)
            call model (n,m,x,fr,fs,fc,yt,rt,sn,ert,est)
!           If both y and Q are unchanged at roundoff scale, the LM
!           step has reached machine precision and cannot improve the fit.
            toly=10.d0*epsilon(1.d0)* &
     &           max(1.d0,maxval(abs(y)))
            tolq=10.d0*dble(m)*epsilon(1.d0)* &
     &           max(abs(obj),1.d-30)
            dymax=maxval(abs(yt-y))
            if (dymax.le.toly.and.abs(sn-obj).le.tolq.and. &
     &           abs(pred).le.tolq) then
               iprec=1
               nit=iter-1
               exit
            endif
            rho=(obj-sn)/pred
            if (rho.gt.1.d-4.and.sn.lt.obj) then
               u=ut
               y=yt
               q=qt
               r=rt
               obj=sn
               er=ert
               es=est
               nit=iter
               iacc=1
               if (rho.gt.0.75d0) then
                  alam=max(1.d-15,alam/3.d0)
               elseif (rho.lt.0.25d0) then
                  alam=alam*2.d0
               endif
               exit
            endif
            alam=alam*4.d0
            call lmstep (nf,m,amat,r,alam,step,pred,cnorm,istep)
            if (istep.ne.0) exit
         enddo
         if (iprec.eq.1) then
            istat=0
            exit
         endif
         if (iacc.eq.0) then
            istat=1
            exit
         endif
         istat=2
      enddo
      if (iprec.eq.1) write (*,'(a,es13.5,a,es13.5)') &
     &     'Stopped at machine-precision stagnation; grad_inf=', &
     &     pgnrm,' objective=',obj
      call mapgp (n,u,y,q)
      call model (n,m,x,fr,fs,fc,y,r,obj,er,es)
      deallocate (u,ut,yt,q,qt,rt,amat,step,grad,cnorm)
      return
      end

      subroutine mapgp (n,u,y,q)
      implicit real(8) (a-h,o-z)
      dimension u(n-1),y(n-1),q(n-1)
!
!=======================================================================
!  Map each unconstrained variable to delta_k=exp(u_k), then
!  accumulate frequencies within each parity block.
!=======================================================================
!
      do k=1,min(2,n-1)
         delt=exp(u(k))
         q(k)=delt
         y(k)=delt
      enddo
      do k=3,n-1
         delt=exp(u(k))
         q(k)=delt
         y(k)=y(k-2)+delt
      enddo
      return
      end

      subroutine model (n,m,x,fr,fs,fc,y,r,obj,er,es)
      implicit real(8) (a-h,o-z)
      dimension x(m),fr(m),fs(m),y(n-1),r(2*m)
!
!=======================================================================
!  Evaluate the combined residual vector and objective.
!  Rows 1:m are R^2 residuals; rows m+1:2m are S^2 residuals.
!  R_j=sum_k 1/(x_j^2+y_k^2)/fr_j-1.
!  S_j=[fc+sum_odd w_k/(x_j^2+y_k^2)]/fs_j-1.
!  obj=sum_j (R_j^2+S_j^2)/(2m).
!=======================================================================
!
      pi=acos(-1.d0)
      sr=0.d0
      ss=0.d0
      do j=1,m
         x2=x(j)*x(j)
         ar=0.d0
         av=fc
         do k=1,n-1
            d=1.d0/(x2+y(k)*y(k))
            ar=ar+d
            if (mod(k,2).eq.1) then
               w=8.d0*cos(dble(k)*pi/(2.d0*dble(n)))**2
               av=av+w*d
            endif
         enddo
         r(j)=ar/fr(j)-1.d0
         r(m+j)=av/fs(j)-1.d0
         sr=sr+r(j)*r(j)
         ss=ss+r(m+j)*r(m+j)
      enddo
      er=sqrt(sr/dble(m))
      es=sqrt(ss/dble(m))
      obj=0.5d0*(sr+ss)/dble(m)
      return
      end

      subroutine jacob (n,m,x,fr,fs,y,q,amat)
      implicit real(8) (a-h,o-z)
      dimension x(m),fr(m),fs(m),y(n-1),q(n-1)
      dimension amat(2*m,n-1)
!
!=======================================================================
!  Form the residual Jacobian directly through cumulative parity gaps.
!  dr/dy=-2y/[fr*(x^2+y^2)^2].
!  ds/dy=-2*w*y/[fs*(x^2+y^2)^2] for odd k, else zero.
!  dy_k/du_i=q_i for i<=k in the same parity block.
!  No normal matrix J^T*J is formed.
!=======================================================================
!
      allocatable :: dr(:),ds(:),sr(:),ss(:),w(:)
!
      allocate (dr(n-1),ds(n-1),sr(n+1),ss(n+1),w(n-1))
      pi=acos(-1.d0)
      piby2n=pi/(2.d0*dble(n))
      w=0.d0
      do k=1,n-1,2
         w(k)=8.d0*cos(dble(k)*piby2n)**2
      enddo
      do j=1,m
         x2=x(j)*x(j)
         do k=1,n-1
            d=1.d0/(x2+y(k)*y(k))
            dr(k)=-2.d0*y(k)*d*d/fr(j)
            ds(k)=-2.d0*w(k)*y(k)*d*d/fs(j)
         enddo
         sr(n)=0.d0
         ss(n)=0.d0
         sr(n+1)=0.d0
         ss(n+1)=0.d0
         do k=n-1,1,-1
            sr(k)=dr(k)
            ss(k)=ds(k)
            sr(k)=sr(k)+sr(k+2)
            ss(k)=ss(k)+ss(k+2)
            amat(j,k)=q(k)*sr(k)
            amat(m+j,k)=q(k)*ss(k)
         enddo
      enddo
      deallocate (dr,ds,sr,ss,w)
      return
      end

      subroutine lmstep (n,m,amat,r,alam,step,pred,cnorm,istat)
      implicit real(8) (a-h,o-z)
      dimension amat(2*m,n),r(2*m),step(n),cnorm(n)
!
!=======================================================================
!  Solve the damped LM least-squares problem with augmented QR.
!  Minimize ||J*step+r||^2+alam*sum_i(cnorm_i*step_i)^2.
!  The augmented system avoids forming J^T*J.
!=======================================================================
!
      allocatable :: a(:,:),b(:),work(:),vlin(:)
!
      nr=2*m
      na=nr+n
      allocate (a(na,n),b(na),work(1),vlin(nr))
      do i=1,n
         cnorm(i)=0.d0
         do j=1,nr
            cnorm(i)=cnorm(i)+amat(j,i)*amat(j,i)
         enddo
         cnorm(i)=sqrt(max(cnorm(i),1.d-30))
      enddo
      do j=1,nr
         b(j)=-r(j)
         do i=1,n
            a(j,i)=amat(j,i)
         enddo
      enddo
      do i=1,n
         do j=1,n
            a(nr+i,j)=0.d0
         enddo
         a(nr+i,i)=sqrt(alam)*cnorm(i)
         b(nr+i)=0.d0
      enddo
      lwork=-1
      call dgels ('N',na,n,1,a,na,b,na,work,lwork,ierr)
      if (ierr.ne.0) then
         istat=1
         deallocate (a,b,work,vlin)
         return
      endif
      lwork=max(1,int(work(1)))
      deallocate (work)
      allocate (work(lwork))
      do j=1,nr
         b(j)=-r(j)
         do i=1,n
            a(j,i)=amat(j,i)
         enddo
      enddo
      do i=1,n
         do j=1,n
            a(nr+i,j)=0.d0
         enddo
         a(nr+i,i)=sqrt(alam)*cnorm(i)
         b(nr+i)=0.d0
      enddo
      call dgels ('N',na,n,1,a,na,b,na,work,lwork,ierr)
      if (ierr.ne.0) then
         istat=1
         deallocate (a,b,work,vlin)
         return
      endif
      step=b(1:n)
      pred=0.d0
      do j=1,nr
         vlin(j)=r(j)
         do i=1,n
            vlin(j)=vlin(j)+amat(j,i)*step(i)
         enddo
         pred=pred+r(j)*r(j)-vlin(j)*vlin(j)
      enddo
      pred=0.5d0*pred/dble(m)
      istat=0
      deallocate (a,b,work,vlin)
      return
      end
