program compare
   use cp_log_handling, only: cp_get_default_logger, cp_logger_type
   use atom_types, only: atom_ecppot_type
   use ai_overlap_ppl, only: ecploc_integral
   use relativistic_ecp, only: read_grpp
   use iso_c_binding
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE external_potential_types,        ONLY: sgp_potential_type
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp
   USE libcp2k,                         ONLY: cp2k_finalize,&
                                              cp2k_init
   USE mathconstants,                   ONLY: pi
   USE relativistic_ecp,                ONLY: ecp_rel_channel,&
                                              ecp_relativistic_block
   USE semilocal_ecp,                   ONLY: ecp_center,&
                                              ecp_collect,&
                                              ecp_evaluate,&
                                              ecp_init,&
                                              ecp_plan

   IMPLICIT NONE
   INTEGER, PARAMETER :: home(3) = 0, n = 4
   REAL(dp), PARAMETER :: rac(3) = [0.42_dp, -0.29_dp, 0.17_dp], rbc(3) = [-0.5_dp, 0.23_dp, 0.8_dp], rab(3) = rac - rbc

   type(cp_logger_type), pointer :: logger
   type(gto_basis_set_type), target :: basis
   real(dp),pointer :: h(:,:), density(:,:)
   integer :: i,j
   logical :: failed
   interface
      subroutine full_ref(file,z,b,c,norm,zeta,v) bind(C)
         use iso_c_binding
         character(kind=c_char), intent(in) :: file(*)
         integer(c_int),value :: z
         real(c_double), intent(in) :: b(3),c(3)
         real(c_double), value :: norm,zeta
         real(c_double),intent(out) :: v(3,3,4)
      end subroutine
   end interface
   call cp2k_init()
   logger=>cp_get_default_logger()
   failed=.false.
   basis%nset = 1
   basis%nsgf = n
   ALLOCATE (basis%lmax(1), basis%npgf(1), basis%zet(1, 1), basis%pgf_radius(1, 1))
   ALLOCATE (basis%first_sgf(1, 1), basis%nsgf_set(1), basis%set_radius(1), basis%sphi(n, n))
   basis%lmax = 1
   basis%npgf = 1
   basis%zet = 0.77_dp
   basis%pgf_radius = 20.0_dp
   basis%first_sgf = 1
   basis%nsgf_set = n
   basis%set_radius = 20.0_dp
   basis%sphi = 0.0_dp
   ALLOCATE (h(n, n), density(n, n))
   DO i = 1, n
      basis%sphi(i, i) = 1.0_dp
      DO j = 1, n
         density(i, j) = REAL(i - 2*j, dp)/n
      END DO
   END DO

   call test('H2O.grpp',1,0)
   call test('H2O.grpp',8,0)
   call test('KCs.grpp',19,10)
   call test('KCs.grpp',55,46)
   call test('Cs.grpp',55,28)
   call test('ThO.grpp',90,28)
   call test('ThO.grpp',8,0)
   call test('UO2.grpp',92,28)
   call test('UO2.grpp',8,0)
   call cp2k_finalize()
   if (failed) error stop 'operator mismatch'
contains
   subroutine test(file,z,ncore)
      character(*),intent(in) :: file
      integer,intent(in) :: z,ncore
      type(atom_ecppot_type) :: atom
      type(ecp_rel_channel),allocatable :: ch(:),filtered(:)
      type(ecp_plan) :: plan
      type(ecp_center) :: center
      type(sgp_potential_type) :: pot
      real(dp) :: norm,raw(3,3,0:3),energy,s(20,20,6),mat(n,n,0:3,0:0),val(n,n,0:3),diff(0:3)
      integer :: l,axis
      call read_grpp(file,z,ncore,logger%para_env,atom,ch)
      pot%nrpot=atom%nrpot
      pot%apot=atom%apot
      pot%bpot=atom%bpot
      pot%npot=atom%npot
      pot%sl_lmax=atom%lmax
      pot%ecp_semi_local=.true.
      pot%ppl_radius=100.0_dp
      call ecp_init(plan,pot,2)
      h=0.0_dp
      if (plan%ready) then
         call ecp_collect(center,1,[1,2],home,home,rac,rbc,norm2(rab),basis,basis,h,density)
         call ecp_evaluate(center,plan,pot,.false.,energy)
      end if
      s=0.0_dp
      call ecploc_integral(1,0,1,basis%pgf_radius(:,1),basis%zet(:,1), &
                  1,0,1,basis%pgf_radius(:,1),basis%zet(:,1), &
                  atom%nloc,atom%bloc,atom%nrloc,reshape(atom%aloc,[1,atom%nloc]),pot%ppl_radius, &
                  rab,norm2(rab),rac,norm2(rac),rbc,norm2(rbc),h,s)
      val=0.0_dp
      val(:,:,0)=h
      if (allocated(ch)) then
         do l=0,maxval(ch%l)
            if (.not.any(ch%l==l)) cycle
            filtered=pack(ch,ch%l==l)
            call ecp_relativistic_block(l,filtered,basis,basis,rac,rbc,mat)
            val=val+mat(:,:,:,0)
         end do
      end if
      norm=1.0_dp/(2.0_dp*(2.0_dp/pi)**0.75_dp*basis%zet(1,1)**1.25_dp)
      raw=0.0_dp
      call full_ref(file//c_null_char,z,rab,rac,norm,basis%zet(1,1),raw)
      do axis=0,3
         diff(axis)=maxval(abs(val(2:,2:,axis)-transpose(raw(:,:,axis))))
      end do
      print '(A,1X,I3,4ES16.7)',file,z,diff
      flush(6)
      if (.not.all(ieee_is_finite(diff)).or.any(diff>1.e-9_dp)) failed=.true.
   end subroutine
end program
