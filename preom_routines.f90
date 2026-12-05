
SUBROUTINE setup_preom_amplitudes(ndim)
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE ang_mom_functions
  USE mem_tracker
  USE mpi_check
  
  IMPLICIT NONE
  INTEGER(i8), intent(out) :: ndim
  INTEGER :: ch,ch2, ket_confs
  INTEGER :: Nx,Ny,Nz,Tz
  INTEGER :: a, nxa,nya,nza,tza
  INTEGER :: i, nxi,nyi,nzi,tzi

  IF ( iam == 0 ) write(6,*) 'Setting up PR-EOM structures...'

  ! 1p + 1p2h dimension
  ndim = 0

  ! find PR-EOM indices
  ALLOCATE( r1_preom_ind(2) ) ! spin-up/spin-down
  r1_preom_ind = 0
  CALL mem_register('preom2', REAL(2 * 4.d0, dp))
  DO i = 1, below_ef
     nxi = all_orbit%nx(i)
     nyi = all_orbit%ny(i)
     nzi = all_orbit%nz(i)
     tzi = all_orbit%tz(i)
     IF ( nxi /= nx_preom ) cycle
     IF ( nyi /= ny_preom ) cycle
     IF ( nzi /= nz_preom ) cycle
     IF ( tzi /= tz_preom ) cycle
     ndim = ndim + 1
     r1_preom_ind(ndim) = i
  end DO
  
  ! setup 1h-amplitudes
  ALLOCATE( r1_preom(2) )
  ALLOCATE( r1_preom_eqn(2) )
  r1_preom = 0.d0
  r1_preom_eqn = 0.d0
  CALL mem_register('preom2', REAL(4 * 16.d0, dp))

  ! find PR-EOM indices
  ALLOCATE( r2_preom_ind(2*channels_2b%number_confs) )
  r2_preom_ind = 0
  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(1,ch) == 0 ) cycle
     Nx = channels_2b%config_NxNyNz_Tz(ch*4-3)
     Ny = channels_2b%config_NxNyNz_Tz(ch*4-2)
     Nz = channels_2b%config_NxNyNz_Tz(ch*4-1)
     Tz = channels_2b%config_NxNyNz_Tz(ch*4)
     DO a = below_ef+1, tot_orbs
        nxa = all_orbit%nx(a)
        nya = all_orbit%ny(a)
        nza = all_orbit%nz(a)
        tza = all_orbit%tz(a)
        IF ( Nx - nxa /= nx_preom ) cycle
        IF ( Ny - nya /= ny_preom ) cycle
        IF ( Nz - nza /= nz_preom ) cycle
        IF ( 2*Tz - tza /= tz_preom ) cycle
        ndim = ndim + number_2b(1,ch)
        IF ( all_orbit%sz(a) == -1 ) r2_preom_ind(2*ch-1) = a
        IF ( all_orbit%sz(a) == 1  ) r2_preom_ind(2*ch)   = a
     end DO
  end DO
  
  ! setup 2p1h-amplitudes
  ALLOCATE( r2_preom(channels_2b%number_confs) )
  ALLOCATE( r2_preom_eqn(channels_2b%number_confs) )
  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(1,ch) == 0 ) cycle
     IF ( r2_preom_ind(2*ch) == 0 ) cycle
     ket_confs = number_2b(1,ch)
     
     ALLOCATE( r2_preom(ch)%cval(2,ket_confs) )
     ALLOCATE( r2_preom_eqn(ch)%cval(2,ket_confs) )
     r2_preom(ch)%cval = 0.d0
     r2_preom_eqn(ch)%cval = 0.d0
     CALL mem_register('preom2', REAL(2 * 2*ket_confs * 16.d0, dp))
  end DO

  ! find PR-EOM indices
  ALLOCATE( r2_preom_ind_cross(2*channels_2bcross%number_confs) )
  r2_preom_ind_cross = 0
  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     Nx = channels_2bcross%config_NxNyNz_Tz(ch2*4-3)
     Ny = channels_2bcross%config_NxNyNz_Tz(ch2*4-2)
     Nz = channels_2bcross%config_NxNyNz_Tz(ch2*4-1)
     Tz = channels_2bcross%config_NxNyNz_Tz(ch2*4)
     DO i = 1, below_ef
        nxi = all_orbit%nx(i)
        nyi = all_orbit%ny(i)
        nzi = all_orbit%nz(i)
        tzi = all_orbit%tz(i)
        IF ( nxi + Nx /= nx_preom ) cycle
        IF ( nyi + Ny /= ny_preom ) cycle
        IF ( nzi + Nz /= nz_preom ) cycle
        IF ( tzi + 2*Tz /= tz_preom ) cycle
        IF ( all_orbit%sz(i) == -1 ) r2_preom_ind_cross(2*ch2-1) = i
        IF ( all_orbit%sz(i) == 1  ) r2_preom_ind_cross(2*ch2)   = i
     end DO
  end DO
  
  ! setup 1p2h-cross-amplitudes
  ALLOCATE( r2_preom_cross(channels_2bcross%number_confs) )
  ALLOCATE( r2_preom_eqn_cross(channels_2bcross%number_confs) )
  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_preom_ind_cross(2*ch2) == 0 ) cycle
     ket_confs = number_2bcross(2,ch2)
     
     ALLOCATE( r2_preom_cross(ch2)%cval(2,ket_confs) )
     ALLOCATE( r2_preom_eqn_cross(ch2)%cval(2,ket_confs) )
     r2_preom_cross(ch2)%cval = 0.d0
     r2_preom_eqn_cross(ch2)%cval = 0.d0
     CALL mem_register('preom2', REAL(2 * 2*ket_confs * 16.d0, dp))
  end DO

  CALL setup_proc_mappings_preom
  IF ( iam == 0 ) write(6,'(A19,26x,I14)') 'PR-EOM2 dimension:', ndim
  ! [old memory print removed - replaced by mem_report]
  IF ( iam == 0 ) write(6,*)
  
end SUBROUTINE setup_preom_amplitudes


SUBROUTINE setup_preom3_amplitudes(ndim3)
  USE parallel
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE mem_tracker
  USE mpi_check

  IMPLICIT NONE
  INTEGER(i8), INTENT(OUT) :: ndim3
  INTEGER :: ch1,ch2,ch3, nch3, i,j,k, ket, nrow,nrow_u, bra_confs, iind, n
  INTEGER :: nx3,ny3,nz3,tz3, Nx2,Ny2,Nz2,Tz2, Nlo,Nhi,Tlo,Thi, olo,ohi
  INTEGER :: n3lo,n3hi, t3lo,t3hi
  INTEGER, ALLOCATABLE :: ch2b(:,:,:,:), owner(:)
  INTEGER(i8), ALLOCATABLE :: cnt(:,:,:,:,:)
  INTEGER(i8) :: tot, cum, mine(2), maxmine
  REAL(dp) :: per_proc

  cut_3b = eom3_cut

  ! 2b channel of a total (Nx,Ny,Nz,Tz)
  Nlo = 1000
  Nhi = -1000
  Tlo = 1000
  Thi = -1000
  DO ch1 = 1, channels_2b%number_confs
     Nlo = min(Nlo, minval(channels_2b%config_NxNyNz_Tz(4*ch1-3:4*ch1-1)))
     Nhi = max(Nhi, maxval(channels_2b%config_NxNyNz_Tz(4*ch1-3:4*ch1-1)))
     Tlo = min(Tlo, channels_2b%config_NxNyNz_Tz(4*ch1))
     Thi = max(Thi, channels_2b%config_NxNyNz_Tz(4*ch1))
  end DO
  ALLOCATE( ch2b(Nlo:Nhi, Nlo:Nhi, Nlo:Nhi, Tlo:Thi) )
  ch2b = 0
  DO ch1 = 1, channels_2b%number_confs
     ch2b(channels_2b%config_NxNyNz_Tz(4*ch1-3), channels_2b%config_NxNyNz_Tz(4*ch1-2), &
          channels_2b%config_NxNyNz_Tz(4*ch1-1), channels_2b%config_NxNyNz_Tz(4*ch1)) = ch1
  end DO

  ! hhh cells: (stored, unique) element counts, hh channels split over ranks
  olo = minval( (/ all_orbit%nx(1:below_ef), all_orbit%ny(1:below_ef), all_orbit%nz(1:below_ef) /) )
  ohi = maxval( (/ all_orbit%nx(1:below_ef), all_orbit%ny(1:below_ef), all_orbit%nz(1:below_ef) /) )
  n3lo = Nlo + olo
  n3hi = Nhi + ohi
  t3lo = 2*Tlo - 1
  t3hi = 2*Thi + 1
  ALLOCATE( cnt(2, n3lo:n3hi, n3lo:n3hi, n3lo:n3hi, t3lo:t3hi) )
  cnt = 0
  DO ch2 = 1, channels_2b%number_confs
     IF ( number_2b(1,ch2) == 0 ) cycle
     IF ( mod(ch2-1, num_procs) /= iam ) cycle
     Nx2 = channels_2b%config_NxNyNz_Tz(4*ch2-3)
     Ny2 = channels_2b%config_NxNyNz_Tz(4*ch2-2)
     Nz2 = channels_2b%config_NxNyNz_Tz(4*ch2-1)
     Tz2 = channels_2b%config_NxNyNz_Tz(4*ch2)
     DO i = 1, below_ef
        nx3 = Nx2 + all_orbit%nx(i)
        ny3 = Ny2 + all_orbit%ny(i)
        nz3 = Nz2 + all_orbit%nz(i)
        tz3 = 2*Tz2 + all_orbit%tz(i)
        ch1 = pp_ch(nx3, ny3, nz3, tz3)
        IF ( ch1 == 0 ) cycle
        CALL count_rows(i, ch2, nrow, nrow_u)
        cnt(1,nx3,ny3,nz3,tz3) = cnt(1,nx3,ny3,nz3,tz3) + int(nrow,8)*int(number_2b(3,ch1),8)
        cnt(2,nx3,ny3,nz3,tz3) = cnt(2,nx3,ny3,nz3,tz3) + int(nrow_u,8)*int(number_2b(3,ch1),8)
     end DO
  end DO
  CALL mpi_allreduce(mpi_in_place,cnt,size(cnt),mpi_integer8,mpi_sum,mpi_comm_world,ierror)
  CALL check_mpi(ierror, 'setup_preom3_amplitudes', 'allreduce')

  ! ch3 channels in cell order
  nch3 = count( cnt(1,:,:,:,:) > 0 )
  channels_preom3%number_confs = nch3
  ALLOCATE( channels_preom3%config_NxNyNz_Tz(4*nch3) )
  ALLOCATE( ch1_preom3(nch3), n3_preom3(2,nch3), owner(nch3) )
  CALL mem_register('preom3', REAL(nch3 * 7 * 4.d0, dp))
  ch3 = 0
  DO nx3 = n3lo, n3hi
     DO ny3 = n3lo, n3hi
        DO nz3 = n3lo, n3hi
           DO tz3 = t3lo, t3hi
              IF ( cnt(1,nx3,ny3,nz3,tz3) == 0 ) cycle
              ch3 = ch3 + 1
              channels_preom3%config_NxNyNz_Tz(4*ch3-3:4*ch3) = (/ nx3, ny3, nz3, tz3 /)
              ch1_preom3(ch3) = pp_ch(nx3, ny3, nz3, tz3)
              n3_preom3(:,ch3) = cnt(:,nx3,ny3,nz3,tz3)
           end DO
        end DO
     end DO
  end DO
  ndim3 = sum( n3_preom3(2,:) )
  tot = sum( n3_preom3(1,:) )

  ! whole channels, contiguous per rank, balanced on stored elements
  per_proc = max( REAL(tot,dp), 1.d0 ) / REAL(num_procs,dp)
  cum = 0
  DO ch3 = 1, nch3
     owner(ch3) = min( num_procs-1, int( (REAL(cum,dp) + 0.5d0*REAL(n3_preom3(1,ch3),dp)) / per_proc ) )
     cum = cum + n3_preom3(1,ch3)
  end DO
  ch3_preom_min = 1
  ch3_preom_max = 0
  DO ch3 = 1, nch3
     IF ( owner(ch3) /= iam ) cycle
     IF ( ch3_preom_max == 0 ) ch3_preom_min = ch3
     ch3_preom_max = ch3
  end DO

  ! local blocks: i -> rows (jk) of r3_preom(ch3)%val1(iind)%cval(bc, row)
  ALLOCATE( klist_preom3(ch3_preom_min:ch3_preom_max), klimit_preom3(ch3_preom_min:ch3_preom_max) )
  ALLOCATE( rows_preom3(ch3_preom_min:ch3_preom_max), r3_preom(ch3_preom_min:ch3_preom_max) )
  mine = 0
  DO ch3 = ch3_preom_min, ch3_preom_max
     nx3 = channels_preom3%config_NxNyNz_Tz(4*ch3-3)
     ny3 = channels_preom3%config_NxNyNz_Tz(4*ch3-2)
     nz3 = channels_preom3%config_NxNyNz_Tz(4*ch3-1)
     tz3 = channels_preom3%config_NxNyNz_Tz(4*ch3)
     bra_confs = number_2b(3,ch1_preom3(ch3))

     n = 0
     DO i = 1, below_ef
        ch2 = hh_ch(i)
        IF ( ch2 == 0 ) cycle
        CALL count_rows(i, ch2, nrow, nrow_u)
        IF ( nrow > 0 ) n = n + 1
     end DO
     klimit_preom3(ch3) = n
     ALLOCATE( klist_preom3(ch3)%ival2(n,2) )
     ALLOCATE( rows_preom3(ch3)%r(n), rows_preom3(ch3)%inv(1:below_ef) )
     ALLOCATE( r3_preom(ch3)%val1(n) )
     rows_preom3(ch3)%inv = 0
     CALL mem_register('preom3', REAL((3*n + below_ef) * 4.d0, dp))

     iind = 0
     DO i = 1, below_ef
        ch2 = hh_ch(i)
        IF ( ch2 == 0 ) cycle
        CALL count_rows(i, ch2, nrow, nrow_u)
        IF ( nrow == 0 ) cycle
        iind = iind + 1
        klist_preom3(ch3)%ival2(iind,1) = i
        klist_preom3(ch3)%ival2(iind,2) = ch2
        rows_preom3(ch3)%inv(i) = iind
        rows_preom3(ch3)%r(iind)%n = nrow
        ALLOCATE( rows_preom3(ch3)%r(iind)%row(nrow), rows_preom3(ch3)%r(iind)%inv(number_2b(1,ch2)) )
        rows_preom3(ch3)%r(iind)%inv = 0
        nrow = 0
        DO ket = 1, number_2b(1,ch2)
           j = lookup_2b_configs(1,ch2)%ival2(1,ket)
           k = lookup_2b_configs(1,ch2)%ival2(2,ket)
           IF ( i == j .or. i == k ) cycle
           IF ( cut3b(i,j,k) ) cycle
           nrow = nrow + 1
           rows_preom3(ch3)%r(iind)%row(nrow) = ket
           rows_preom3(ch3)%r(iind)%inv(ket) = nrow
        end DO
        CALL mem_register('preom3', REAL((nrow + number_2b(1,ch2)) * 4.d0, dp))
        ALLOCATE( r3_preom(ch3)%val1(iind)%cval(bra_confs,nrow) )
        r3_preom(ch3)%val1(iind)%cval = 0.d0
        CALL mem_register('preom3', REAL(bra_confs,dp) * REAL(nrow,dp) * 16.d0)
     end DO
     mine = mine + n3_preom3(:,ch3)
  end DO

  maxmine = mine(1)
  CALL mpi_allreduce(mpi_in_place,maxmine,1,mpi_integer8,mpi_max,mpi_comm_world,ierror)
  CALL check_mpi(ierror, 'setup_preom3_amplitudes', 'allreduce')
  IF ( iam == 0 ) then
     write(6,'(A19,26x,I14)') 'PR-EOM3 dimension:', ndim3
     write(6,'(A23,22x,I14,A10,I8,A10)') 'PR-EOM3 stored (r3):', tot, ' in', nch3, ' channels'
     write(6,'(A30,15x,F14.2)') 'PR-EOM3 max/mean rank stored:', REAL(maxmine,dp) / max(REAL(tot,dp)/num_procs, 1.d0)
  end IF
  CALL mem_report('PR-EOM3 amplitudes')
  DEALLOCATE( ch2b, cnt, owner )

CONTAINS

  ! pp channel of (bc) for hhh cell (x,y,z,t): cell - target
  INTEGER FUNCTION pp_ch(x, y, z, t)
    INTEGER, INTENT(IN) :: x, y, z, t
    INTEGER :: Nx1, Ny1, Nz1, Tz1
    pp_ch = 0
    Nx1 = x - nx_preom
    Ny1 = y - ny_preom
    Nz1 = z - nz_preom
    IF ( mod(t - tz_preom, 2) /= 0 ) return
    Tz1 = (t - tz_preom)/2
    IF ( min(Nx1,Ny1,Nz1) < Nlo .or. max(Nx1,Ny1,Nz1) > Nhi .or. Tz1 < Tlo .or. Tz1 > Thi ) return
    pp_ch = ch2b(Nx1, Ny1, Nz1, Tz1)
    IF ( pp_ch == 0 ) return
    IF ( number_2b(3,pp_ch) == 0 ) pp_ch = 0
  END FUNCTION pp_ch

  ! hh channel of (jk) for lone hole p in the current cell (nx3,ny3,nz3,tz3)
  INTEGER FUNCTION hh_ch(p)
    INTEGER, INTENT(IN) :: p
    INTEGER :: Nx1, Ny1, Nz1, Tz1
    hh_ch = 0
    Nx1 = nx3 - all_orbit%nx(p)
    Ny1 = ny3 - all_orbit%ny(p)
    Nz1 = nz3 - all_orbit%nz(p)
    IF ( mod(tz3 - all_orbit%tz(p), 2) /= 0 ) return
    Tz1 = (tz3 - all_orbit%tz(p))/2
    IF ( min(Nx1,Ny1,Nz1) < Nlo .or. max(Nx1,Ny1,Nz1) > Nhi .or. Tz1 < Tlo .or. Tz1 > Thi ) return
    hh_ch = ch2b(Nx1, Ny1, Nz1, Tz1)
    IF ( hh_ch == 0 ) return
    IF ( number_2b(1,hh_ch) == 0 ) hh_ch = 0
  END FUNCTION hh_ch

  ! stored (jk) rows for lone hole p: Pauli-allowed and inside the cut; unique ones have p < j
  SUBROUTINE count_rows(p, ch, nr, nu)
    INTEGER, INTENT(IN) :: p, ch
    INTEGER, INTENT(OUT) :: nr, nu
    INTEGER :: kt, q, r
    nr = 0
    nu = 0
    DO kt = 1, number_2b(1,ch)
       q = lookup_2b_configs(1,ch)%ival2(1,kt)
       r = lookup_2b_configs(1,ch)%ival2(2,kt)
       IF ( p == q .or. p == r ) cycle
       IF ( cut3b(p,q,r) ) cycle
       nr = nr + 1
       IF ( p < q ) nu = nu + 1
    end DO
  END SUBROUTINE count_rows

end SUBROUTINE setup_preom3_amplitudes


SUBROUTINE populate_preom(ndim1, ndim2, vecin)
  USE parallel
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE mpi_check

  IMPLICIT NONE
  INTEGER(i8), INTENT(in) :: ndim1, ndim2
  COMPLEX(dpc), INTENT(in) :: vecin(ndim1:ndim2)
  INTEGER :: ch, ch2,ch3
  INTEGER :: bra,ket, bra_confs,ket_confs
  INTEGER :: i,j, iind
  INTEGER(i8) :: ii

  IF ( iam == 0 ) WRITE(6,*) "...Distributing right EOM vector..."

  r1_preom = 0.d0
  ii = 1
  IF ( eom%my_start <= ii .and. ii <= eom%my_stop ) then
     r1_preom(ii) = vecin(ii)
  end IF
  ii = ii + 1
  IF ( eom%my_start <= ii .and. ii <= eom%my_stop ) then
     r1_preom(ii) = vecin(ii)
  end IF
  CALL mpi_allreduce(mpi_in_place,r1_preom,size(r1_preom),mpi_complex16,mpi_sum,mpi_comm_world,ierror)
  CALL check_mpi(ierror, 'populate_preom', 'allreduce')

  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(1,ch) == 0 ) cycle
     IF ( r2_preom_ind(2*ch) == 0 ) cycle
     ket_confs = number_2b(1,ch)
     r2_preom(ch)%cval = 0.d0
     DO ket = 1, ket_confs
        DO bra = 1, 2
           ii = ii + 1
           IF ( eom%my_start <= ii .and. ii <= eom%my_stop ) then
              r2_preom(ch)%cval(bra,ket) = vecin(ii)
           end IF
        end DO
     end DO
     CALL mpi_allreduce(mpi_in_place,r2_preom(ch)%cval,size(r2_preom(ch)%cval),mpi_complex16,mpi_sum,mpi_comm_world,ierror)
     CALL check_mpi(ierror, 'populate_preom', 'allreduce')
  end DO

  CALL r2_preom_cross_recouple
  CALL mpi_barrier(mpi_comm_world,ierror)

  IF ( eom_approx > 0 ) then

     ! unique i < j < k rows of the local channels, then the i > j copies
     ii = max(eom_ndim2, eom%my_start-1)
     DO ch3 = ch3_preom_min, ch3_preom_max
        bra_confs = number_2b(3,ch1_preom3(ch3))
        DO iind = 1, klimit_preom3(ch3)
           i   = klist_preom3(ch3)%ival2(iind,1)
           ch2 = klist_preom3(ch3)%ival2(iind,2)
           r3_preom(ch3)%val1(iind)%cval = 0.d0
           DO ket = 1, rows_preom3(ch3)%r(iind)%n
              j = lookup_2b_configs(1,ch2)%ival2(1,rows_preom3(ch3)%r(iind)%row(ket))
              IF ( i > j ) cycle
              DO bra = 1, bra_confs
                 ii = ii + 1
                 r3_preom(ch3)%val1(iind)%cval(bra,ket) = vecin(ii)
              end DO
           end DO
        end DO
     end DO
     CALL expand_preom_2p3h

  end IF

  IF ( test == 4 ) CALL build_preom_test

end SUBROUTINE populate_preom


SUBROUTINE populate_preom_vec(ndim1, ndim2, vecout)
  USE parallel
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE mpi_check

  IMPLICIT NONE
  INTEGER(i8), INTENT(in) :: ndim1, ndim2
  COMPLEX(dpc), INTENT(out) :: vecout(ndim1:ndim2)
  INTEGER :: ch, ch3, ch2, i,j, iind
  INTEGER :: bra,ket
  INTEGER :: bra_confs,ket_confs
  INTEGER(i8) :: ii

  IF ( iam == 0 ) WRITE(6,*) "...Collecting right EOM vector..."

  CALL r2_preom_add_cross
  CALL mpi_barrier(mpi_comm_world,ierror)
  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(1,ch) == 0 ) cycle
     IF ( r2_preom_ind(2*ch) == 0 ) cycle
     CALL mpi_allreduce(mpi_in_place,r2_preom_eqn(ch)%cval,size(r2_preom_eqn(ch)%cval),mpi_complex16,mpi_sum,mpi_comm_world,ierror)
     CALL check_mpi(ierror, 'populate_preom_vec', 'allreduce')
  end DO


  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  IF ( test == 4 ) then
     CALL build_r1_preom_eqn_test
     CALL build_r2_preom_eqn_test
     IF ( eom_approx > 0 ) CALL build_r3_preom_eqn_test
  end IF
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


  vecout = 0.d0

  ii = 1
  IF ( eom%my_start <= ii .and. ii <= eom%my_stop ) then
     vecout(ii) = r1_preom_eqn(ii)
  end IF
  ii = ii + 1
  IF ( eom%my_start <= ii .and. ii <= eom%my_stop ) then
     vecout(ii) = r1_preom_eqn(ii)
  end IF

  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(1,ch) == 0 ) cycle
     IF ( r2_preom_ind(2*ch) == 0 ) cycle
     ket_confs = number_2b(1,ch)
     DO ket = 1, ket_confs
        DO bra = 1, 2
           ii = ii + 1
           IF ( eom%my_start <= ii .and. ii <= eom%my_stop ) then
              vecout(ii) = r2_preom_eqn(ch)%cval(bra,ket)
           end IF
        end DO
     end DO
  end DO


  IF ( eom_approx > 0 ) then

     ii = max(eom_ndim2, eom%my_start-1)
     DO ch3 = ch3_preom_min, ch3_preom_max
        bra_confs = number_2b(3,ch1_preom3(ch3))
        DO iind = 1, klimit_preom3(ch3)
           i   = klist_preom3(ch3)%ival2(iind,1)
           ch2 = klist_preom3(ch3)%ival2(iind,2)
           DO ket = 1, rows_preom3(ch3)%r(iind)%n
              j = lookup_2b_configs(1,ch2)%ival2(1,rows_preom3(ch3)%r(iind)%row(ket))
              IF ( i > j ) cycle
              DO bra = 1, bra_confs
                 ii = ii + 1
                 vecout(ii) = r3_preom(ch3)%val1(iind)%cval(bra,ket)
              end DO
           end DO
        end DO
     end DO
     IF ( ii /= eom%my_stop ) then
        write(6,*) 'populate_preom_vec: rank', iam, ' R3 count', ii, ' /= my_stop', eom%my_stop
        CALL mpi_abort(mpi_comm_world, 1, ierror)
     end IF

  end IF

end SUBROUTINE populate_preom_vec


SUBROUTINE expand_preom_2p3h
  USE parallel
  USE single_particle_orbits
  USE constants
  USE operator_storage
  USE configurations

  IMPLICIT NONE
  INTEGER :: ch3,ch2, ket,ket1, i,j,k, iind,jind, dense
  REAL(dp) :: phase

  DO ch3 = ch3_preom_min, ch3_preom_max
     DO iind = 1, klimit_preom3(ch3)
        i   = klist_preom3(ch3)%ival2(iind,1)
        ch2 = klist_preom3(ch3)%ival2(iind,2)
        DO ket = 1, rows_preom3(ch3)%r(iind)%n
           j = lookup_2b_configs(1,ch2)%ival2(1,rows_preom3(ch3)%r(iind)%row(ket))
           k = lookup_2b_configs(1,ch2)%ival2(2,rows_preom3(ch3)%r(iind)%row(ket))
           IF ( i < j ) cycle
           jind  = rows_preom3(ch3)%inv(j)
           dense = hh_config_2b%ival2(i,k)
           phase = 1.d0
           IF ( i < k ) phase = -1.d0
           ket1 = 0
           IF ( jind > 0 ) ket1 = rows_preom3(ch3)%r(jind)%inv(dense)
           IF ( ket1 == 0 ) then
              write(6,*) 'expand_preom_2p3h: no unique row for', i, j, k
              CALL mpi_abort(mpi_comm_world, 1, ierror)
           end IF
           r3_preom(ch3)%val1(iind)%cval(:,ket) = phase * r3_preom(ch3)%val1(jind)%cval(:,ket1)
        end DO
     end DO
  end DO

end SUBROUTINE expand_preom_2p3h


SUBROUTINE r2_preom_cross_recouple
  use parallel
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE mpi_check
  
  IMPLICIT NONE
  INTEGER :: ch,ch2, ket, bra2,ket2
  INTEGER :: ket_min,ket_max
  INTEGER :: b,i,j
  REAL(dp) :: phase

  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_preom_ind_cross(2*ch2) == 0 ) cycle
     
     r2_preom_cross(ch2)%cval = 0.d0
     
     IF ( check_my_channel_preom_hhp_cross(ch2) == 0 ) cycle
     ket_min = mapping_preom_hhp_cross(iam+1,ch2,2)
     ket_max = mapping_preom_hhp_cross(iam+1,ch2,3)

     DO bra2 = 1, 2
        i = r2_preom_ind_cross(2*(ch2-1)+bra2)
        DO ket2 = ket_min, ket_max
           j   = lookup_2bcross_configs(2,ch2)%ival2(1,ket2)
           b   = lookup_2bcross_configs(2,ch2)%ival2(2,ket2)

           ch = hh_channel_2b%ival2(i,j)
           IF ( ch == 0 ) cycle
           phase = 1
           ket = hh_config_2b%ival2(i,j)
           IF ( j < i ) phase = -phase
           IF ( all_orbit%sz(b) == -1 ) then
              r2_preom_cross(ch2)%cval(bra2,ket2) = phase*r2_preom(ch)%cval(1,ket)
           ELSE
              r2_preom_cross(ch2)%cval(bra2,ket2) = phase*r2_preom(ch)%cval(2,ket)
           end IF
        end DO
     end DO
  end DO
  
  CALL mpi_barrier(mpi_comm_world,ierror)
  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_preom_ind_cross(2*ch2) == 0 ) cycle
     CALL mpi_allreduce(mpi_in_place,r2_preom_cross(ch2)%cval,size(r2_preom_cross(ch2)%cval),&
          mpi_complex16,mpi_sum,mpi_comm_world,ierror)
     CALL check_mpi(ierror, 'r2_preom_cross_recouple', 'allreduce')
  end DO
  
END SUBROUTINE r2_preom_cross_recouple


SUBROUTINE r2_preom_add_cross
  use parallel
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE ang_mom_functions
  USE mpi_check
  
  IMPLICIT NONE
  INTEGER :: ch,ch2, bra,ket, ket2
  INTEGER :: ket_min,ket_max
  INTEGER :: b,i,j
  
  CALL mpi_barrier(mpi_comm_world,ierror)
  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_preom_ind_cross(2*ch2) == 0 ) cycle
     CALL mpi_allreduce(mpi_in_place,r2_preom_eqn_cross(ch2)%cval,size(r2_preom_eqn_cross(ch2)%cval),&
          mpi_complex16,mpi_sum,mpi_comm_world,ierror)
     CALL check_mpi(ierror, 'r2_preom_add_cross', 'allreduce')
  end DO

  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(1,ch) == 0 ) cycle
     IF ( r2_preom_ind(2*ch) == 0 ) cycle
     
     IF ( check_my_channel_preom_phh(ch) == 0 ) cycle
     ket_min = mapping_preom_phh(iam+1,ch,2)
     ket_max = mapping_preom_phh(iam+1,ch,3)

     DO ket = ket_min, ket_max
        i   = lookup_2b_configs(1,ch)%ival2(1,ket)
        j   = lookup_2b_configs(1,ch)%ival2(2,ket)
        DO bra = 1, 2
           b = r2_preom_ind(2*(ch-1)+bra)
           ch2 = hp_channel_2bcross%ival2(j,b)
           IF ( ch2 == 0 ) cycle
           ket2 = hp_config_2bcross%ival2(j,b)
           IF ( all_orbit%sz(i) == -1 ) then
              r2_preom_eqn(ch)%cval(bra,ket) = r2_preom_eqn(ch)%cval(bra,ket) + r2_preom_eqn_cross(ch2)%cval(1,ket2)
           ELSE
              r2_preom_eqn(ch)%cval(bra,ket) = r2_preom_eqn(ch)%cval(bra,ket) + r2_preom_eqn_cross(ch2)%cval(2,ket2)
           end IF
        end DO
        ! P(ij)
        DO bra = 1, 2
           b = r2_preom_ind(2*(ch-1)+bra)
           ch2 = hp_channel_2bcross%ival2(i,b)
           IF ( ch2 == 0 ) cycle
           ket2 = hp_config_2bcross%ival2(i,b)
           IF ( all_orbit%sz(j) == -1 ) then
              r2_preom_eqn(ch)%cval(bra,ket) = r2_preom_eqn(ch)%cval(bra,ket) - r2_preom_eqn_cross(ch2)%cval(1,ket2)
           ELSE
              r2_preom_eqn(ch)%cval(bra,ket) = r2_preom_eqn(ch)%cval(bra,ket) - r2_preom_eqn_cross(ch2)%cval(2,ket2)
           end IF
        end DO
     end DO
  end DO
  
END SUBROUTINE r2_preom_add_cross


SUBROUTINE deallocate_preom
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE mpi_check

  IMPLICIT NONE
  INTEGER :: ch1, ch2

  CALL deallocate_hbar1b_I2
  CALL deallocate_hbar1b_I3
  CALL deallocate_hbar2b_I4pr
  CALL deallocate_hbar2b_I5pr_cross
  CALL deallocate_hbar2b_I7pr
  CALL deallocate_hbar3b_preom

  DEALLOCATE( r1_preom_ind )
  DEALLOCATE( r1_preom )
  DEALLOCATE( r1_preom_eqn )

  DO ch1 = 1, channels_2b%number_confs
     IF ( number_2b(1,ch1) == 0 ) cycle
     IF ( r2_preom_ind(2*ch1) == 0 ) cycle
     DEALLOCATE( r2_preom(ch1)%cval )
     DEALLOCATE( r2_preom_eqn(ch1)%cval )
  end DO
  DEALLOCATE( r2_preom )
  DEALLOCATE( r2_preom_eqn )
  DEALLOCATE( r2_preom_ind ) !!

  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_preom_ind_cross(2*ch2) == 0 ) cycle
     DEALLOCATE( r2_preom_cross(ch2)%cval )
     DEALLOCATE( r2_preom_eqn_cross(ch2)%cval )
  end DO
  DEALLOCATE( r2_preom_cross )
  DEALLOCATE( r2_preom_eqn_cross )
  DEALLOCATE( r2_preom_ind_cross ) !!

  DEALLOCATE( mapping_preom_phh )
  DEALLOCATE( check_my_channel_preom_phh )
  DEALLOCATE( mapping_preom_hhp_cross )
  DEALLOCATE( check_my_channel_preom_hhp_cross )

  DEALLOCATE( eom%all_starts )
  DEALLOCATE( eom%all_stops )

  IF ( eom_approx > 0 ) then
     DEALLOCATE( r3_preom, rows_preom3, klist_preom3, klimit_preom3 )
     DEALLOCATE( channels_preom3%config_NxNyNz_Tz, ch1_preom3, n3_preom3 )
  end IF

end SUBROUTINE deallocate_preom


! Layout check: label every unique <bc|r|ijk> by its indices, populate (with expansion), compare every
! stored row with the antisymmetry of its label, collect back and compare with the input vector.
SUBROUTINE check_preom3_layout
  USE parallel
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE mpi_check

  IMPLICIT NONE
  INTEGER :: ch1,ch2,ch3, iind, bra,ket, b,c,i,j,k
  INTEGER(i8) :: ii
  REAL(dp) :: err(2)
  COMPLEX(dpc), ALLOCATABLE :: vin(:), vout(:)

  ALLOCATE( vin(eom%my_start:eom%my_stop), vout(eom%my_start:eom%my_stop) )
  vin = 0.d0
  ii = max(eom_ndim2, eom%my_start-1)
  DO ch3 = ch3_preom_min, ch3_preom_max
     ch1 = ch1_preom3(ch3)
     DO iind = 1, klimit_preom3(ch3)
        i   = klist_preom3(ch3)%ival2(iind,1)
        ch2 = klist_preom3(ch3)%ival2(iind,2)
        DO ket = 1, rows_preom3(ch3)%r(iind)%n
           j = lookup_2b_configs(1,ch2)%ival2(1,rows_preom3(ch3)%r(iind)%row(ket))
           k = lookup_2b_configs(1,ch2)%ival2(2,rows_preom3(ch3)%r(iind)%row(ket))
           IF ( i > j ) cycle
           DO bra = 1, number_2b(3,ch1)
              b = lookup_2b_configs(3,ch1)%ival2(1,bra)
              c = lookup_2b_configs(3,ch1)%ival2(2,bra)
              ii = ii + 1
              vin(ii) = label(i,j,k,b,c)
           end DO
        end DO
     end DO
  end DO

  CALL populate_preom(eom%my_start, eom%my_stop, vin)
  err = 0.d0
  DO ch3 = ch3_preom_min, ch3_preom_max
     ch1 = ch1_preom3(ch3)
     DO iind = 1, klimit_preom3(ch3)
        i   = klist_preom3(ch3)%ival2(iind,1)
        ch2 = klist_preom3(ch3)%ival2(iind,2)
        DO ket = 1, rows_preom3(ch3)%r(iind)%n
           j = lookup_2b_configs(1,ch2)%ival2(1,rows_preom3(ch3)%r(iind)%row(ket))
           k = lookup_2b_configs(1,ch2)%ival2(2,rows_preom3(ch3)%r(iind)%row(ket))
           DO bra = 1, number_2b(3,ch1)
              b = lookup_2b_configs(3,ch1)%ival2(1,bra)
              c = lookup_2b_configs(3,ch1)%ival2(2,bra)
              err(1) = max( err(1), abs(r3_preom(ch3)%val1(iind)%cval(bra,ket) - label(i,j,k,b,c)) )
           end DO
        end DO
     end DO
  end DO

  ! populate_preom_vec reads the R3 (eqn) amplitudes, here still the populated ones
  r1_preom_eqn = 0.d0
  DO ch1 = 1, channels_2b%number_confs
     IF ( number_2b(1,ch1) == 0 ) cycle
     IF ( r2_preom_ind(2*ch1) == 0 ) cycle
     r2_preom_eqn(ch1)%cval = 0.d0
  end DO
  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_preom_ind_cross(2*ch2) == 0 ) cycle
     r2_preom_eqn_cross(ch2)%cval = 0.d0
  end DO
  CALL populate_preom_vec(eom%my_start, eom%my_stop, vout)
  IF ( eom%my_stop >= eom%my_start ) err(2) = maxval( abs(vout - vin) )
  CALL mpi_allreduce(mpi_in_place,err,2,mpi_real8,mpi_max,mpi_comm_world,ierror)
  CALL check_mpi(ierror, 'check_preom3_layout', 'allreduce')
  IF ( iam == 0 ) write(6,'(A,2ES10.2)') ' PR-EOM3 layout check (antisymmetry, round trip):', err
  DEALLOCATE( vin, vout )

CONTAINS

  ! antisymmetric label: sign of the permutation sorting (p,q,r) and (s,t), times an index code
  COMPLEX(dpc) FUNCTION label(p,q,r,s,t)
    INTEGER, INTENT(IN) :: p,q,r,s,t
    INTEGER :: x(3), y(2), tmp, sgn, m, n
    x = (/ p, q, r /)
    y = (/ s, t /)
    sgn = 1
    DO m = 1, 2
       DO n = 1, 3-m
          IF ( x(n) > x(n+1) ) then
             tmp = x(n); x(n) = x(n+1); x(n+1) = tmp; sgn = -sgn
          end IF
       end DO
    end DO
    IF ( y(1) > y(2) ) then
       tmp = y(1); y(1) = y(2); y(2) = tmp; sgn = -sgn
    end IF
    label = sgn * dcmplx( x(1) + 1.d-3*x(2) + 1.d-6*x(3), y(1) + 1.d-3*y(2) )
  END FUNCTION label

end SUBROUTINE check_preom3_layout
