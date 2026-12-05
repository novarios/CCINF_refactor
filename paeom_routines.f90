
SUBROUTINE setup_paeom_amplitudes(ndim)
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE ang_mom_functions
  USE mem_tracker
  USE mpi_check
  
  IMPLICIT NONE
  INTEGER(i8), intent(out) :: ndim
  INTEGER :: ch,ch2, bra_confs,ket_confs
  INTEGER :: Nx,Ny,Nz,Tz
  INTEGER :: a, nxa,nya,nza,tza
  INTEGER :: i, nxi,nyi,nzi,tzi

  IF ( iam == 0 ) write(6,*) 'Setting up PA-EOM structures...'

  ! 1p + 2p1h dimension
  ndim = 0

  ! find PA-EOM indices
  ALLOCATE( r1_paeom_ind(2) ) ! spin-up/spin-down
  r1_paeom_ind = 0
  CALL mem_register('paeom2', REAL(2 * 4.d0, dp))
  DO a = below_ef+1, tot_orbs
     nxa = all_orbit%nx(a)
     nya = all_orbit%ny(a)
     nza = all_orbit%nz(a)
     tza = all_orbit%tz(a)
     IF ( nxa /= nx_paeom ) cycle
     IF ( nya /= ny_paeom ) cycle
     IF ( nza /= nz_paeom ) cycle
     IF ( tza /= tz_paeom ) cycle
     ndim = ndim + 1
     r1_paeom_ind(ndim) = a
  end DO
  
  ! setup 1p-amplitudes
  ALLOCATE( r1_paeom(2) )
  ALLOCATE( r1_paeom_eqn(2) )
  r1_paeom = 0.d0
  r1_paeom_eqn = 0.d0
  CALL mem_register('paeom2', REAL(4 * 16.d0, dp))

  ! find PA-EOM indices
  ALLOCATE( r2_paeom_ind(2*channels_2b%number_confs) )
  r2_paeom_ind = 0
  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(3,ch) == 0 ) cycle
     Nx = channels_2b%config_NxNyNz_Tz(ch*4-3)
     Ny = channels_2b%config_NxNyNz_Tz(ch*4-2)
     Nz = channels_2b%config_NxNyNz_Tz(ch*4-1)
     Tz = channels_2b%config_NxNyNz_Tz(ch*4)
     DO i = 1, below_ef
        nxi = all_orbit%nx(i)
        nyi = all_orbit%ny(i)
        nzi = all_orbit%nz(i)
        tzi = all_orbit%tz(i)
        IF ( Nx - nxi /= nx_paeom ) cycle
        IF ( Ny - nyi /= ny_paeom ) cycle
        IF ( Nz - nzi /= nz_paeom ) cycle
        IF ( 2*Tz - tzi /= tz_paeom ) cycle
        ndim = ndim + number_2b(3,ch)
        IF ( all_orbit%sz(i) == -1 ) r2_paeom_ind(2*ch-1) = i
        IF ( all_orbit%sz(i) == 1  ) r2_paeom_ind(2*ch)   = i
     end DO
  end DO
  
  ! setup 2p1h-amplitudes
  ALLOCATE( r2_paeom(channels_2b%number_confs) )
  ALLOCATE( r2_paeom_eqn(channels_2b%number_confs) )
  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(3,ch) == 0 ) cycle
     IF ( r2_paeom_ind(2*ch) == 0 ) cycle
     bra_confs = number_2b(3,ch)
     
     ALLOCATE( r2_paeom(ch)%cval(bra_confs,2) )
     ALLOCATE( r2_paeom_eqn(ch)%cval(bra_confs,2) )
     r2_paeom(ch)%cval = 0.d0
     r2_paeom_eqn(ch)%cval = 0.d0
     CALL mem_register('paeom2', REAL(2 * bra_confs*2 * 16.d0, dp))
  end DO

  ! find PA-EOM indices
  ALLOCATE( r2_paeom_ind_cross(2*channels_2bcross%number_confs) )
  r2_paeom_ind_cross = 0
  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     Nx = channels_2bcross%config_NxNyNz_Tz(ch2*4-3)
     Ny = channels_2bcross%config_NxNyNz_Tz(ch2*4-2)
     Nz = channels_2bcross%config_NxNyNz_Tz(ch2*4-1)
     Tz = channels_2bcross%config_NxNyNz_Tz(ch2*4)
     DO a = below_ef+1, tot_orbs
        nxa = all_orbit%nx(a)
        nya = all_orbit%ny(a)
        nza = all_orbit%nz(a)
        tza = all_orbit%tz(a)
        IF ( nxa - Nx /= nx_paeom ) cycle
        IF ( nya - Ny /= ny_paeom ) cycle
        IF ( nza - Nz /= nz_paeom ) cycle
        IF ( tza - 2*Tz /= tz_paeom ) cycle
        IF ( all_orbit%sz(a) == -1 ) r2_paeom_ind_cross(2*ch2-1) = a
        IF ( all_orbit%sz(a) == 1  ) r2_paeom_ind_cross(2*ch2)   = a
     end DO
  end DO

  ! setup 2p1h-cross-amplitudes
  ALLOCATE( r2_paeom_cross(channels_2bcross%number_confs) )
  ALLOCATE( r2_paeom_eqn_cross(channels_2bcross%number_confs) )
  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_paeom_ind_cross(2*ch2) == 0 ) cycle
     ket_confs = number_2bcross(2,ch2)
     
     ALLOCATE( r2_paeom_cross(ch2)%cval(2,ket_confs) )
     ALLOCATE( r2_paeom_eqn_cross(ch2)%cval(2,ket_confs) )
     r2_paeom_cross(ch2)%cval = 0.d0
     r2_paeom_eqn_cross(ch2)%cval = 0.d0
     CALL mem_register('paeom2', REAL(2 * 2*ket_confs * 16.d0, dp))
  end DO

  CALL setup_proc_mappings_paeom
  IF ( iam == 0 ) write(6,'(A19,26x,I14)') 'PA-EOM2 dimension:', ndim
  ! [old memory print removed - replaced by mem_report]
  IF ( iam == 0 ) write(6,*)
  
end SUBROUTINE setup_paeom_amplitudes


SUBROUTINE setup_paeom3_amplitudes(ndim3)
  USE parallel
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE mem_tracker
  USE mpi_check

  IMPLICIT NONE
  INTEGER(i8), INTENT(OUT) :: ndim3
  INTEGER :: ch1,ch2,ch3, nch3, a,b,c, bra, nrow,nrow_u, ket_confs, aind, n
  INTEGER :: nx3,ny3,nz3,tz3, Nx1,Ny1,Nz1,Tz1, Nlo,Nhi,Tlo,Thi, olo,ohi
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

  ! ppp cells: (stored, unique) element counts, pp channels split over ranks
  olo = minval( (/ all_orbit%nx(below_ef+1:tot_orbs), all_orbit%ny(below_ef+1:tot_orbs), all_orbit%nz(below_ef+1:tot_orbs) /) )
  ohi = maxval( (/ all_orbit%nx(below_ef+1:tot_orbs), all_orbit%ny(below_ef+1:tot_orbs), all_orbit%nz(below_ef+1:tot_orbs) /) )
  n3lo = Nlo + olo
  n3hi = Nhi + ohi
  t3lo = 2*Tlo - 1
  t3hi = 2*Thi + 1
  ALLOCATE( cnt(2, n3lo:n3hi, n3lo:n3hi, n3lo:n3hi, t3lo:t3hi) )
  cnt = 0
  DO ch1 = 1, channels_2b%number_confs
     IF ( number_2b(3,ch1) == 0 ) cycle
     IF ( mod(ch1-1, num_procs) /= iam ) cycle
     Nx1 = channels_2b%config_NxNyNz_Tz(4*ch1-3)
     Ny1 = channels_2b%config_NxNyNz_Tz(4*ch1-2)
     Nz1 = channels_2b%config_NxNyNz_Tz(4*ch1-1)
     Tz1 = channels_2b%config_NxNyNz_Tz(4*ch1)
     DO a = below_ef+1, tot_orbs
        nx3 = Nx1 + all_orbit%nx(a)
        ny3 = Ny1 + all_orbit%ny(a)
        nz3 = Nz1 + all_orbit%nz(a)
        tz3 = 2*Tz1 + all_orbit%tz(a)
        ch2 = hh_ch(nx3, ny3, nz3, tz3)
        IF ( ch2 == 0 ) cycle
        CALL count_rows(a, ch1, nrow, nrow_u)
        cnt(1,nx3,ny3,nz3,tz3) = cnt(1,nx3,ny3,nz3,tz3) + int(nrow,8)*int(number_2b(1,ch2),8)
        cnt(2,nx3,ny3,nz3,tz3) = cnt(2,nx3,ny3,nz3,tz3) + int(nrow_u,8)*int(number_2b(1,ch2),8)
     end DO
  end DO
  CALL mpi_allreduce(mpi_in_place,cnt,size(cnt),mpi_integer8,mpi_sum,mpi_comm_world,ierror)
  CALL check_mpi(ierror, 'setup_paeom3_amplitudes', 'allreduce')

  ! ch3 channels in cell order
  nch3 = count( cnt(1,:,:,:,:) > 0 )
  channels_paeom3%number_confs = nch3
  ALLOCATE( channels_paeom3%config_NxNyNz_Tz(4*nch3) )
  ALLOCATE( ch2_paeom3(nch3), n3_paeom3(2,nch3), owner(nch3) )
  CALL mem_register('paeom3', REAL(nch3 * 7 * 4.d0, dp))
  ch3 = 0
  DO nx3 = n3lo, n3hi
     DO ny3 = n3lo, n3hi
        DO nz3 = n3lo, n3hi
           DO tz3 = t3lo, t3hi
              IF ( cnt(1,nx3,ny3,nz3,tz3) == 0 ) cycle
              ch3 = ch3 + 1
              channels_paeom3%config_NxNyNz_Tz(4*ch3-3:4*ch3) = (/ nx3, ny3, nz3, tz3 /)
              ch2_paeom3(ch3) = hh_ch(nx3, ny3, nz3, tz3)
              n3_paeom3(:,ch3) = cnt(:,nx3,ny3,nz3,tz3)
           end DO
        end DO
     end DO
  end DO
  ndim3 = sum( n3_paeom3(2,:) )
  tot = sum( n3_paeom3(1,:) )

  ! whole channels, contiguous per rank, balanced on stored elements
  per_proc = max( REAL(tot,dp), 1.d0 ) / REAL(num_procs,dp)
  cum = 0
  DO ch3 = 1, nch3
     owner(ch3) = min( num_procs-1, int( (REAL(cum,dp) + 0.5d0*REAL(n3_paeom3(1,ch3),dp)) / per_proc ) )
     cum = cum + n3_paeom3(1,ch3)
  end DO
  ch3_paeom_min = 1
  ch3_paeom_max = 0
  DO ch3 = 1, nch3
     IF ( owner(ch3) /= iam ) cycle
     IF ( ch3_paeom_max == 0 ) ch3_paeom_min = ch3
     ch3_paeom_max = ch3
  end DO

  ! local blocks: a -> rows (bc) of r3_paeom(ch3)%val1(aind)%cval(row, jk)
  ALLOCATE( clist_paeom3(ch3_paeom_min:ch3_paeom_max), climit_paeom3(ch3_paeom_min:ch3_paeom_max) )
  ALLOCATE( rows_paeom3(ch3_paeom_min:ch3_paeom_max), r3_paeom(ch3_paeom_min:ch3_paeom_max) )
  mine = 0
  DO ch3 = ch3_paeom_min, ch3_paeom_max
     nx3 = channels_paeom3%config_NxNyNz_Tz(4*ch3-3)
     ny3 = channels_paeom3%config_NxNyNz_Tz(4*ch3-2)
     nz3 = channels_paeom3%config_NxNyNz_Tz(4*ch3-1)
     tz3 = channels_paeom3%config_NxNyNz_Tz(4*ch3)
     ket_confs = number_2b(1,ch2_paeom3(ch3))

     n = 0
     DO a = below_ef+1, tot_orbs
        ch1 = pp_ch(a)
        IF ( ch1 == 0 ) cycle
        CALL count_rows(a, ch1, nrow, nrow_u)
        IF ( nrow > 0 ) n = n + 1
     end DO
     climit_paeom3(ch3) = n
     ALLOCATE( clist_paeom3(ch3)%ival2(n,2) )
     ALLOCATE( rows_paeom3(ch3)%r(n), rows_paeom3(ch3)%inv(below_ef+1:tot_orbs) )
     ALLOCATE( r3_paeom(ch3)%val1(n) )
     rows_paeom3(ch3)%inv = 0
     CALL mem_register('paeom3', REAL((3*n + tot_orbs-below_ef) * 4.d0, dp))

     aind = 0
     DO a = below_ef+1, tot_orbs
        ch1 = pp_ch(a)
        IF ( ch1 == 0 ) cycle
        CALL count_rows(a, ch1, nrow, nrow_u)
        IF ( nrow == 0 ) cycle
        aind = aind + 1
        clist_paeom3(ch3)%ival2(aind,1) = a
        clist_paeom3(ch3)%ival2(aind,2) = ch1
        rows_paeom3(ch3)%inv(a) = aind
        rows_paeom3(ch3)%r(aind)%n = nrow
        ALLOCATE( rows_paeom3(ch3)%r(aind)%row(nrow), rows_paeom3(ch3)%r(aind)%inv(number_2b(3,ch1)) )
        rows_paeom3(ch3)%r(aind)%inv = 0
        nrow = 0
        DO bra = 1, number_2b(3,ch1)
           b = lookup_2b_configs(3,ch1)%ival2(1,bra)
           c = lookup_2b_configs(3,ch1)%ival2(2,bra)
           IF ( a == b .or. a == c ) cycle
           IF ( cut3b(a,b,c) ) cycle
           nrow = nrow + 1
           rows_paeom3(ch3)%r(aind)%row(nrow) = bra
           rows_paeom3(ch3)%r(aind)%inv(bra) = nrow
        end DO
        CALL mem_register('paeom3', REAL((nrow + number_2b(3,ch1)) * 4.d0, dp))
        ALLOCATE( r3_paeom(ch3)%val1(aind)%cval(nrow,ket_confs) )
        r3_paeom(ch3)%val1(aind)%cval = 0.d0
        CALL mem_register('paeom3', REAL(nrow,dp) * REAL(ket_confs,dp) * 16.d0)
     end DO
     mine = mine + n3_paeom3(:,ch3)
  end DO

  maxmine = mine(1)
  CALL mpi_allreduce(mpi_in_place,maxmine,1,mpi_integer8,mpi_max,mpi_comm_world,ierror)
  CALL check_mpi(ierror, 'setup_paeom3_amplitudes', 'allreduce')
  IF ( iam == 0 ) then
     write(6,'(A19,26x,I14)') 'PA-EOM3 dimension:', ndim3
     write(6,'(A23,22x,I14,A10,I8,A10)') 'PA-EOM3 stored (r3):', tot, ' in', nch3, ' channels'
     write(6,'(A30,15x,F14.2)') 'PA-EOM3 max/mean rank stored:', REAL(maxmine,dp) / max(REAL(tot,dp)/num_procs, 1.d0)
  end IF
  CALL mem_report('PA-EOM3 amplitudes')
  DEALLOCATE( ch2b, cnt, owner )

CONTAINS

  ! hh channel of the kets for ppp cell (x,y,z,t): cell - target
  INTEGER FUNCTION hh_ch(x, y, z, t)
    INTEGER, INTENT(IN) :: x, y, z, t
    INTEGER :: Nx2, Ny2, Nz2, Tz2
    hh_ch = 0
    Nx2 = x - nx_paeom
    Ny2 = y - ny_paeom
    Nz2 = z - nz_paeom
    IF ( mod(t - tz_paeom, 2) /= 0 ) return
    Tz2 = (t - tz_paeom)/2
    IF ( min(Nx2,Ny2,Nz2) < Nlo .or. max(Nx2,Ny2,Nz2) > Nhi .or. Tz2 < Tlo .or. Tz2 > Thi ) return
    hh_ch = ch2b(Nx2, Ny2, Nz2, Tz2)
    IF ( hh_ch == 0 ) return
    IF ( number_2b(1,hh_ch) == 0 ) hh_ch = 0
  END FUNCTION hh_ch

  ! pp channel of (bc) for lone particle a in the current cell (nx3,ny3,nz3,tz3)
  INTEGER FUNCTION pp_ch(p)
    INTEGER, INTENT(IN) :: p
    INTEGER :: Nx2, Ny2, Nz2, Tz2
    pp_ch = 0
    Nx2 = nx3 - all_orbit%nx(p)
    Ny2 = ny3 - all_orbit%ny(p)
    Nz2 = nz3 - all_orbit%nz(p)
    IF ( mod(tz3 - all_orbit%tz(p), 2) /= 0 ) return
    Tz2 = (tz3 - all_orbit%tz(p))/2
    IF ( min(Nx2,Ny2,Nz2) < Nlo .or. max(Nx2,Ny2,Nz2) > Nhi .or. Tz2 < Tlo .or. Tz2 > Thi ) return
    pp_ch = ch2b(Nx2, Ny2, Nz2, Tz2)
    IF ( pp_ch == 0 ) return
    IF ( number_2b(3,pp_ch) == 0 ) pp_ch = 0
  END FUNCTION pp_ch

  ! stored (bc) rows for lone particle p: Pauli-allowed and inside the cut; unique ones have p < b
  SUBROUTINE count_rows(p, ch, nr, nu)
    INTEGER, INTENT(IN) :: p, ch
    INTEGER, INTENT(OUT) :: nr, nu
    INTEGER :: br, q, r
    nr = 0
    nu = 0
    DO br = 1, number_2b(3,ch)
       q = lookup_2b_configs(3,ch)%ival2(1,br)
       r = lookup_2b_configs(3,ch)%ival2(2,br)
       IF ( p == q .or. p == r ) cycle
       IF ( cut3b(p,q,r) ) cycle
       nr = nr + 1
       IF ( p < q ) nu = nu + 1
    end DO
  END SUBROUTINE count_rows

end SUBROUTINE setup_paeom3_amplitudes


! Target partners and <ab|v|de> for the R3 <-- R1 intermediates. V2(pppp) is only stored for the
! channels that connect to pphh, so the pp slice is computed here, as in build_hbar2b_I3pa.
SUBROUTINE setup_paeom3_vertex
  USE parallel
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE chiral_potentials
  USE mem_tracker
  USE mpi_check

  IMPLICIT NONE
  INTEGER :: ch, nch, bra, iq, dind, a,b,d,e,h,j
  COMPLEX(dpc) :: v2b, v3b

  nch = channels_2b%number_confs
  ALLOCATE( e_paeom3(nch), j_paeom3(nch), v2b_pppp_paeom3(nch) )
  DO dind = 1, 2
     d = r1_paeom_ind(dind)
     DO e = below_ef+1, tot_orbs
        IF ( e == d ) cycle
        ch = pp_channel_2b%ival2(d,e)
        IF ( ch > 0 ) CALL add_partner(e_paeom3(ch), e)
     end DO
     DO j = 1, below_ef
        ch = hp_channel_2b%ival2(j,d)
        IF ( ch > 0 ) CALL add_partner(j_paeom3(ch), j)
     end DO
  end DO

  ! <ab|v|de>
  DO ch = 1, nch
     IF ( e_paeom3(ch)%n == 0 ) cycle
     ALLOCATE( v2b_pppp_paeom3(ch)%cval3(number_2b(3,ch), e_paeom3(ch)%n, 2) )
     v2b_pppp_paeom3(ch)%cval3 = 0.d0
     CALL mem_register('paeom3', REAL(size(v2b_pppp_paeom3(ch)%cval3) * 16.d0, dp))
     IF ( mod(ch-1, num_procs) /= iam ) cycle
     !$omp parallel do default(shared) private(bra,iq,dind, a,b,d,e,h, v2b,v3b) schedule(dynamic)
     DO bra = 1, number_2b(3,ch)
        a = lookup_2b_configs(3,ch)%ival2(1,bra)
        b = lookup_2b_configs(3,ch)%ival2(2,bra)
        DO iq = 1, e_paeom3(ch)%n
           e = e_paeom3(ch)%idx(iq)
           DO dind = 1, 2
              d = r1_paeom_ind(dind)
              IF ( d == e ) cycle
              IF ( pp_channel_2b%ival2(d,e) /= ch ) cycle
              v2b = v2int(a,b,d,e)
              v3b = 0.d0
              IF ( tnf_approx > 0 ) then
                 DO h = 1, below_ef
                    v3b = v3b + v3int(a,b,h,d,e,h)
                 end DO
              end IF
              v2b_pppp_paeom3(ch)%cval3(bra,iq,dind) = v2b + v3b
           end DO
        end DO
     end DO
     !$omp end parallel do
  end DO
  DO ch = 1, nch
     IF ( e_paeom3(ch)%n == 0 ) cycle
     CALL mpi_allreduce(mpi_in_place,v2b_pppp_paeom3(ch)%cval3,size(v2b_pppp_paeom3(ch)%cval3),&
          mpi_complex16,mpi_sum,mpi_comm_world,ierror)
     CALL check_mpi(ierror, 'setup_paeom3_vertex', 'allreduce')
  end DO

CONTAINS

  SUBROUTINE add_partner(list, q)
    TYPE(index_list), INTENT(INOUT) :: list
    INTEGER, INTENT(IN) :: q
    INTEGER, ALLOCATABLE :: tmp(:)

    IF ( list%n > 0 ) then
       IF ( any(list%idx(1:list%n) == q) ) return
    end IF
    ALLOCATE( tmp(list%n+1) )
    IF ( list%n > 0 ) tmp(1:list%n) = list%idx(1:list%n)
    tmp(list%n+1) = q
    CALL move_alloc(tmp, list%idx)
    list%n = list%n + 1

  end SUBROUTINE add_partner

end SUBROUTINE setup_paeom3_vertex


SUBROUTINE populate_paeom(ndim1, ndim2, vecin)
  USE parallel
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE mpi_check

  IMPLICIT NONE
  INTEGER(i8), INTENT(in) :: ndim1, ndim2
  COMPLEX(dpc), INTENT(in) :: vecin(ndim1:ndim2)
  INTEGER :: ch, ch1,ch3
  INTEGER :: bra,ket, bra_confs,ket_confs
  INTEGER :: a,b, aind
  INTEGER(i8) :: ii

  IF ( iam == 0 ) WRITE(6,*) "...Distributing right EOM vector..."

  r1_paeom = 0.d0
  ii = 1
  IF ( eom%my_start <= ii .and. ii <= eom%my_stop ) then
     r1_paeom(ii) = vecin(ii)
  end IF
  ii = ii + 1
  IF ( eom%my_start <= ii .and. ii <= eom%my_stop ) then
     r1_paeom(ii) = vecin(ii)
  end IF
  CALL mpi_allreduce(mpi_in_place,r1_paeom,size(r1_paeom),mpi_complex16,mpi_sum,mpi_comm_world,ierror)
  CALL check_mpi(ierror, 'populate_paeom', 'allreduce')

  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(3,ch) == 0 ) cycle
     IF ( r2_paeom_ind(2*ch) == 0 ) cycle
     bra_confs = number_2b(3,ch)
     r2_paeom(ch)%cval = 0.d0
     DO bra = 1, bra_confs
        DO ket = 1, 2
           ii = ii + 1
           IF ( eom%my_start <= ii .and. ii <= eom%my_stop ) then
              r2_paeom(ch)%cval(bra,ket) = vecin(ii)
           end IF
        end DO
     end DO
     CALL mpi_allreduce(mpi_in_place,r2_paeom(ch)%cval,size(r2_paeom(ch)%cval),mpi_complex16,mpi_sum,mpi_comm_world,ierror)
     CALL check_mpi(ierror, 'populate_paeom', 'allreduce')
  end DO

  CALL r2_paeom_cross_recouple
  CALL mpi_barrier(mpi_comm_world,ierror)

  IF ( eom_approx > 0 ) then

     ! unique a < b < c rows of the local channels, then the a > b copies
     ii = max(eom_ndim2, eom%my_start-1)
     DO ch3 = ch3_paeom_min, ch3_paeom_max
        ket_confs = number_2b(1,ch2_paeom3(ch3))
        DO aind = 1, climit_paeom3(ch3)
           a   = clist_paeom3(ch3)%ival2(aind,1)
           ch1 = clist_paeom3(ch3)%ival2(aind,2)
           r3_paeom(ch3)%val1(aind)%cval = 0.d0
           DO bra = 1, rows_paeom3(ch3)%r(aind)%n
              b = lookup_2b_configs(3,ch1)%ival2(1,rows_paeom3(ch3)%r(aind)%row(bra))
              IF ( a > b ) cycle
              DO ket = 1, ket_confs
                 ii = ii + 1
                 r3_paeom(ch3)%val1(aind)%cval(bra,ket) = vecin(ii)
              end DO
           end DO
        end DO
     end DO
     CALL expand_paeom_3p2h

  end IF

  IF ( test == 4 ) CALL build_paeom_test

end SUBROUTINE populate_paeom


SUBROUTINE populate_paeom_vec(ndim1, ndim2, vecout)
  USE parallel
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE mpi_check

  IMPLICIT NONE
  INTEGER(i8), INTENT(in) :: ndim1, ndim2
  COMPLEX(dpc), INTENT(out) :: vecout(ndim1:ndim2)
  INTEGER :: ch, ch3, ch1, a,b, aind
  INTEGER :: bra,ket
  INTEGER :: bra_confs,ket_confs
  INTEGER(i8) :: ii

  IF ( iam == 0 ) WRITE(6,*) "...Collecting right EOM vector..."

  CALL r2_paeom_add_cross
  CALL mpi_barrier(mpi_comm_world,ierror)
  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(3,ch) == 0 ) cycle
     IF ( r2_paeom_ind(2*ch) == 0 ) cycle
     CALL mpi_allreduce(mpi_in_place,r2_paeom_eqn(ch)%cval,size(r2_paeom_eqn(ch)%cval),mpi_complex16,mpi_sum,mpi_comm_world,ierror)
     CALL check_mpi(ierror, 'populate_paeom_vec', 'allreduce')
  end DO


  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  IF ( test == 4 ) then
     CALL build_r1_paeom_eqn_test
     CALL build_r2_paeom_eqn_test
     IF ( eom_approx > 0 ) CALL build_r3_paeom_eqn_test
  end IF
  ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


  vecout = 0.d0

  ii = 1
  IF ( eom%my_start <= ii .and. ii <= eom%my_stop ) then
     vecout(ii) = r1_paeom_eqn(ii)
  end IF
  ii = ii + 1
  IF ( eom%my_start <= ii .and. ii <= eom%my_stop ) then
     vecout(ii) = r1_paeom_eqn(ii)
  end IF

  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(3,ch) == 0 ) cycle
     IF ( r2_paeom_ind(2*ch) == 0 ) cycle
     bra_confs = number_2b(3,ch)
     DO bra = 1, bra_confs
        DO ket = 1, 2
           ii = ii + 1
           IF ( eom%my_start <= ii .and. ii <= eom%my_stop ) then
              vecout(ii) = r2_paeom_eqn(ch)%cval(bra,ket)
           end IF
        end DO
     end DO
  end DO


  IF ( eom_approx > 0 ) then

     ii = max(eom_ndim2, eom%my_start-1)
     DO ch3 = ch3_paeom_min, ch3_paeom_max
        ket_confs = number_2b(1,ch2_paeom3(ch3))
        DO aind = 1, climit_paeom3(ch3)
           a   = clist_paeom3(ch3)%ival2(aind,1)
           ch1 = clist_paeom3(ch3)%ival2(aind,2)
           DO bra = 1, rows_paeom3(ch3)%r(aind)%n
              b = lookup_2b_configs(3,ch1)%ival2(1,rows_paeom3(ch3)%r(aind)%row(bra))
              IF ( a > b ) cycle
              DO ket = 1, ket_confs
                 ii = ii + 1
                 vecout(ii) = r3_paeom(ch3)%val1(aind)%cval(bra,ket)
              end DO
           end DO
        end DO
     end DO
     IF ( ii /= eom%my_stop ) then
        write(6,*) 'populate_paeom_vec: rank', iam, ' R3 count', ii, ' /= my_stop', eom%my_stop
        CALL mpi_abort(mpi_comm_world, 1, ierror)
     end IF

  end IF

end SUBROUTINE populate_paeom_vec


SUBROUTINE expand_paeom_3p2h
  USE parallel
  USE single_particle_orbits
  USE constants
  USE operator_storage
  USE configurations

  IMPLICIT NONE
  INTEGER :: ch3,ch1, bra,bra1, a,b,c, aind,bind, dense
  REAL(dp) :: phase

  DO ch3 = ch3_paeom_min, ch3_paeom_max
     DO aind = 1, climit_paeom3(ch3)
        a   = clist_paeom3(ch3)%ival2(aind,1)
        ch1 = clist_paeom3(ch3)%ival2(aind,2)
        DO bra = 1, rows_paeom3(ch3)%r(aind)%n
           b = lookup_2b_configs(3,ch1)%ival2(1,rows_paeom3(ch3)%r(aind)%row(bra))
           c = lookup_2b_configs(3,ch1)%ival2(2,rows_paeom3(ch3)%r(aind)%row(bra))
           IF ( a < b ) cycle
           bind  = rows_paeom3(ch3)%inv(b)
           dense = pp_config_2b%ival2(a,c)
           phase = 1.d0
           IF ( a < c ) phase = -1.d0
           bra1 = 0
           IF ( bind > 0 ) bra1 = rows_paeom3(ch3)%r(bind)%inv(dense)
           IF ( bra1 == 0 ) then
              write(6,*) 'expand_paeom_3p2h: no unique row for', a, b, c
              CALL mpi_abort(mpi_comm_world, 1, ierror)
           end IF
           r3_paeom(ch3)%val1(aind)%cval(bra,:) = phase * r3_paeom(ch3)%val1(bind)%cval(bra1,:)
        end DO
     end DO
  end DO

end SUBROUTINE expand_paeom_3p2h


SUBROUTINE r2_paeom_cross_recouple
  use parallel
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE mpi_check
  
  IMPLICIT NONE
  INTEGER :: ch,ch2, bra, bra2,ket2
  INTEGER :: ket_min,ket_max
  INTEGER :: a,b,i
  REAL(dp) :: phase

  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_paeom_ind_cross(2*ch2) == 0 ) cycle
     
     r2_paeom_cross(ch2)%cval = 0.d0
     
     IF ( check_my_channel_paeom_php_cross(ch2) == 0 ) cycle
     ket_min = mapping_paeom_php_cross(iam+1,ch2,2)
     ket_max = mapping_paeom_php_cross(iam+1,ch2,3)

     DO bra2 = 1, 2
        a = r2_paeom_ind_cross(2*(ch2-1)+bra2)
        DO ket2 = ket_min, ket_max
           i   = lookup_2bcross_configs(2,ch2)%ival2(1,ket2)
           b   = lookup_2bcross_configs(2,ch2)%ival2(2,ket2)

           ch = pp_channel_2b%ival2(a,b)
           IF ( ch == 0 ) cycle
           phase = 1
           bra = pp_config_2b%ival2(a,b)
           IF ( b < a ) phase = -phase
           IF ( all_orbit%sz(i) == -1 ) then
              r2_paeom_cross(ch2)%cval(bra2,ket2) = phase*r2_paeom(ch)%cval(bra,1)
           ELSE
              r2_paeom_cross(ch2)%cval(bra2,ket2) = phase*r2_paeom(ch)%cval(bra,2)
           end IF
        end DO
     end DO
  end DO  
  
  CALL mpi_barrier(mpi_comm_world,ierror)
  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_paeom_ind_cross(2*ch2) == 0 ) cycle
     CALL mpi_allreduce(mpi_in_place,r2_paeom_cross(ch2)%cval,size(r2_paeom_cross(ch2)%cval),&
          mpi_complex16,mpi_sum,mpi_comm_world,ierror)
     CALL check_mpi(ierror, 'r2_paeom_cross_recouple', 'allreduce')
  end DO
  
END SUBROUTINE r2_paeom_cross_recouple


SUBROUTINE r2_paeom_add_cross
  use parallel
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE ang_mom_functions
  USE mpi_check
  
  IMPLICIT NONE
  INTEGER :: ch,ch2, bra,ket, ket2
  INTEGER :: bra_min,bra_max
  INTEGER :: a,b,i
  
  CALL mpi_barrier(mpi_comm_world,ierror)
  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_paeom_ind_cross(2*ch2) == 0 ) cycle
     CALL mpi_allreduce(mpi_in_place,r2_paeom_eqn_cross(ch2)%cval,size(r2_paeom_eqn_cross(ch2)%cval),&
          mpi_complex16,mpi_sum,mpi_comm_world,ierror)
     CALL check_mpi(ierror, 'r2_paeom_add_cross', 'allreduce')
  end DO

  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(3,ch) == 0 ) cycle
     IF ( r2_paeom_ind(2*ch) == 0 ) cycle
     
     IF ( check_my_channel_paeom_pph(ch) == 0 ) cycle
     bra_min = mapping_paeom_pph(iam+1,ch,2)
     bra_max = mapping_paeom_pph(iam+1,ch,3)

     DO bra = bra_min, bra_max
        a   = lookup_2b_configs(3,ch)%ival2(1,bra)
        b   = lookup_2b_configs(3,ch)%ival2(2,bra)
        DO ket = 1, 2
           i = r2_paeom_ind(2*(ch-1)+ket)
           ch2 = hp_channel_2bcross%ival2(i,b)
           IF ( ch2 == 0 ) cycle
           ket2 = hp_config_2bcross%ival2(i,b)
           IF ( all_orbit%sz(a) == -1 ) then
              r2_paeom_eqn(ch)%cval(bra,ket) = r2_paeom_eqn(ch)%cval(bra,ket) + r2_paeom_eqn_cross(ch2)%cval(1,ket2)
           ELSE
              r2_paeom_eqn(ch)%cval(bra,ket) = r2_paeom_eqn(ch)%cval(bra,ket) + r2_paeom_eqn_cross(ch2)%cval(2,ket2)
           end IF
        end DO
        ! P(ab)
        DO ket = 1, 2
           i = r2_paeom_ind(2*(ch-1)+ket)
           ch2 = hp_channel_2bcross%ival2(i,a)
           IF ( ch2 == 0 ) cycle
           ket2 = hp_config_2bcross%ival2(i,a)
           IF ( all_orbit%sz(b) == -1 ) then
              r2_paeom_eqn(ch)%cval(bra,ket) = r2_paeom_eqn(ch)%cval(bra,ket) - r2_paeom_eqn_cross(ch2)%cval(1,ket2)
           ELSE
              r2_paeom_eqn(ch)%cval(bra,ket) = r2_paeom_eqn(ch)%cval(bra,ket) - r2_paeom_eqn_cross(ch2)%cval(2,ket2)
           end IF
        end DO
     end DO
  end DO           

END SUBROUTINE r2_paeom_add_cross


SUBROUTINE deallocate_paeom
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE mpi_check

  IMPLICIT NONE
  INTEGER :: ch1, ch2

  CALL deallocate_hbar1b_I2
  CALL deallocate_hbar1b_I3
  CALL deallocate_hbar2b_I3pa
  CALL deallocate_hbar2b_I5pa_cross
  CALL deallocate_hbar2b_I6pa
  CALL deallocate_hbar3b_paeom

  DEALLOCATE( r1_paeom_ind )
  DEALLOCATE( r1_paeom )
  DEALLOCATE( r1_paeom_eqn )

  DO ch1 = 1, channels_2b%number_confs
     IF ( number_2b(3,ch1) == 0 ) cycle
     IF ( r2_paeom_ind(2*ch1) == 0 ) cycle
     DEALLOCATE( r2_paeom(ch1)%cval )
     DEALLOCATE( r2_paeom_eqn(ch1)%cval )
  end DO
  DEALLOCATE( r2_paeom )
  DEALLOCATE( r2_paeom_eqn )
  DEALLOCATE( r2_paeom_ind ) !!

  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_paeom_ind_cross(2*ch2) == 0 ) cycle
     DEALLOCATE( r2_paeom_cross(ch2)%cval )
     DEALLOCATE( r2_paeom_eqn_cross(ch2)%cval )
  end DO
  DEALLOCATE( r2_paeom_cross )
  DEALLOCATE( r2_paeom_eqn_cross )
  DEALLOCATE( r2_paeom_ind_cross ) !!

  DEALLOCATE( mapping_paeom_pph )
  DEALLOCATE( check_my_channel_paeom_pph )
  DEALLOCATE( mapping_paeom_php_cross )
  DEALLOCATE( check_my_channel_paeom_php_cross )

  DEALLOCATE( eom%all_starts )
  DEALLOCATE( eom%all_stops )

  IF ( eom_approx > 0 ) then
     DEALLOCATE( r3_paeom, rows_paeom3, clist_paeom3, climit_paeom3 )
     DEALLOCATE( channels_paeom3%config_NxNyNz_Tz, ch2_paeom3, n3_paeom3 )
     DEALLOCATE( e_paeom3, j_paeom3, v2b_pppp_paeom3 )
  end IF

end SUBROUTINE deallocate_paeom


! Layout check: label every unique <abc|r|jk> by its indices, populate (with expansion), compare every
! stored row with the antisymmetry of its label, collect back and compare with the input vector.
SUBROUTINE check_paeom3_layout
  USE parallel
  USE single_particle_orbits
  USE configurations
  USE constants
  USE operator_storage
  USE mpi_check

  IMPLICIT NONE
  INTEGER :: ch1,ch2,ch3, aind, bra,ket, a,b,c,j,k
  INTEGER(i8) :: ii
  REAL(dp) :: err(2)
  COMPLEX(dpc), ALLOCATABLE :: vin(:), vout(:)

  ALLOCATE( vin(eom%my_start:eom%my_stop), vout(eom%my_start:eom%my_stop) )
  vin = 0.d0
  ii = max(eom_ndim2, eom%my_start-1)
  DO ch3 = ch3_paeom_min, ch3_paeom_max
     ch2 = ch2_paeom3(ch3)
     DO aind = 1, climit_paeom3(ch3)
        a   = clist_paeom3(ch3)%ival2(aind,1)
        ch1 = clist_paeom3(ch3)%ival2(aind,2)
        DO bra = 1, rows_paeom3(ch3)%r(aind)%n
           b = lookup_2b_configs(3,ch1)%ival2(1,rows_paeom3(ch3)%r(aind)%row(bra))
           c = lookup_2b_configs(3,ch1)%ival2(2,rows_paeom3(ch3)%r(aind)%row(bra))
           IF ( a > b ) cycle
           DO ket = 1, number_2b(1,ch2)
              j = lookup_2b_configs(1,ch2)%ival2(1,ket)
              k = lookup_2b_configs(1,ch2)%ival2(2,ket)
              ii = ii + 1
              vin(ii) = label(a,b,c,j,k)
           end DO
        end DO
     end DO
  end DO

  CALL populate_paeom(eom%my_start, eom%my_stop, vin)
  err = 0.d0
  DO ch3 = ch3_paeom_min, ch3_paeom_max
     ch2 = ch2_paeom3(ch3)
     DO aind = 1, climit_paeom3(ch3)
        a   = clist_paeom3(ch3)%ival2(aind,1)
        ch1 = clist_paeom3(ch3)%ival2(aind,2)
        DO bra = 1, rows_paeom3(ch3)%r(aind)%n
           b = lookup_2b_configs(3,ch1)%ival2(1,rows_paeom3(ch3)%r(aind)%row(bra))
           c = lookup_2b_configs(3,ch1)%ival2(2,rows_paeom3(ch3)%r(aind)%row(bra))
           DO ket = 1, number_2b(1,ch2)
              j = lookup_2b_configs(1,ch2)%ival2(1,ket)
              k = lookup_2b_configs(1,ch2)%ival2(2,ket)
              err(1) = max( err(1), abs(r3_paeom(ch3)%val1(aind)%cval(bra,ket) - label(a,b,c,j,k)) )
           end DO
        end DO
     end DO
  end DO

  ! populate_paeom_vec reads the R3 (eqn) amplitudes, here still the populated ones
  r1_paeom_eqn = 0.d0
  DO ch1 = 1, channels_2b%number_confs
     IF ( number_2b(3,ch1) == 0 ) cycle
     IF ( r2_paeom_ind(2*ch1) == 0 ) cycle
     r2_paeom_eqn(ch1)%cval = 0.d0
  end DO
  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_paeom_ind_cross(2*ch2) == 0 ) cycle
     r2_paeom_eqn_cross(ch2)%cval = 0.d0
  end DO
  CALL populate_paeom_vec(eom%my_start, eom%my_stop, vout)
  IF ( eom%my_stop >= eom%my_start ) err(2) = maxval( abs(vout - vin) )
  CALL mpi_allreduce(mpi_in_place,err,2,mpi_real8,mpi_max,mpi_comm_world,ierror)
  CALL check_mpi(ierror, 'check_paeom3_layout', 'allreduce')
  IF ( iam == 0 ) write(6,'(A,2ES10.2)') ' PA-EOM3 layout check (antisymmetry, round trip):', err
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

end SUBROUTINE check_paeom3_layout
