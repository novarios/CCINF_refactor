
! <a|r|> <-- + <a|x|c>.<c|r|> - (1/2).<la|x|cd>.<cd|r|l>
SUBROUTINE paeom_1p
  USE single_particle_orbits
  USE constants
  USE operator_storage
  USE configurations
  USE parallel
  
  IMPLICIT NONE
  INTEGER :: ch, bra,ket, bra_min,bra_max
  INTEGER :: a,c, l,l1, aind,cind1
  INTEGER :: dim1,dim2,dim3
  COMPLEX(dpc) :: r1, v1b, x2
  COMPLEX(dpc), allocatable :: temp_mtx(:,:)

  IF ( iam == 0 ) WRITE(6,*) "...Computing Right-1p amplitudes..."

  ! <a|r|>
  r1_paeom_eqn = 0.d0

  ! <a|r|> <-- - (1/2).<la|v|cd>.<cd|r|l>
  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(2,ch) == 0 ) cycle
     IF ( number_2b(3,ch) == 0 ) cycle
     IF ( r2_paeom_ind(2*ch) == 0 ) cycle
     
     IF ( check_my_channel_paeom_pph(ch) == 0 ) cycle
     bra_min = mapping_paeom_pph(iam+1,ch,2)
     bra_max = mapping_paeom_pph(iam+1,ch,3)
     
     ! <la|v|cd>.<cd|r|l>
     dim1 = number_2b(2,ch)
     dim2 = 2
     dim3 = bra_max-bra_min + 1
     ALLOCATE ( temp_mtx(dim1,dim2) )
     temp_mtx = 0.d0
     CALL ZGEMM ( 't', 'n', dim1, dim2, dim3, dcmplx(1.d0,0.d0), conjg(v2b_pphp(ch)%cval(bra_min:bra_max,:)), dim3, &
          r2_paeom(ch)%cval(bra_min:bra_max,:), dim3, dcmplx(1.d0,0.d0), temp_mtx, dim1 )
     
     DO bra = 1, dim1
        l   = lookup_2b_configs(2,ch)%ival2(1,bra)
        a   = lookup_2b_configs(2,ch)%ival2(2,bra)
        DO ket = 1, 2
           l1  = r2_paeom_ind(2*(ch-1)+ket)
           IF ( l1 /= l ) cycle
           x2 = temp_mtx(bra,ket)
           IF ( a == r1_paeom_ind(1) ) r1_paeom_eqn(1) = r1_paeom_eqn(1) - x2
           IF ( a == r1_paeom_ind(2) ) r1_paeom_eqn(2) = r1_paeom_eqn(2) - x2
        end DO
     end DO
     DEALLOCATE ( temp_mtx )
  end DO
  CALL mpi_allreduce(mpi_in_place,r1_paeom_eqn,size(r1_paeom_eqn),mpi_complex16,mpi_sum,mpi_comm_world,ierror)

  ! <a|r|> <-- + <a|x|c>.<c|r|>
  DO aind = 1, 2
     a    = r1_paeom_ind(aind)
     DO cind1 = 1, 2
        c    = r1_paeom_ind(cind1)
        v1b  = hbar1b_I2(a,c)
        r1   = r1_paeom(cind1)
        r1_paeom_eqn(aind) = r1_paeom_eqn(aind) + v1b*r1
     end DO
  end DO
  
end SUBROUTINE paeom_1p

! <ab|r|j> <-- - <ab|x|jc>.<c|r|> + P(ab).<a|x|c>.<cb|r|j> - <k|x|j>.<ab|r|k> + (1/2).<ab|x|cd>.<cd|r|j> - P(ab).<ka|x|jc>.<cb|r|k> - <k|z3b|>.<ab|t|kj>
SUBROUTINE paeom_2p1h
  USE single_particle_orbits
  USE constants
  USE operator_storage
  USE configurations
  USE parallel
  
  IMPLICIT NONE
  INTEGER :: ch,ch2, bra,ket,bra2,ket2, bra_confs,ket_confs
  INTEGER :: bra_min,bra_max, ket_min,ket_max
  INTEGER :: a,j, k,c, cind1
  INTEGER :: dim1,dim2,dim3
  REAL(dp) :: phase
  COMPLEX(dpc) :: v1b

  IF ( iam == 0 ) WRITE(6,*) "...Computing Right-2p1h amplitudes..."
  
  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(3,ch) == 0 ) cycle
     IF ( r2_paeom_ind(2*ch) == 0 ) cycle
     ! <ab|r|j>
     r2_paeom_eqn(ch)%cval = 0.d0
  end DO
  
  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(3,ch) == 0 ) cycle
     IF ( r2_paeom_ind(2*ch) == 0 ) cycle
     
     IF ( check_my_channel_paeom_pph(ch) == 0 ) cycle
     bra_min = mapping_paeom_pph(iam+1,ch,2)
     bra_max = mapping_paeom_pph(iam+1,ch,3)
     bra_confs = number_2b(3,ch)

     ! <ab|r|j> <-- - <k|x|j>.<ab|r|k>
     DO ket  = 1, 2
        j    = r2_paeom_ind(2*(ch-1)+ket)
        DO ket2 = 1, 2
           k    = r2_paeom_ind(2*(ch-1)+ket2)
           v1b  = hbar1b_I3(k,j)
           r2_paeom_eqn(ch)%cval(bra_min:bra_max,ket) = r2_paeom_eqn(ch)%cval(bra_min:bra_max,ket) &
                - r2_paeom(ch)%cval(bra_min:bra_max,ket2)*v1b
        end DO
     end DO

     ! <ab|r|j> <-- + (1/2).<ab|x|cd>.<cd|r|j>
     dim1 = bra_max-bra_min + 1
     dim2 = 2
     dim3 = bra_confs
     CALL ZGEMM ( 'n', 'n', dim1, dim2, dim3, dcmplx(1.d0,0.d0), hbar2b_I3(ch)%cval(bra_min:bra_max,:), dim1, &
          r2_paeom(ch)%cval, dim3, dcmplx(1.d0,0.d0), r2_paeom_eqn(ch)%cval(bra_min:bra_max,:), dim1 )

     ! <ab|r|j> <-- - <ab|x|jc>.<c|r|>
     DO ket = 1, 2
        j   = r2_paeom_ind(2*(ch-1)+ket)
        DO cind1 = 1, 2
           c    = r1_paeom_ind(cind1)
           IF ( ch /= hp_channel_2b%ival2(j,c) ) cycle
           ket2 = hp_config_2b%ival2(j,c)
           r2_paeom_eqn(ch)%cval(bra_min:bra_max,ket) = r2_paeom_eqn(ch)%cval(bra_min:bra_max,ket) &
                - hbar2b_I6(ch)%cval(bra_min:bra_max,ket2)*r1_paeom(cind1)
        end DO
     end DO

     ! <ab|r|j> <-- - <k|z3b|>.<ab|t|kj>
     DO ket = 1, 2
        j   = r2_paeom_ind(2*(ch-1)+ket)
        DO k = 1, below_ef
           IF ( ch /= hh_channel_2b%ival2(k,j) ) cycle           
           phase = 1
           ket2 = hh_config_2b%ival2(k,j)
           IF ( j < k ) phase = -phase
           r2_paeom_eqn(ch)%cval(bra_min:bra_max,ket) = r2_paeom_eqn(ch)%cval(bra_min:bra_max,ket) &
                - phase * t2_ccm(ch)%cval(bra_min:bra_max,ket2)*hbar3b_paeom_I3(k)
        end DO
     end DO
     
  end DO

  
  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_paeom_ind_cross(2*ch2) == 0 ) cycle
     ! <a|r|j-b>
     r2_paeom_eqn_cross(ch2)%cval = 0.d0
  end DO

  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_paeom_ind_cross(2*ch2) == 0 ) cycle

     IF ( check_my_channel_paeom_php_cross(ch2) == 0 ) cycle
     ket_min = mapping_paeom_php_cross(iam+1,ch2,2)
     ket_max = mapping_paeom_php_cross(iam+1,ch2,3)
     ket_confs = number_2bcross(2,ch2)

     ! <ab|r|j>  <-- + P(ab).<a|x|c>.<cb|r|j>
     ! <a|r|j-b> <-- + P(ab).<a|x|c>.<c|r|j-b>
     DO bra  = 1, 2
        a    = r2_paeom_ind_cross(2*(ch2-1)+bra)
        DO bra2 = 1, 2
           c    = r2_paeom_ind_cross(2*(ch2-1)+bra2)
           v1b  = hbar1b_I2(a,c)
           r2_paeom_eqn_cross(ch2)%cval(bra,ket_min:ket_max) = r2_paeom_eqn_cross(ch2)%cval(bra,ket_min:ket_max) &
                + r2_paeom_cross(ch2)%cval(bra2,ket_min:ket_max)*v1b
        end DO
     end DO

     ! <ab|r|j>  <-- - P(ab).<ka|x|jc>.<cb|r|k>
     ! <ab|r|j>  <-- + P(ab).<kb|x|jc>.<ca|r|k>
     ! <ab|r|j>  <-- - P(ab).<kb|x|jc>.<ac|r|k>
     ! <a|r|j-b> <-- - P(ab).<k-c|x|j-b>.<a|r|k-c>
     ! <a|r|j-b> <-- - P(ab).<a|r|k-c>.<k-c|x|j-b>
     dim1 = 2
     dim2 = ket_max-ket_min + 1
     dim3 = ket_confs
     CALL ZGEMM ( 'n', 'n', dim1, dim2, dim3, dcmplx(-1.d0,0.d0), r2_paeom_cross(ch2)%cval, &
          dim1, hbar2b_I5_cross(ch2)%cval(:,ket_min:ket_max), dim3, dcmplx(1.d0,0.d0), &
          r2_paeom_eqn_cross(ch2)%cval(:,ket_min:ket_max), dim1 )
  end DO
  ! Allreduce r2_paeom_eqn in "populate_paeom_vec"

end SUBROUTINE paeom_2p1h



!
!  <a|r|>   <-- + (1/4).<abc|r|jk>.<jk|v|bc>
!  <ab|r|j> <-- - (1/2).P(ab).<acd|r|jk>.<kb|v|cd> - (1/2).<abc|r|kl>.<kl|v|jc>
!
SUBROUTINE paeom_3p2h_down
  USE single_particle_orbits
  USE constants
  USE operator_storage
  USE configurations
  USE parallel
  USE mpi_check

  IMPLICIT NONE
  INTEGER :: ch3, ch1,ch2,ch, aind, nrow, ket_confs, hp_confs
  INTEGER :: bra0,ket0, bra,ket, n, m, n2, r1ind, max_nrow,max_ket
  INTEGER :: a,b,c, j,k
  REAL(dp) :: phase
  COMPLEX(dpc) :: s, s0, r1_loc(2)
  INTEGER, ALLOCATABLE :: hlist(:), kstart(:), kpos(:), kcol(:), kj(:), off(:)
  REAL(dp), ALLOCATABLE :: ksgn(:)
  ! dpc workspaces, allocated once per rank
  COMPLEX(dpc), ALLOCATABLE :: vcol(:), vrow(:,:), out1(:), out2(:,:)

  IF ( iam == 0 ) WRITE(6,*) "...Computing R1,R2 <- R3..."

  ! largest block on this rank
  max_nrow = 1
  max_ket  = 1
  DO ch3 = ch3_paeom_min, ch3_paeom_max
     max_ket = max(max_ket, number_2b(1,ch2_paeom3(ch3)))
     DO aind = 1, climit_paeom3(ch3)
        max_nrow = max(max_nrow, rows_paeom3(ch3)%r(aind)%n)
     END DO
  END DO
  ALLOCATE( hlist(2), vrow(max_ket,2), out2(max_nrow,2) )
  ALLOCATE( kstart(below_ef+1), kpos(below_ef), kcol(2*max_ket), kj(2*max_ket), ksgn(2*max_ket) )
  r1_loc = 0.d0

  !
  ! Each R3 block (ch3,aind) feeds all three terms; the 1/2 and 1/4 are the unique (cd) rows
  ! and (jk) columns of the block:
  !   term 0:  <a|r|>   <-- + <abc|r|jk>.<jk|v|bc>, a = target
  !   term 1:  <ab|r|j> <-- - P(ab).<acd|r|jk>.<kb|v|cd>
  !   term 2:  <ab|r|j> <-- - <cab|r|kl>.<kl|v|jc>, c = a
  ! Terms 0 and 2 are block x (one or two vectors), done in one sweep over the block's columns.
  ! Term 1 has its hole k on either side of a (jk) column, so it loops over the hp kets (k,b)
  ! of the row channel, each vector against the columns that hold k.
  !
  DO ch3 = ch3_paeom_min, ch3_paeom_max
     ch2       = ch2_paeom3(ch3)
     ket_confs = number_2b(1,ch2)

     ! hole k -> columns (jk) holding k, the other hole j, and the sign of <..|jk>
     kstart = 0
     DO ket = 1, ket_confs
        j = lookup_2b_configs(1,ch2)%ival2(1,ket)
        k = lookup_2b_configs(1,ch2)%ival2(2,ket)
        kstart(j+1) = kstart(j+1) + 1
        kstart(k+1) = kstart(k+1) + 1
     END DO
     kstart(1) = 1
     DO k = 1, below_ef
        kstart(k+1) = kstart(k+1) + kstart(k)
     END DO
     kpos = kstart(1:below_ef)
     DO ket = 1, ket_confs
        j = lookup_2b_configs(1,ch2)%ival2(1,ket)
        k = lookup_2b_configs(1,ch2)%ival2(2,ket)
        kcol(kpos(k)) = ket; kj(kpos(k)) = j; ksgn(kpos(k)) =  1.d0; kpos(k) = kpos(k) + 1
        kcol(kpos(j)) = ket; kj(kpos(j)) = k; ksgn(kpos(j)) = -1.d0; kpos(j) = kpos(j) + 1
     END DO

     DO aind = 1, climit_paeom3(ch3)
        nrow = rows_paeom3(ch3)%r(aind)%n
        IF ( nrow == 0 ) cycle
        a   = clist_paeom3(ch3)%ival2(aind,1)
        ch1 = clist_paeom3(ch3)%ival2(aind,2)
        c   = a

        ! term 0: a is a target particle
        r1ind = 0
        IF ( ch1 == ch2 ) then
           IF ( a == r1_paeom_ind(1) ) r1ind = 1
           IF ( a == r1_paeom_ind(2) ) r1ind = 2
        end IF
        ! term 2: holes j of the row channel with (j,c) in ch2
        n2 = 0
        IF ( r2_paeom_ind(2*ch1) /= 0 ) then
           DO m = 1, 2
              j = r2_paeom_ind(2*(ch1-1)+m)
              IF ( hp_channel_2b%ival2(j,c) /= ch2 ) cycle
              n2 = n2 + 1
              hlist(n2) = m
           END DO
        end IF

        ! term 2 vectors: vrow(:,m) = <kl|v|jc> = <jc|v|kl>*  over the block's columns (kl)
        DO m = 1, n2
           bra0 = hp_config_2b%ival2(r2_paeom_ind(2*(ch1-1)+hlist(m)), c)
           vrow(1:ket_confs,m) = conjg( v2b_hphh(ch2)%cval(bra0,:) )
        END DO

        ! terms 0 and 2: one sweep over the block, column by column; threaded only for large blocks
        s0   = 0.d0
        out2 = 0.d0
        !$omp parallel do if( int(nrow,8)*ket_confs > 100000_8 ) default(shared) &
        !$omp private(ket, m, bra) reduction(+:out2,s0) schedule(static)
        DO ket = 1, ket_confs
           ! term 0: s0 += <abc|r|jk> * <bc|v|jk>*
           IF ( r1ind > 0 ) then
              DO bra = 1, nrow
                 s0 = s0 + r3_paeom(ch3)%val1(aind)%cval(bra,ket) * &
                      conjg( v2b_pphh(ch1)%cval(rows_paeom3(ch3)%r(aind)%row(bra),ket) )
              END DO
           end IF
           ! term 2: out2(bra,m) += <cab|r|kl> * vrow(kl,m)
           DO m = 1, n2
              DO bra = 1, nrow
                 out2(bra,m) = out2(bra,m) + r3_paeom(ch3)%val1(aind)%cval(bra,ket) * vrow(ket,m)
              END DO
           END DO
        END DO
        !$omp end parallel do

        ! scatter term 0 -> <a|r|>
        IF ( r1ind > 0 ) r1_loc(r1ind) = r1_loc(r1ind) + s0
        ! scatter term 2 -> <ab|r|j> in ch1
        DO m = 1, n2
           DO bra = 1, nrow
              bra0 = rows_paeom3(ch3)%r(aind)%row(bra)
              r2_paeom_eqn(ch1)%cval(bra0,hlist(m)) = r2_paeom_eqn(ch1)%cval(bra0,hlist(m)) - out2(bra,m)
           END DO
        END DO

        ! term 1: out1 = <acd|r|jk>.<kb|v|cd> for each hp ket (k,b) and each column holding k
        hp_confs = number_2b(2,ch1)
        IF ( hp_confs == 0 ) cycle
        ALLOCATE( off(hp_confs+1) )
        off(1) = 1
        DO ket0 = 1, hp_confs
           k = lookup_2b_configs(2,ch1)%ival2(1,ket0)
           off(ket0+1) = off(ket0) + kstart(k+1) - kstart(k)
        END DO
        ALLOCATE( out1(off(hp_confs+1)) )
        out1 = 0.d0

        !$omp parallel default(shared) private(ket0, k,b, n, bra, s, vcol)
        ALLOCATE( vcol(nrow) )
        !$omp do schedule(dynamic)
        DO ket0 = 1, hp_confs
           IF ( off(ket0+1) == off(ket0) ) cycle
           k = lookup_2b_configs(2,ch1)%ival2(1,ket0)
           b = lookup_2b_configs(2,ch1)%ival2(2,ket0)
           IF ( b == a ) cycle
           ! term 1 vector: vcol = <kb|v|cd> = <cd|v|kb>*  over the block's rows (cd)
           DO bra = 1, nrow
              vcol(bra) = conjg( v2b_pphp(ch1)%cval(rows_paeom3(ch3)%r(aind)%row(bra),ket0) )
           END DO
           DO n = kstart(k), kstart(k+1)-1
              s = 0.d0
              DO bra = 1, nrow
                 s = s + vcol(bra) * r3_paeom(ch3)%val1(aind)%cval(bra,kcol(n))
              END DO
              out1(off(ket0)+n-kstart(k)) = s
           END DO
        END DO
        !$omp end do
        DEALLOCATE( vcol )
        !$omp end parallel

        ! scatter term 1 -> <ab|r|j> in the ab channel
        DO ket0 = 1, hp_confs
           IF ( off(ket0+1) == off(ket0) ) cycle
           k = lookup_2b_configs(2,ch1)%ival2(1,ket0)
           b = lookup_2b_configs(2,ch1)%ival2(2,ket0)
           IF ( b == a ) cycle
           ch = pp_channel_2b%ival2(a,b)
           IF ( ch == 0 ) cycle
           IF ( r2_paeom_ind(2*ch) == 0 ) cycle
           phase = 1
           IF ( b < a ) phase = -phase
           bra0 = pp_config_2b%ival2(a,b)
           DO n = kstart(k), kstart(k+1)-1
              j = kj(n)
              m = 0
              IF ( j == r2_paeom_ind(2*(ch-1)+1) ) m = 1
              IF ( j == r2_paeom_ind(2*(ch-1)+2) ) m = 2
              IF ( m == 0 ) cycle
              r2_paeom_eqn(ch)%cval(bra0,m) = r2_paeom_eqn(ch)%cval(bra0,m) &
                   - phase * ksgn(n) * out1(off(ket0)+n-kstart(k))
           END DO
        END DO
        DEALLOCATE( off, out1 )
     END DO
  END DO

  DEALLOCATE( hlist, vrow, out2, kstart, kpos, kcol, kj, ksgn )

  CALL mpi_allreduce(mpi_in_place,r1_loc,2,mpi_complex16,mpi_sum,mpi_comm_world,ierror)
  CALL check_mpi(ierror, 'paeom_3p2h_down', 'allreduce')
  r1_paeom_eqn = r1_paeom_eqn + r1_loc
  ! Allreduce r2_paeom_eqn in "populate_paeom_vec"

end SUBROUTINE paeom_3p2h_down


!
!  <abc|r|jk> <-- - P(a/bc|jk).<ad|r|j>.<bc|v|kd> - P(a/bc).<bc|r|l>.<la|v|jk>
!                 + P(a/bc).<bc|I1|e>.<ea|t|jk> + P(a/bc|jk).<la|I2|j>.<bc|t|lk>
!  <ab|I1|e> = + <d|r|>.<ab|v|de>,  <lb|I2|j> = - <d|r|>.<lb|v|jd>
!
SUBROUTINE paeom_3p2h
  USE single_particle_orbits
  USE constants
  USE operator_storage
  USE configurations
  USE parallel
  USE mpi_check

  IMPLICIT NONE
  INTEGER :: ch3,ch1,ch2,ch, chx, aind, bra, ket_confs, nch
  INTEGER :: a,b,c, d,j,l,x, dind, iq
  COMPLEX(dpc), ALLOCATABLE :: acc(:), vt_hphh(:,:), t2t(:,:)
  TYPE(block_storage), ALLOCATABLE :: i1_pa(:), i2_pa(:)

  IF ( iam == 0 ) WRITE(6,*) "...Computing Right-3p2h amplitudes..."

  nch = channels_2b%number_confs
  ALLOCATE( i1_pa(nch), i2_pa(nch) )

  ! <ab|I1|e> <-- + <d|r|>.<ab|v|de>
  DO ch = 1, nch
     IF ( e_paeom3(ch)%n == 0 ) cycle
     ALLOCATE( i1_pa(ch)%cval(number_2b(3,ch), e_paeom3(ch)%n) )
     i1_pa(ch)%cval = r1_paeom(1) * v2b_pppp_paeom3(ch)%cval3(:,:,1) + r1_paeom(2) * v2b_pppp_paeom3(ch)%cval3(:,:,2)
  end DO

  ! <lx|I2|j> <-- - <d|r|>.<lx|v|jd>, from V2(hphp) = <l-d|v|j-x>
  DO ch = 1, nch
     IF ( j_paeom3(ch)%n == 0 ) cycle
     ALLOCATE( i2_pa(ch)%cval(number_2b(2,ch), j_paeom3(ch)%n) )
     i2_pa(ch)%cval = 0.d0
     DO bra = 1, number_2b(2,ch)
        l = lookup_2b_configs(2,ch)%ival2(1,bra)
        x = lookup_2b_configs(2,ch)%ival2(2,bra)
        DO iq = 1, j_paeom3(ch)%n
           j = j_paeom3(ch)%idx(iq)
           DO dind = 1, 2
              d = r1_paeom_ind(dind)
              IF ( hp_channel_2b%ival2(j,d) /= ch ) cycle
              chx = hp_channel_2bcross%ival2(l,d)
              IF ( chx == 0 ) cycle
              IF ( chx /= hp_channel_2bcross%ival2(j,x) ) cycle
              i2_pa(ch)%cval(bra,iq) = i2_pa(ch)%cval(bra,iq) - r1_paeom(dind) * &
                   v2b_hphp_cross(chx)%cval(hp_config_2bcross%ival2(l,d), hp_config_2bcross%ival2(j,x))
           end DO
        end DO
     end DO
  end DO

  DO ch3 = ch3_paeom_min, ch3_paeom_max
     ch2       = ch2_paeom3(ch3)
     ket_confs = number_2b(1,ch2)

     ! hh-fastest copies of V2(hphh) and T2 for the diagram inner loops
     ALLOCATE( vt_hphh(ket_confs, number_2b(2,ch2)), t2t(ket_confs, number_2b(3,ch2)) )
     IF ( number_2b(2,ch2) > 0 ) vt_hphh = transpose( v2b_hphh(ch2)%cval )
     IF ( number_2b(3,ch2) > 0 ) t2t = transpose( t2_ccm(ch2)%cval )

     DO aind = 1, climit_paeom3(ch3)
        a   = clist_paeom3(ch3)%ival2(aind,1)
        ch1 = clist_paeom3(ch3)%ival2(aind,2)

        !$omp parallel default(shared) private(bra,b,c, acc)
        ALLOCATE( acc(ket_confs) )
        !$omp do schedule(dynamic)
        DO bra = 1, rows_paeom3(ch3)%r(aind)%n
           b = lookup_2b_configs(3,ch1)%ival2(1,rows_paeom3(ch3)%r(aind)%row(bra))
           c = lookup_2b_configs(3,ch1)%ival2(2,rows_paeom3(ch3)%r(aind)%row(bra))
           IF ( a > b ) cycle
           acc = 0.d0
           ! <abc|r|jk> <-- -P(jk).<ad|r|j>.<bc|v|kd> - <bc|r|l>.<la|v|jk> + <bc|I1|e>.<ea|t|jk> + P(jk).<la|I2|j>.<bc|t|lk>
           CALL r3_diag1(a,b,c, 1, acc)
           CALL r3_diag2(a,b,c, 1, acc)
           CALL r3_diag3(a,b,c, 1, acc)
           CALL r3_diag4(a,b,c, 1, acc)
           ! <abc|r|jk> <-- +P(jk).<bd|r|j>.<ac|v|kd> + <ac|r|l>.<lb|v|jk> - <ac|I1|e>.<eb|t|jk> - P(jk).<lb|I2|j>.<ac|t|lk>
           CALL r3_diag1(b,a,c, -1, acc)
           CALL r3_diag2(b,a,c, -1, acc)
           CALL r3_diag3(b,a,c, -1, acc)
           CALL r3_diag4(b,a,c, -1, acc)
           ! <abc|r|jk> <-- -P(jk).<cd|r|j>.<ab|v|kd> - <ab|r|l>.<lc|v|jk> + <ab|I1|e>.<ec|t|jk> + P(jk).<lc|I2|j>.<ab|t|lk>
           CALL r3_diag1(c,a,b, 1, acc)
           CALL r3_diag2(c,a,b, 1, acc)
           CALL r3_diag3(c,a,b, 1, acc)
           CALL r3_diag4(c,a,b, 1, acc)
           r3_paeom(ch3)%val1(aind)%cval(bra,:) = r3_paeom(ch3)%val1(aind)%cval(bra,:) + acc
        end DO
        !$omp end do
        DEALLOCATE( acc )
        !$omp end parallel
     end DO
     DEALLOCATE( vt_hphh, t2t )
  end DO

  DO ch = 1, nch
     IF ( allocated(i1_pa(ch)%cval) ) DEALLOCATE( i1_pa(ch)%cval )
     IF ( allocated(i2_pa(ch)%cval) ) DEALLOCATE( i2_pa(ch)%cval )
  end DO
  DEALLOCATE( i1_pa, i2_pa )

  ! the a > b copies are only read by the dense test
  IF ( test == 4 ) CALL expand_paeom_3p2h

CONTAINS

  !
  ! R3 diagram 1: <xyz|r|jk> <-- -P(jk).<xd|r|j>.<yz|v|kd>, y < z
  ! Loops over the hp kets (k,d) of the yz channel, contracts V2(pphp) with R2.
  !
  SUBROUTINE r3_diag1(x,y,z, phase1, acc)
    INTEGER, INTENT(IN) :: x,y,z, phase1
    COMPLEX(dpc), INTENT(INOUT) :: acc(:)
    INTEGER :: ch_yz,ch_xd, bra_yz,bra_xd, ket,ket0, jind, d,j,k
    COMPLEX(dpc) :: factor

    ch_yz  = pp_channel_2b%ival2(y,z)
    bra_yz = pp_config_2b%ival2(y,z)
    DO ket0 = 1, number_2b(2,ch_yz)
       k = lookup_2b_configs(2,ch_yz)%ival2(1,ket0)
       d = lookup_2b_configs(2,ch_yz)%ival2(2,ket0)
       IF ( d == x ) cycle
       ch_xd = pp_channel_2b%ival2(x,d)
       IF ( ch_xd == 0 ) cycle
       IF ( r2_paeom_ind(2*ch_xd) == 0 ) cycle
       bra_xd = pp_config_2b%ival2(x,d)
       factor = -phase1 * sign(1, d - x) * v2b_pphp(ch_yz)%cval(bra_yz,ket0)
       DO jind = 1, 2
          j = r2_paeom_ind(2*(ch_xd-1)+jind)
          IF ( j == k ) cycle
          IF ( hh_channel_2b%ival2(j,k) /= ch2 ) cycle
          ket = hh_config_2b%ival2(j,k)
          acc(ket) = acc(ket) + sign(1, k - j) * factor * r2_paeom(ch_xd)%cval(bra_xd,jind)
       end DO
    end DO

  end SUBROUTINE r3_diag1

  !
  ! R3 diagram 2: <xyz|r|jk> <-- -<yz|r|l>.<lx|v|jk>, y < z
  ! Loops over the two holes l of the yz channel, contracts V2(hphh) with R2.
  !
  SUBROUTINE r3_diag2(x,y,z, phase1, acc)
    INTEGER, INTENT(IN) :: x,y,z, phase1
    COMPLEX(dpc), INTENT(INOUT) :: acc(:)
    INTEGER :: ch_yz, bra_yz, bra0, lind, l
    COMPLEX(dpc) :: factor

    ch_yz  = pp_channel_2b%ival2(y,z)
    IF ( r2_paeom_ind(2*ch_yz) == 0 ) return
    bra_yz = pp_config_2b%ival2(y,z)
    DO lind = 1, 2
       l = r2_paeom_ind(2*(ch_yz-1)+lind)
       IF ( hp_channel_2b%ival2(l,x) /= ch2 ) cycle
       bra0   = hp_config_2b%ival2(l,x)
       factor = -phase1 * r2_paeom(ch_yz)%cval(bra_yz,lind)
       acc(:) = acc(:) + factor * vt_hphh(:,bra0)
    end DO

  end SUBROUTINE r3_diag2

  !
  ! R3 diagram 3: <xyz|r|jk> <-- +<yz|I1|e>.<ex|t|jk>, y < z
  ! Loops over the partners e of the yz channel, contracts I1 with T2.
  !
  SUBROUTINE r3_diag3(x,y,z, phase1, acc)
    INTEGER, INTENT(IN) :: x,y,z, phase1
    COMPLEX(dpc), INTENT(INOUT) :: acc(:)
    INTEGER :: ch_yz, bra_yz, bra0, ie, e
    COMPLEX(dpc) :: factor

    ch_yz  = pp_channel_2b%ival2(y,z)
    IF ( e_paeom3(ch_yz)%n == 0 ) return
    bra_yz = pp_config_2b%ival2(y,z)
    DO ie = 1, e_paeom3(ch_yz)%n
       e = e_paeom3(ch_yz)%idx(ie)
       IF ( e == x ) cycle
       IF ( pp_channel_2b%ival2(e,x) /= ch2 ) cycle
       bra0   = pp_config_2b%ival2(e,x)
       factor = phase1 * sign(1, x - e) * i1_pa(ch_yz)%cval(bra_yz,ie)
       acc(:) = acc(:) + factor * t2t(:,bra0)
    end DO

  end SUBROUTINE r3_diag3

  !
  ! R3 diagram 4: <xyz|r|jk> <-- +P(jk).<lx|I2|j>.<yz|t|lk>, y < z
  ! Loops over the hh kets (l,k) of the yz channel, contracts I2 with T2.
  !
  SUBROUTINE r3_diag4(x,y,z, phase1, acc)
    INTEGER, INTENT(IN) :: x,y,z, phase1
    COMPLEX(dpc), INTENT(INOUT) :: acc(:)
    INTEGER :: ch_yz,ch_lx, bra_yz,bra0, ket,ket0, side, ij, j,k,l
    COMPLEX(dpc) :: factor

    ch_yz  = pp_channel_2b%ival2(y,z)
    bra_yz = pp_config_2b%ival2(y,z)
    DO ket0 = 1, number_2b(1,ch_yz)
       ! <yz|t|lk> from the stored <yz|t|h1 h2>, l on either side
       DO side = 1, 2
          l = lookup_2b_configs(1,ch_yz)%ival2(side,ket0)
          k = lookup_2b_configs(1,ch_yz)%ival2(3-side,ket0)
          ch_lx = hp_channel_2b%ival2(l,x)
          IF ( ch_lx == 0 ) cycle
          IF ( j_paeom3(ch_lx)%n == 0 ) cycle
          bra0   = hp_config_2b%ival2(l,x)
          factor = phase1 * (3 - 2*side) * t2_ccm(ch_yz)%cval(bra_yz,ket0)
          DO ij = 1, j_paeom3(ch_lx)%n
             j = j_paeom3(ch_lx)%idx(ij)
             IF ( j == k ) cycle
             IF ( hh_channel_2b%ival2(j,k) /= ch2 ) cycle
             ket = hh_config_2b%ival2(j,k)
             acc(ket) = acc(ket) + sign(1, k - j) * factor * i2_pa(ch_lx)%cval(bra0,ij)
          end DO
       end DO
    end DO

  end SUBROUTINE r3_diag4

end SUBROUTINE paeom_3p2h


! <abc|r|jk> <-- E(abc_jk).<abc|r|jk>, E = I2(a)+I2(b)+I2(c)-I3(j)-I3(k), on every stored row
SUBROUTINE paeom_3p2h_diag
  USE single_particle_orbits
  USE constants
  USE operator_storage
  USE configurations
  USE parallel

  IMPLICIT NONE
  INTEGER :: ch3,ch1,ch2, aind, bra,ket, a,b,c,j,k
  COMPLEX(dpc) :: ea

  IF ( iam == 0 ) WRITE(6,*) "...Computing R3 diagonal..."

  DO ch3 = ch3_paeom_min, ch3_paeom_max
     ch2 = ch2_paeom3(ch3)
     DO aind = 1, climit_paeom3(ch3)
        a   = clist_paeom3(ch3)%ival2(aind,1)
        ch1 = clist_paeom3(ch3)%ival2(aind,2)
        ea  = hbar1b_I2(a,a)
        !$omp parallel do default(shared) private(bra,ket,b,c,j,k)
        DO ket = 1, number_2b(1,ch2)
           j = lookup_2b_configs(1,ch2)%ival2(1,ket)
           k = lookup_2b_configs(1,ch2)%ival2(2,ket)
           DO bra = 1, rows_paeom3(ch3)%r(aind)%n
              b = lookup_2b_configs(3,ch1)%ival2(1,rows_paeom3(ch3)%r(aind)%row(bra))
              c = lookup_2b_configs(3,ch1)%ival2(2,rows_paeom3(ch3)%r(aind)%row(bra))
              r3_paeom(ch3)%val1(aind)%cval(bra,ket) = r3_paeom(ch3)%val1(aind)%cval(bra,ket) * &
                   ( ea + hbar1b_I2(b,b) + hbar1b_I2(c,c) - hbar1b_I3(j,j) - hbar1b_I3(k,k) )
           end DO
        end DO
        !$omp end parallel do
     end DO
  end DO

end SUBROUTINE paeom_3p2h_diag
