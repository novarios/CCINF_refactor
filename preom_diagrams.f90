
! <|r|i> <-- - <k|x|i>.<|r|k> - (1/2).<kl|x|id>.<d|r|kl>
SUBROUTINE preom_1h
  USE single_particle_orbits
  USE constants
  USE operator_storage
  USE configurations
  USE parallel
  
  IMPLICIT NONE
  INTEGER :: ch, bra,ket, ket_min,ket_max
  INTEGER :: i,k, d,d1, iind,kind1
  INTEGER :: dim1,dim2,dim3
  COMPLEX(dpc) :: r1, v1b, x2
  COMPLEX(dpc), allocatable :: temp_mtx(:,:)

  IF ( iam == 0 ) WRITE(6,*) "...Computing Right-1h amplitudes..."

  ! <|r|i>
  r1_preom_eqn = 0.d0

  ! <|r|i> <-- - (1/2).<kl|v|id>.<d|r|kl>
  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(1,ch) == 0 ) cycle
     IF ( number_2b(2,ch) == 0 ) cycle
     IF ( r2_preom_ind(2*ch) == 0 ) cycle
     
     IF ( check_my_channel_preom_phh(ch) == 0 ) cycle
     ket_min = mapping_preom_phh(iam+1,ch,2)
     ket_max = mapping_preom_phh(iam+1,ch,3)

     ! <d|r|kl>.<kl|v|id>
     dim1 = 2
     dim2 = number_2b(2,ch)
     dim3 = ket_max-ket_min + 1
     ALLOCATE ( temp_mtx(dim1,dim2) )
     temp_mtx = 0.d0
     CALL ZGEMM ( 'n', 't', dim1, dim2, dim3, dcmplx(1.d0,0.d0), r2_preom(ch)%cval(:,ket_min:ket_max), dim1, &
          conjg(v2b_hphh(ch)%cval(:,ket_min:ket_max)), dim2, dcmplx(1.d0,0.d0), temp_mtx, dim1 )
     
     DO ket = 1, dim2
        i   = lookup_2b_configs(2,ch)%ival2(1,ket)
        d   = lookup_2b_configs(2,ch)%ival2(2,ket)
        DO bra = 1, 2
           d1  = r2_preom_ind(2*(ch-1)+bra)
           IF ( d1 /= d ) cycle
           x2 = temp_mtx(bra,ket)
           IF ( i == r1_preom_ind(1) ) r1_preom_eqn(1) = r1_preom_eqn(1) - x2
           IF ( i == r1_preom_ind(2) ) r1_preom_eqn(2) = r1_preom_eqn(2) - x2
        end DO
     end DO
     DEALLOCATE ( temp_mtx )
  end DO
  CALL mpi_allreduce(mpi_in_place,r1_preom_eqn,size(r1_preom_eqn),mpi_complex16,mpi_sum,mpi_comm_world,ierror)

  ! <|r|i> <-- - <k|x|i>.<|r|k>
  DO iind = 1, 2
     i    = r1_preom_ind(iind)
     DO kind1 = 1, 2
        k    = r1_preom_ind(kind1)
        v1b  = hbar1b_I3(k,i)
        r1   = r1_preom(kind1)
        r1_preom_eqn(iind) = r1_preom_eqn(iind) - v1b*r1
     end DO
  end DO
  
end SUBROUTINE preom_1h

! <b|r|ij> <-- - <kb|x|ij>.<|r|k> - P(ij).<k|x|i>.<b|r|kj> + <b|x|c>.<c|r|ij> + (1/2).<kl|x|ij>.<b|r|kl> - P(ij).<kb|x|ic>.<c|r|kj> + <|z3b|c>.<cb|t|ij>
SUBROUTINE preom_1p2h
  USE single_particle_orbits
  USE constants
  USE operator_storage
  USE configurations
  USE parallel
  
  IMPLICIT NONE
  INTEGER :: ch,ch2, bra,bra2, ket_confs
  INTEGER :: ket_min,ket_max
  INTEGER :: i,b, c,k, kind1
  INTEGER :: dim1,dim2,dim3
  REAL(dp) :: phase
  COMPLEX(dpc) :: v1b

  IF ( iam == 0 ) WRITE(6,*) "...Computing Right-1p2h amplitudes..."
  
  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(1,ch) == 0 ) cycle
     IF ( r2_preom_ind(2*ch) == 0 ) cycle
     ! <b|r|ij>
     r2_preom_eqn(ch)%cval = 0.d0
  end DO
  
  DO ch = 1, channels_2b%number_confs
     IF ( number_2b(1,ch) == 0 ) cycle
     IF ( r2_preom_ind(2*ch) == 0 ) cycle
     
     IF ( check_my_channel_preom_phh(ch) == 0 ) cycle
     ket_min = mapping_preom_phh(iam+1,ch,2)
     ket_max = mapping_preom_phh(iam+1,ch,3)
     ket_confs = number_2b(1,ch)

     ! <b|r|ij> <-- + <b|x|c>.<c|r|ij>
     DO bra  = 1, 2
        b    = r2_preom_ind(2*(ch-1)+bra)
        DO bra2 = 1, 2
           c    = r2_preom_ind(2*(ch-1)+bra2)
           v1b  = hbar1b_I2(b,c)
           r2_preom_eqn(ch)%cval(bra,ket_min:ket_max) = r2_preom_eqn(ch)%cval(bra,ket_min:ket_max) &
                + r2_preom(ch)%cval(bra2,ket_min:ket_max)*v1b
        end DO
     end DO

     ! <b|r|ij> <-- + (1/2).<kl|x|ij>.<b|r|kl>
     dim1 = 2
     dim2 = ket_max-ket_min + 1
     dim3 = ket_confs
     CALL ZGEMM ( 'n', 'n', dim1, dim2, dim3, dcmplx(1.d0,0.d0), r2_preom(ch)%cval, dim1, &
          hbar2b_I4(ch)%cval(:,ket_min:ket_max), dim3, dcmplx(1.d0,0.d0), r2_preom_eqn(ch)%cval(:,ket_min:ket_max), dim1 )

     ! <b|r|ij> <-- - <kb|x|ij>.<|r|k>
     DO bra = 1, 2
        b   = r2_preom_ind(2*(ch-1)+bra)
        DO kind1 = 1, 2
           k    = r1_preom_ind(kind1)
           IF ( ch /= hp_channel_2b%ival2(k,b) ) cycle
           bra2 = hp_config_2b%ival2(k,b)
           r2_preom_eqn(ch)%cval(bra,ket_min:ket_max) = r2_preom_eqn(ch)%cval(bra,ket_min:ket_max) &
                - hbar2b_I7(ch)%cval(bra2,ket_min:ket_max)*r1_preom(kind1)
        end DO
     end DO

     ! <b|r|ij> <-- + <|z3b|c>.<cb|t|ij>
     DO bra = 1, 2
        b   = r2_preom_ind(2*(ch-1)+bra)
        DO c = below_ef+1, tot_orbs
           IF ( ch /= pp_channel_2b%ival2(c,b) ) cycle
           phase = 1.d0
           bra2 = pp_config_2b%ival2(c,b)
           IF ( b < c ) phase = -phase
           r2_preom_eqn(ch)%cval(bra,ket_min:ket_max) = r2_preom_eqn(ch)%cval(bra,ket_min:ket_max) &
                + phase * t2_ccm(ch)%cval(bra2,ket_min:ket_max)*hbar3b_preom_I2(c)
        end DO
     end DO
     
  end DO

  
  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_preom_ind_cross(2*ch2) == 0 ) cycle
     ! <-i|r|j-b>
     r2_preom_eqn_cross(ch2)%cval = 0.d0
  end DO

  DO ch2 = 1, channels_2bcross%number_confs
     IF ( number_2bcross(2,ch2) == 0 ) cycle
     IF ( r2_preom_ind_cross(2*ch2) == 0 ) cycle

     IF ( check_my_channel_preom_hhp_cross(ch2) == 0 ) cycle
     ket_min = mapping_preom_hhp_cross(iam+1,ch2,2)
     ket_max = mapping_preom_hhp_cross(iam+1,ch2,3)
     ket_confs = number_2bcross(2,ch2)

     ! <b|r|ij>   <-- - P(ij).<k|x|i>.<b|r|kj>
     ! <-i|r|j-b> <-- - P(ij).<-i|x|-k>.<-k|r|j-b>
     DO bra  = 1, 2
        i    = r2_preom_ind_cross(2*(ch2-1)+bra)
        DO bra2 = 1, 2
           k    = r2_preom_ind_cross(2*(ch2-1)+bra2)
           v1b  = hbar1b_I3(k,i)
           r2_preom_eqn_cross(ch2)%cval(bra,ket_min:ket_max) = r2_preom_eqn_cross(ch2)%cval(bra,ket_min:ket_max) &
                - r2_preom_cross(ch2)%cval(bra2,ket_min:ket_max)*v1b
        end DO
     end DO

     ! <b|r|ij>   <-- - P(ij).<kb|x|ic>.<c|r|kj>
     ! <b|r|ij>   <-- + P(ij).<kb|x|jc>.<c|r|ki>
     ! <b|r|ij>   <-- - P(ij).<kb|x|jc>.<c|r|ik>
     ! <-i|r|j-b> <-- - P(ij).<k-c|x|j-b>.<-i|r|k-c>
     ! <-i|r|j-b> <-- - P(ij).<-i|r|k-c>.<k-c|x|j-b>
     dim1 = 2
     dim2 = ket_max-ket_min + 1
     dim3 = ket_confs
     CALL ZGEMM ( 'n', 'n', dim1, dim2, dim3, dcmplx(-1.d0,0.d0), r2_preom_cross(ch2)%cval, &
          dim1, hbar2b_I5_cross(ch2)%cval(:,ket_min:ket_max), dim3, dcmplx(1.d0,0.d0), &
          r2_preom_eqn_cross(ch2)%cval(:,ket_min:ket_max), dim1 )
  end DO
  ! Allreduce r2_preom_eqn in "populate_preom_vec"

end SUBROUTINE preom_1p2h



!
!  <|r|i>   <-- + (1/4).<bc|r|ijk>.<jk|v|bc>
!  <b|r|ij> <-- - (1/2).P(ij).<bc|r|ikl>.<kl|v|jc> - (1/2).<cd|r|ijk>.<kb|v|cd>
!
SUBROUTINE preom_2p3h_down
  USE single_particle_orbits
  USE constants
  USE operator_storage
  USE configurations
  USE parallel
  USE mpi_check

  IMPLICIT NONE
  INTEGER :: ch3, ch1,ch2,chr, iind, nrow, bra_confs
  INTEGER :: ket0,hp0, bra,ket, m, n, n1, n2, r1ind, max_nrow,max_bra,max_hp
  INTEGER :: b,c, i,j,k
  REAL(dp) :: phase
  COMPLEX(dpc) :: s, s0, r1_loc(2)
  INTEGER, ALLOCATABLE :: hlist(:), t_hp(:), t_bra(:), t_ch(:), t_m(:), t_ket(:)
  REAL(dp), ALLOCATABLE :: t_sgn(:)
  ! dpc workspaces, allocated once per rank
  COMPLEX(dpc), ALLOCATABLE :: vcol(:,:), out1(:), out2(:,:)

  IF ( iam == 0 ) WRITE(6,*) "...Computing R1,R2 <- R3..."

  ! largest block on this rank
  max_nrow = 1
  max_bra  = 1
  max_hp   = 1
  DO ch3 = ch3_preom_min, ch3_preom_max
     max_bra = max(max_bra, number_2b(3,ch1_preom3(ch3)))
     DO iind = 1, klimit_preom3(ch3)
        max_nrow = max(max_nrow, rows_preom3(ch3)%r(iind)%n)
        max_hp   = max(max_hp, number_2b(2,klist_preom3(ch3)%ival2(iind,2)))
     END DO
  END DO
  ALLOCATE( hlist(2), vcol(max_bra,2), out2(max_nrow,2), out1(2*max_hp) )
  ALLOCATE( t_hp(2*max_hp), t_bra(2*max_hp), t_ch(2*max_hp), t_m(2*max_hp), t_ket(2*max_hp), t_sgn(2*max_hp) )
  r1_loc = 0.d0

  !
  ! Each R3 block (ch3,iind) feeds all three terms; the 1/2 and 1/4 are the unique (bc) configs
  ! and (kl) rows of the block:
  !   term 0:  <|r|i>   <-- + <bc|r|ijk>.<jk|v|bc>, i = target
  !   term 1:  <b|r|ij> <-- - P(ij).<bc|r|ikl>.<kl|v|jc>
  !   term 2:  <b|r|ij> <-- - <cd|r|kij>.<kb|v|cd>, k = i
  ! Terms 0 and 2 are block x (one or two vectors). Term 1 needs, for each hp ket (j,c) of the
  ! row channel, the one or two configs (bc) with b a target of <b|r|ij>. All three are done in
  ! one sweep over the block's rows.
  !
  DO ch3 = ch3_preom_min, ch3_preom_max
     ch1       = ch1_preom3(ch3)
     bra_confs = number_2b(3,ch1)

     DO iind = 1, klimit_preom3(ch3)
        nrow = rows_preom3(ch3)%r(iind)%n
        IF ( nrow == 0 ) cycle
        i   = klist_preom3(ch3)%ival2(iind,1)
        ch2 = klist_preom3(ch3)%ival2(iind,2)
        k   = i

        ! term 0: i is a target hole
        r1ind = 0
        IF ( ch1 == ch2 ) then
           IF ( i == r1_preom_ind(1) ) r1ind = 1
           IF ( i == r1_preom_ind(2) ) r1ind = 2
        end IF
        ! term 2: targets b of the row channel with (k,b) in ch1
        n2 = 0
        IF ( r2_preom_ind(2*ch2) /= 0 ) then
           DO m = 1, 2
              b = r2_preom_ind(2*(ch2-1)+m)
              IF ( hp_channel_2b%ival2(k,b) /= ch1 ) cycle
              n2 = n2 + 1
              hlist(n2) = m
           END DO
        end IF
        ! term 2 vectors: vcol(:,m) = <kb|v|cd> = <cd|v|kb>*  over the block's configs (cd)
        DO m = 1, n2
           hp0 = hp_config_2b%ival2(k, r2_preom_ind(2*(ch2-1)+hlist(m)))
           vcol(1:bra_confs,m) = conjg( v2b_pphp(ch1)%cval(:,hp0) )
        END DO
        ! term 1: hp kets (j,c) of the row channel -> config (bc), <b|r|ij> slot and sign
        n1 = 0
        DO hp0 = 1, number_2b(2,ch2)
           j = lookup_2b_configs(2,ch2)%ival2(1,hp0)
           c = lookup_2b_configs(2,ch2)%ival2(2,hp0)
           IF ( j == i ) cycle
           chr = hh_channel_2b%ival2(i,j)
           IF ( chr == 0 ) cycle
           IF ( r2_preom_ind(2*chr) == 0 ) cycle
           DO m = 1, 2
              b = r2_preom_ind(2*(chr-1)+m)
              IF ( b == c ) cycle
              IF ( pp_channel_2b%ival2(b,c) /= ch1 ) cycle
              phase = 1
              IF ( c < b ) phase = -phase
              IF ( j < i ) phase = -phase
              n1 = n1 + 1
              t_hp(n1)  = hp0
              t_bra(n1) = pp_config_2b%ival2(b,c)
              t_ch(n1)  = chr
              t_m(n1)   = m
              t_ket(n1) = hh_config_2b%ival2(i,j)
              t_sgn(n1) = phase
           END DO
        END DO

        ! one sweep over the block, row by row; threaded only for large blocks
        s0   = 0.d0
        out1 = 0.d0
        !$omp parallel do if( int(nrow,8)*bra_confs > 100000_8 ) default(shared) &
        !$omp private(ket, ket0, m, n, bra, s) reduction(+:out1,s0) schedule(static)
        DO ket = 1, nrow
           ket0 = rows_preom3(ch3)%r(iind)%row(ket)
           ! term 0: s0 += <bc|r|ijk> * <bc|v|jk>*
           IF ( r1ind > 0 ) then
              DO bra = 1, bra_confs
                 s0 = s0 + r3_preom(ch3)%val1(iind)%cval(bra,ket) * conjg( v2b_pphh(ch1)%cval(bra,ket0) )
              END DO
           end IF
           ! term 2: out2(ket,m) = <cd|r|kij> * vcol(cd,m)
           DO m = 1, n2
              s = 0.d0
              DO bra = 1, bra_confs
                 s = s + r3_preom(ch3)%val1(iind)%cval(bra,ket) * vcol(bra,m)
              END DO
              out2(ket,m) = s
           END DO
           ! term 1: out1(n) += <bc|r|ikl> * <jc|v|kl>*
           DO n = 1, n1
              out1(n) = out1(n) + r3_preom(ch3)%val1(iind)%cval(t_bra(n),ket) * &
                   conjg( v2b_hphh(ch2)%cval(t_hp(n),ket0) )
           END DO
        END DO
        !$omp end parallel do

        ! scatter term 0 -> <|r|i>
        IF ( r1ind > 0 ) r1_loc(r1ind) = r1_loc(r1ind) + s0
        ! scatter term 2 -> <b|r|ij> in the row channel
        DO m = 1, n2
           DO ket = 1, nrow
              ket0 = rows_preom3(ch3)%r(iind)%row(ket)
              r2_preom_eqn(ch2)%cval(hlist(m),ket0) = r2_preom_eqn(ch2)%cval(hlist(m),ket0) - out2(ket,m)
           END DO
        END DO
        ! scatter term 1 -> <b|r|ij> in the ij channel
        DO n = 1, n1
           r2_preom_eqn(t_ch(n))%cval(t_m(n),t_ket(n)) = r2_preom_eqn(t_ch(n))%cval(t_m(n),t_ket(n)) &
                - t_sgn(n) * out1(n)
        END DO
     END DO
  END DO

  DEALLOCATE( hlist, vcol, out1, out2, t_hp, t_bra, t_ch, t_m, t_ket, t_sgn )

  CALL mpi_allreduce(mpi_in_place,r1_loc,2,mpi_complex16,mpi_sum,mpi_comm_world,ierror)
  CALL check_mpi(ierror, 'preom_2p3h_down', 'allreduce')
  r1_preom_eqn = r1_preom_eqn + r1_loc
  ! Allreduce r2_preom_eqn in "populate_preom_vec"

end SUBROUTINE preom_2p3h_down


!
!  <bc|r|ijk> <-- - P(i/jk|bc).<b|r|il>.<lc|v|jk> - P(i/jk).<d|r|jk>.<bc|v|id>
!                 + P(i/jk|bc).<b|I1|id>.<dc|t|jk> - P(i/jk).<m|I2|jk>.<bc|t|mi>
!  <b|I1|id> = - <|r|l>.<lb|v|id>,  <m|I2|ij> = - <|r|l>.<lm|v|ij>
!
SUBROUTINE preom_2p3h
  USE single_particle_orbits
  USE constants
  USE operator_storage
  USE configurations
  USE parallel

  IMPLICIT NONE
  INTEGER :: ch3,ch1,ch2,ch, chx, iind, bra,ket, bra_confs, nch, side
  INTEGER :: i,j,k, b,d,l,m, lind, iq
  COMPLEX(dpc), ALLOCATABLE :: acc(:)
  TYPE(index_list), ALLOCATABLE :: b_pr(:), m_pr(:)
  TYPE(block_storage), ALLOCATABLE :: i1_pr(:), i2_pr(:)

  IF ( iam == 0 ) WRITE(6,*) "...Computing Right-2p3h amplitudes..."

  nch = channels_2b%number_confs
  ALLOCATE( b_pr(nch), m_pr(nch), i1_pr(nch), i2_pr(nch) )

  ! partners of the target holes l per 2b channel: b with (l,b) hp, m with (l,m) hh
  DO ch = 1, nch
     DO ket = 1, number_2b(2,ch)
        l = lookup_2b_configs(2,ch)%ival2(1,ket)
        IF ( l /= r1_preom_ind(1) .and. l /= r1_preom_ind(2) ) cycle
        CALL add_partner(b_pr(ch), lookup_2b_configs(2,ch)%ival2(2,ket))
     end DO
     DO ket = 1, number_2b(1,ch)
        DO side = 1, 2
           l = lookup_2b_configs(1,ch)%ival2(side,ket)
           IF ( l /= r1_preom_ind(1) .and. l /= r1_preom_ind(2) ) cycle
           CALL add_partner(m_pr(ch), lookup_2b_configs(1,ch)%ival2(3-side,ket))
        end DO
     end DO
  end DO

  ! <b|I1|id> <-- - <|r|l>.<lb|v|id>, from V2(hphp) = <l-d|v|i-b>
  DO ch = 1, nch
     IF ( b_pr(ch)%n == 0 ) cycle
     ALLOCATE( i1_pr(ch)%cval(number_2b(2,ch), b_pr(ch)%n) )
     i1_pr(ch)%cval = 0.d0
     DO bra = 1, number_2b(2,ch)
        i = lookup_2b_configs(2,ch)%ival2(1,bra)
        d = lookup_2b_configs(2,ch)%ival2(2,bra)
        DO iq = 1, b_pr(ch)%n
           b = b_pr(ch)%idx(iq)
           DO lind = 1, 2
              l = r1_preom_ind(lind)
              IF ( hp_channel_2b%ival2(l,b) /= ch ) cycle
              chx = hp_channel_2bcross%ival2(l,d)
              IF ( chx == 0 ) cycle
              IF ( chx /= hp_channel_2bcross%ival2(i,b) ) cycle
              i1_pr(ch)%cval(bra,iq) = i1_pr(ch)%cval(bra,iq) - r1_preom(lind) * &
                   v2b_hphp_cross(chx)%cval(hp_config_2bcross%ival2(l,d), hp_config_2bcross%ival2(i,b))
           end DO
        end DO
     end DO
  end DO

  ! <m|I2|ij> <-- - <|r|l>.<lm|v|ij>
  DO ch = 1, nch
     IF ( m_pr(ch)%n == 0 ) cycle
     ALLOCATE( i2_pr(ch)%cval(number_2b(1,ch), m_pr(ch)%n) )
     i2_pr(ch)%cval = 0.d0
     DO iq = 1, m_pr(ch)%n
        m = m_pr(ch)%idx(iq)
        DO lind = 1, 2
           l = r1_preom_ind(lind)
           IF ( l == m ) cycle
           IF ( hh_channel_2b%ival2(l,m) /= ch ) cycle
           i2_pr(ch)%cval(:,iq) = i2_pr(ch)%cval(:,iq) - sign(1, m - l) * r1_preom(lind) * &
                v2b_hhhh(ch)%cval(hh_config_2b%ival2(l,m),:)
        end DO
     end DO
  end DO

  DO ch3 = ch3_preom_min, ch3_preom_max
     ch1       = ch1_preom3(ch3)
     bra_confs = number_2b(3,ch1)

     DO iind = 1, klimit_preom3(ch3)
        i   = klist_preom3(ch3)%ival2(iind,1)
        ch2 = klist_preom3(ch3)%ival2(iind,2)

        !$omp parallel default(shared) private(ket,j,k, acc)
        ALLOCATE( acc(bra_confs) )
        !$omp do schedule(dynamic)
        DO ket = 1, rows_preom3(ch3)%r(iind)%n
           j = lookup_2b_configs(1,ch2)%ival2(1,rows_preom3(ch3)%r(iind)%row(ket))
           k = lookup_2b_configs(1,ch2)%ival2(2,rows_preom3(ch3)%r(iind)%row(ket))
           IF ( i > j ) cycle
           acc = 0.d0
           ! <bc|r|ijk> <-- -P(bc).<b|r|il>.<lc|v|jk> - <d|r|jk>.<bc|v|id> + P(bc).<b|I1|id>.<dc|t|jk> - <m|I2|jk>.<bc|t|mi>
           CALL r3_diag1(i,j,k, 1, acc)
           CALL r3_diag2(i,j,k, 1, acc)
           CALL r3_diag3(i,j,k, 1, acc)
           CALL r3_diag4(i,j,k, 1, acc)
           ! <bc|r|ijk> <-- +P(bc).<b|r|jl>.<lc|v|ik> + <d|r|ik>.<bc|v|jd> - P(bc).<b|I1|jd>.<dc|t|ik> + <m|I2|ik>.<bc|t|mj>
           CALL r3_diag1(j,i,k, -1, acc)
           CALL r3_diag2(j,i,k, -1, acc)
           CALL r3_diag3(j,i,k, -1, acc)
           CALL r3_diag4(j,i,k, -1, acc)
           ! <bc|r|ijk> <-- -P(bc).<b|r|kl>.<lc|v|ij> - <d|r|ij>.<bc|v|kd> + P(bc).<b|I1|kd>.<dc|t|ij> - <m|I2|ij>.<bc|t|mk>
           CALL r3_diag1(k,i,j, 1, acc)
           CALL r3_diag2(k,i,j, 1, acc)
           CALL r3_diag3(k,i,j, 1, acc)
           CALL r3_diag4(k,i,j, 1, acc)
           r3_preom(ch3)%val1(iind)%cval(:,ket) = r3_preom(ch3)%val1(iind)%cval(:,ket) + acc
        end DO
        !$omp end do
        DEALLOCATE( acc )
        !$omp end parallel
     end DO
  end DO

  DO ch = 1, nch
     IF ( allocated(i1_pr(ch)%cval) ) DEALLOCATE( i1_pr(ch)%cval )
     IF ( allocated(i2_pr(ch)%cval) ) DEALLOCATE( i2_pr(ch)%cval )
  end DO
  DEALLOCATE( b_pr, m_pr, i1_pr, i2_pr )

  ! the i > j copies are only read by the dense test
  IF ( test == 4 ) CALL expand_preom_2p3h

CONTAINS

  !
  ! R3 diagram 1: <bc|r|xyz> <-- -P(bc).<b|r|xl>.<lc|v|yz>, y < z
  ! Loops over the hp kets (l,c) of the yz channel, contracts V2(hphh) with R2.
  !
  SUBROUTINE r3_diag1(x,y,z, phase1, acc)
    INTEGER, INTENT(IN) :: x,y,z, phase1
    COMPLEX(dpc), INTENT(INOUT) :: acc(:)
    INTEGER :: ch_yz,ch_xl, ket_yz,ket_xl, bra,hp0, bind, b,c,l
    COMPLEX(dpc) :: factor

    ch_yz  = hh_channel_2b%ival2(y,z)
    ket_yz = hh_config_2b%ival2(y,z)
    DO hp0 = 1, number_2b(2,ch_yz)
       l = lookup_2b_configs(2,ch_yz)%ival2(1,hp0)
       c = lookup_2b_configs(2,ch_yz)%ival2(2,hp0)
       IF ( l == x ) cycle
       ch_xl = hh_channel_2b%ival2(x,l)
       IF ( ch_xl == 0 ) cycle
       IF ( r2_preom_ind(2*ch_xl) == 0 ) cycle
       ket_xl = hh_config_2b%ival2(x,l)
       factor = -phase1 * sign(1, l - x) * v2b_hphh(ch_yz)%cval(hp0,ket_yz)
       DO bind = 1, 2
          b = r2_preom_ind(2*(ch_xl-1)+bind)
          IF ( b == c ) cycle
          IF ( pp_channel_2b%ival2(b,c) /= ch1 ) cycle
          bra = pp_config_2b%ival2(b,c)
          acc(bra) = acc(bra) + sign(1, c - b) * factor * r2_preom(ch_xl)%cval(bind,ket_xl)
       end DO
    end DO

  end SUBROUTINE r3_diag1

  !
  ! R3 diagram 2: <bc|r|xyz> <-- -<d|r|yz>.<bc|v|xd>, y < z
  ! Loops over the two particles d of the yz channel, contracts V2(pphp) with R2.
  !
  SUBROUTINE r3_diag2(x,y,z, phase1, acc)
    INTEGER, INTENT(IN) :: x,y,z, phase1
    COMPLEX(dpc), INTENT(INOUT) :: acc(:)
    INTEGER :: ch_yz, ket_yz, hp0, dind, d
    COMPLEX(dpc) :: factor

    ch_yz  = hh_channel_2b%ival2(y,z)
    IF ( r2_preom_ind(2*ch_yz) == 0 ) return
    ket_yz = hh_config_2b%ival2(y,z)
    DO dind = 1, 2
       d = r2_preom_ind(2*(ch_yz-1)+dind)
       IF ( hp_channel_2b%ival2(x,d) /= ch1 ) cycle
       hp0    = hp_config_2b%ival2(x,d)
       factor = -phase1 * r2_preom(ch_yz)%cval(dind,ket_yz)
       acc(:) = acc(:) + factor * v2b_pphp(ch1)%cval(:,hp0)
    end DO

  end SUBROUTINE r3_diag2

  !
  ! R3 diagram 3: <bc|r|xyz> <-- +P(bc).<b|I1|xd>.<dc|t|yz>, y < z
  ! Loops over the pp bras (d,c) of the yz channel, contracts I1 with T2.
  !
  SUBROUTINE r3_diag3(x,y,z, phase1, acc)
    INTEGER, INTENT(IN) :: x,y,z, phase1
    COMPLEX(dpc), INTENT(INOUT) :: acc(:)
    INTEGER :: ch_yz,ch_xd, ket_yz, bra,bra0,hp0, side, ib, b,c,d
    COMPLEX(dpc) :: factor

    ch_yz  = hh_channel_2b%ival2(y,z)
    ket_yz = hh_config_2b%ival2(y,z)
    DO bra0 = 1, number_2b(3,ch_yz)
       ! <dc|t|yz> from the stored <p1 p2|t|yz>, d on either side
       DO side = 1, 2
          d = lookup_2b_configs(3,ch_yz)%ival2(side,bra0)
          c = lookup_2b_configs(3,ch_yz)%ival2(3-side,bra0)
          ch_xd = hp_channel_2b%ival2(x,d)
          IF ( ch_xd == 0 ) cycle
          IF ( b_pr(ch_xd)%n == 0 ) cycle
          hp0    = hp_config_2b%ival2(x,d)
          factor = phase1 * (3 - 2*side) * t2_ccm(ch_yz)%cval(bra0,ket_yz)
          DO ib = 1, b_pr(ch_xd)%n
             b = b_pr(ch_xd)%idx(ib)
             IF ( b == c ) cycle
             IF ( pp_channel_2b%ival2(b,c) /= ch1 ) cycle
             bra = pp_config_2b%ival2(b,c)
             acc(bra) = acc(bra) + sign(1, c - b) * factor * i1_pr(ch_xd)%cval(hp0,ib)
          end DO
       end DO
    end DO

  end SUBROUTINE r3_diag3

  !
  ! R3 diagram 4: <bc|r|xyz> <-- -<m|I2|yz>.<bc|t|mx>, y < z
  ! Loops over the partners m of the yz channel, contracts I2 with T2.
  !
  SUBROUTINE r3_diag4(x,y,z, phase1, acc)
    INTEGER, INTENT(IN) :: x,y,z, phase1
    COMPLEX(dpc), INTENT(INOUT) :: acc(:)
    INTEGER :: ch_yz, ket_yz, ket0, im, m
    COMPLEX(dpc) :: factor

    ch_yz  = hh_channel_2b%ival2(y,z)
    IF ( m_pr(ch_yz)%n == 0 ) return
    ket_yz = hh_config_2b%ival2(y,z)
    DO im = 1, m_pr(ch_yz)%n
       m = m_pr(ch_yz)%idx(im)
       IF ( m == x ) cycle
       IF ( hh_channel_2b%ival2(m,x) /= ch1 ) cycle
       ket0   = hh_config_2b%ival2(m,x)
       factor = -phase1 * sign(1, x - m) * i2_pr(ch_yz)%cval(ket_yz,im)
       acc(:) = acc(:) + factor * t2_ccm(ch1)%cval(:,ket0)
    end DO

  end SUBROUTINE r3_diag4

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

end SUBROUTINE preom_2p3h


! <bc|r|ijk> <-- E(bc_ijk).<bc|r|ijk>, E = I2(b)+I2(c)-I3(i)-I3(j)-I3(k), on every stored row
SUBROUTINE preom_2p3h_diag
  USE single_particle_orbits
  USE constants
  USE operator_storage
  USE configurations
  USE parallel

  IMPLICIT NONE
  INTEGER :: ch3,ch1,ch2, iind, bra,ket, b,c,i,j,k
  COMPLEX(dpc) :: ei

  IF ( iam == 0 ) WRITE(6,*) "...Computing R3 diagonal..."

  DO ch3 = ch3_preom_min, ch3_preom_max
     ch1 = ch1_preom3(ch3)
     DO iind = 1, klimit_preom3(ch3)
        i   = klist_preom3(ch3)%ival2(iind,1)
        ch2 = klist_preom3(ch3)%ival2(iind,2)
        ei  = hbar1b_I3(i,i)
        !$omp parallel do default(shared) private(bra,ket,b,c,j,k)
        DO ket = 1, rows_preom3(ch3)%r(iind)%n
           j = lookup_2b_configs(1,ch2)%ival2(1,rows_preom3(ch3)%r(iind)%row(ket))
           k = lookup_2b_configs(1,ch2)%ival2(2,rows_preom3(ch3)%r(iind)%row(ket))
           DO bra = 1, number_2b(3,ch1)
              b = lookup_2b_configs(3,ch1)%ival2(1,bra)
              c = lookup_2b_configs(3,ch1)%ival2(2,bra)
              r3_preom(ch3)%val1(iind)%cval(bra,ket) = r3_preom(ch3)%val1(iind)%cval(bra,ket) * &
                   ( hbar1b_I2(b,b) + hbar1b_I2(c,c) - ei - hbar1b_I3(j,j) - hbar1b_I3(k,k) )
           end DO
        end DO
        !$omp end parallel do
     end DO
  end DO

end SUBROUTINE preom_2p3h_diag
