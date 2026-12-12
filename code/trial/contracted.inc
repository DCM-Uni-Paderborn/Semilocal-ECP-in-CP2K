SUBROUTINE contracted(center,pot,forces,atom_energy)
      TYPE(ecp_center), INTENT(INOUT) :: center
      TYPE(sgp_potential_type), INTENT(IN) :: pot
      LOGICAL, INTENT(IN) :: forces
      REAL(dp), INTENT(INOUT) :: atom_energy
      INTEGER :: edge,i,j,ia,ib,mu,nu,row,col,g,l,k,group,nf,ld,t,first,nmax,degree
      REAL(dp), ALLOCATABLE :: v(:)
      REAL(dp), POINTER :: h(:,:)
      REAL(dp) :: rho,factor,da(3),db(3)
      nf=MERGE(1,0,forces)
      nmax=0
      degree=0
      DO i=1,center%count
         ASSOCIATE(basis=>center%sites(i)%basis)
            degree=MAX(degree,MAXVAL(basis%lmax(:basis%nset)))
            nmax=MAX(nmax,MAXVAL(basis%nsgf_set(:basis%nset)))
         END ASSOCIATE
      END DO
      CALL ext_begin(degree,pot%sl_lmax+1)
      DO l=0,pot%sl_lmax
         IF(pot%npot(l)>0) CALL ext_pot(l,pot%npot(l),pot%nrpot(1,l),pot%apot(1,l),pot%bpot(1,l))
      END DO
      CALL ext_pot(pot%sl_lmax+1,0,0,0._dp,1._dp)
      group=0
      DO i=1,center%count
         ASSOCIATE(a=>center%sites(i),basis=>center%sites(i)%basis)
            DO g=1,SIZE(a%groups)
               ASSOCIATE(ga=>a%groups(g))
                  group=group+1
                  ga%offset=group
                  k=ga%iset
                  ld=SIZE(basis%sphi,1)
                  t=ncoset(basis%lmax(k))
                  DO l=basis%lmin(k),basis%lmax(k)
                     first=(ga%first-1)*t+ncoset(l-1)+1
                     CALL ext_shell(group,a%r,l,ga%last-ga%first+1,basis%zet(ga%first,k), &
                                    ga%nsgf,t,ld,basis%sphi(first,ga%start))
                  END DO
               END ASSOCIATE
            END DO
         END ASSOCIATE
      END DO
      ALLOCATE(v(nmax*nmax*(1+6*nf)))
      DO edge=1,center%npair
         ASSOCIATE(pair=>center%pairs(edge))
            ASSOCIATE(a=>center%sites(pair%a),b=>center%sites(pair%b))
               factor=MERGE(1._dp,2._dp,a%atom==b%atom)
               da=0._dp
               db=0._dp
               h=>pair%h
               DO ia=1,SIZE(a%groups)
                  DO ib=1,SIZE(b%groups)
                     ASSOCIATE(ga=>a%groups(ia),gb=>b%groups(ib))
                        IF(ga%radius+gb%radius<pair%distance) CYCLE
                        IF(a%basis%set_radius(ga%iset)+b%basis%set_radius(gb%iset)<pair%distance) CYCLE
                        CALL ext_pair(ga%offset,gb%offset,nf,ga%nsgf,gb%nsgf,v)
                        t=ga%nsgf*gb%nsgf
                        DO j=1,gb%nsgf
                           nu=gb%start+j-1
                           DO i=1,ga%nsgf
                              mu=ga%start+i-1
                              row=MERGE(nu,mu,a%atom>b%atom)
                              col=MERGE(mu,nu,a%atom>b%atom)
                              k=(j-1)*ga%nsgf+i
!$OMP ATOMIC UPDATE
                              h(row,col)=h(row,col)+v(k)
                              IF(.NOT.ASSOCIATED(pair%density)) CYCLE
                              rho=factor*pair%density(row,col)
                              atom_energy=atom_energy+rho*v(k)
                              IF(forces) THEN
                                 da=da+rho*v(k+t:k+3*t:t)
                                 db=db+rho*v(k+4*t:k+6*t:t)
                              END IF
                           END DO
                        END DO
                     END ASSOCIATE
                  END DO
               END DO
               a%gradient=a%gradient+da
               b%gradient=b%gradient+db
            END ASSOCIATE
         END ASSOCIATE
      END DO
   END SUBROUTINE contracted
