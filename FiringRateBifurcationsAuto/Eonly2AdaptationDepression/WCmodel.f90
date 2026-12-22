!----------------------------------------------------------------------
!----------------------------------------------------------------------
!   WCmodel : Wilson-Cowan model.
!       Here we analyze the bifurcation diagram of a Wilson-Cowan model 
!       with Smooth Sigmoidal activation functions.   
!----------------------------------------------------------------------
!----------------------------------------------------------------------

      SUBROUTINE FUNC(NDIM,U,ICP,PAR,IJAC,F,DFDU,DFDP)
!     ---------- ----

      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NDIM, ICP(*), IJAC
      DOUBLE PRECISION, INTENT(IN) :: U(NDIM), PAR(*)
      DOUBLE PRECISION, INTENT(OUT) :: F(NDIM)
      DOUBLE PRECISION, INTENT(INOUT) :: DFDU(NDIM,NDIM), DFDP(NDIM,*)


      DOUBLE PRECISION r_e,r_i_fixed,a,m,se,si,tau_e,tau_a,tau_m,a_e,b_e,a_a,b_a,a_m,b_m,w_ee,w_ei,w_a,w_m,Je,Jm
      DOUBLE PRECISION Iext_e,activ_func_e,activ_func_a,activ_func_m,d_activ_func_e,d_activ_func_a,d_activ_func_m,s
      INTEGER i,j
        
       !Define activation functions and the derivatives for the firing rates
       activ_func_e(s)=25 / (1+exp(a_e*(b_e - s)))
       d_activ_func_e(s)=25*a_e*exp(a_e*(b_e-s))/((1+exp(a_e*(b_e-s)))**2)
       activ_func_a(s)=Je / (1+exp(a_a*(b_a - s)))
       d_activ_func_a(s)=Je*a_a*exp(a_a*(b_a-s))/((1+exp(a_a*(b_a-s)))**2)
       activ_func_m(s)=Jm / (1+exp(a_m*(b_m - s)))
       d_activ_func_m(s)=Jm*a_m*exp(a_m*(b_m-s))/((1+exp(a_m*(b_m-s)))**2)

       !Set variables model
       r_e=U(1)
       a=U(2)
       m=U(3)

       !Set parameters model
       tau_e = 15
       tau_a = 3200
       tau_m = 120 
       a_e = 0.038
       b_e = 60
       a_a = 1
       b_a = 18
       a_m = 2
       b_m = 18
       w_m = 0.2
       w_ee = 6
       w_ei = 0
       Je = 20
       Jm = 100
       r_i_fixed = 0

       Iext_e = 0

       si = 1

       w_a=PAR(1)
       se=PAR(2) 

       !Define differential equations for the model
       F(1)= (-r_e+activ_func_e(w_ee*se*r_e-w_ei*si*r_i_fixed-w_a*a-w_m*m+Iext_e))/tau_e
       F(2)= (-a+activ_func_a(r_e))/tau_a
       F(3)= (-m+activ_func_m(r_e))/tau_m


      IF(IJAC.EQ.0)RETURN

        do i = 1, 3
                do j = 1, 3
                        DFDU(i,j)=0;
                end do
        end do

        DFDU(1,1)=(-1+w_ee*se*d_activ_func_e(w_ee*se*r_e-w_ei*si*r_i_fixed-w_a*a-w_m*m+Iext_e))/tau_e;
        DFDU(2,1)=(d_activ_func_a(r_e))/tau_a;
        DFDU(3,1)=(d_activ_func_m(r_e))/tau_m;

        DFDU(1,2)=(-w_a*d_activ_func_e(w_ee*se*r_e-w_ei*si*r_i_fixed-w_a*a-w_m*m+Iext_e))/tau_e;
        DFDU(2,2)=-1/tau_a;

        DFDU(1,3)=(-w_m*d_activ_func_e(w_ee*se*r_e-w_ei*si*r_i_fixed-w_a*a-w_m*m+Iext_e))/tau_e;
        DFDU(3,3)=-1/tau_m;


      IF(IJAC.EQ.1)RETURN

        do i = 1, 3
                do j = 1, 2
                        DFDP(i,j)=0;
                end do
        end do

       DFDP(1,1)=-a*d_activ_func_e(w_ee*se*r_e-w_ei*si*r_i_fixed-w_a*a-w_m*m+Iext_e)/tau_e
       DFDP(1,2)=(w_ee*r_e*d_activ_func_e(w_ee*se*r_e-w_ei*si*r_i_fixed-w_a*a-w_m*m+Iext_e))/tau_e

      END SUBROUTINE FUNC

      SUBROUTINE STPNT(NDIM,U,PAR,T)
!     ---------- -----

      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NDIM
      DOUBLE PRECISION, INTENT(INOUT) :: U(NDIM),PAR(*)
      DOUBLE PRECISION, INTENT(IN) :: T

      PAR(1)=2 ! w_a
      PAR(2)=1 ! se

      U(1)=19.9891
      U(2)=49.6609
      U(3)=0


      END SUBROUTINE STPNT

      SUBROUTINE BCND
      END SUBROUTINE BCND

      SUBROUTINE ICND
      END SUBROUTINE ICND

      SUBROUTINE FOPT
      END SUBROUTINE FOPT


!-----------------------------------------------------------
      DOUBLE PRECISION FUNCTION GETUY_MAX(U,NDX,NTST,NCOL)
      INTEGER, INTENT(IN) :: NDX,NCOL,NTST
      DOUBLE PRECISION, INTENT(IN) :: U(NDX,0:NCOL*NTST)
      DOUBLE PRECISION  :: AUX_Y(0:NTST*NCOL)

      AUX_Y=U(1,:)

      GETUY_MAX=MAXVAL(AUX_Y)

      END FUNCTION GETUY_MAX
!-----------------------------------------------------------
!-----------------------------------------------------------
      DOUBLE PRECISION FUNCTION GETUY_MIN(U,NDX,NTST,NCOL)
      INTEGER, INTENT(IN) :: NDX,NCOL,NTST
      DOUBLE PRECISION, INTENT(IN) :: U(NDX,0:NCOL*NTST)
      DOUBLE PRECISION  :: AUX_Y(0:NTST*NCOL)

      AUX_Y=U(1,:)

      GETUY_MIN=MINVAL(AUX_Y)

      END FUNCTION GETUY_MIN
!-----------------------------------------------------------

      SUBROUTINE PVLS(NDIM,U,PAR)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NDIM
      DOUBLE PRECISION, INTENT(IN) :: U(NDIM)
      DOUBLE PRECISION, INTENT(INOUT) :: PAR(*)
      DOUBLE PRECISION, EXTERNAL :: GETP,GETUY_MAX,GETUY_MIN
      INTEGER NDX,NCOL,NTST

      NDX=NINT(GETP('NDX',0,U))
      NTST=NINT(GETP('NTST',0,U))
      NCOL=NINT(GETP('NCOL',0,U))

      PAR(3)=GETUY_MIN(U,NDX,NTST,NCOL)
      PAR(4)=GETUY_MAX(U,NDX,NTST,NCOL)

      END SUBROUTINE PVLS
