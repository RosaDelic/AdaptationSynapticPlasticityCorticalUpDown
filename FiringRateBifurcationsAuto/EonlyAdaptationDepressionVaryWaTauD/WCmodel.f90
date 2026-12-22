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


      DOUBLE PRECISION r_e,r_i_fixed,a,x_e,se,si,tau_e,tau_a,tau_D,a_e,b_e,a_a,b_a,a_D,b_D,w_ee,w_ei,w_a,Je,Jd
      DOUBLE PRECISION Iext_e,activ_func_e,activ_func_a,activ_func_d,d_activ_func_e,d_activ_func_a,d_activ_func_d,s
      INTEGER i,j
        
       !Define activation functions and the derivatives for the firing rates
       activ_func_e(s)=25 / (1+exp(a_e*(b_e - s)))
       d_activ_func_e(s)=25*a_e*exp(a_e*(b_e-s))/((1+exp(a_e*(b_e-s)))**2)
       activ_func_a(s)=Je / (1+exp(a_a*(b_a - s)))
       d_activ_func_a(s)=Je*a_a*exp(a_a*(b_a-s))/((1+exp(a_a*(b_a-s)))**2)
       activ_func_d(s)=Jd / (1+exp(a_D*(b_D - s)))
       d_activ_func_d(s)=Jd*a_D*exp(a_D*(b_D-s))/((1+exp(a_D*(b_D-s)))**2)

       !Set variables model
       r_e=U(1)
       a=U(2)
       x_e=U(3)

       !Set parameters model
       tau_e = 15
       tau_a = 3200

       a_e = 0.038
       b_e = 60
       a_a = 1
       b_a = 18
       a_D = 0.5 
       b_D = 10

       w_ee = 6
       w_ei = 0
       Je = 20
       Jd = 0.008
       r_i_fixed = 0

       Iext_e = 0

       se = 1
       si = 1
       

       tau_D=PAR(1)
       w_a=PAR(2) 

       !Define differential equations for the model
       F(1)= (-r_e+activ_func_e(w_ee*se*x_e*r_e-w_ei*si*r_i_fixed-w_a*a+Iext_e))/tau_e
       F(2)= (-a+activ_func_a(r_e))/tau_a
       F(3)= (1-x_e)/tau_D-x_e*activ_func_d(r_e)


      IF(IJAC.EQ.0)RETURN

        do i = 1, 3
                do j = 1, 3
                        DFDU(i,j)=0;
                end do
        end do

        DFDU(1,1)=(-1+w_ee*se*x_e*d_activ_func_e(w_ee*se*x_e*r_e-w_ei*si*r_i_fixed-w_a*a+Iext_e))/tau_e;
        DFDU(2,1)=(d_activ_func_a(r_e))/tau_a;
        DFDU(3,1)=(-x_e*d_activ_func_d(r_e));

        DFDU(1,2)=(-w_a*d_activ_func_e(w_ee*se*x_e*r_e-w_ei*si*r_i_fixed-w_a*a+Iext_e))/tau_e;
        DFDU(2,2)=-1/tau_a;

        DFDU(1,3)=(w_ee*se*r_e*d_activ_func_e(w_ee*se*x_e*r_e-w_ei*si*r_i_fixed-w_a*a+Iext_e))/tau_e;
        DFDU(3,3)=-1/tau_D-activ_func_d(r_e);


      IF(IJAC.EQ.1)RETURN

        do i = 1, 3
                do j = 1, 2
                        DFDP(i,j)=0;
                end do
        end do

       DFDP(1,2)=-a*d_activ_func_e(w_ee*se*x_e*r_e-w_ei*si*r_i_fixed-w_a*a+Iext_e)/tau_e;

       DFDP(3,1)=-(1-x_e)/(tau_D**2);

      END SUBROUTINE FUNC

      SUBROUTINE STPNT(NDIM,U,PAR,T)
!     ---------- -----

      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NDIM
      DOUBLE PRECISION, INTENT(INOUT) :: U(NDIM),PAR(*)
      DOUBLE PRECISION, INTENT(IN) :: T

      PAR(1)=-10.0 ! Iext_e
      PAR(2)=0.0 ! Iext_i

      U(1)=7.71947
      U(2)=0.000685179
      U(3)=0.000000117609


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
