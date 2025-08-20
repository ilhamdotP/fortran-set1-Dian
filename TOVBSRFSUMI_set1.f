      PROGRAM TOVSOLVER                   
C     *********************************************************
C      Dian P
C      RMF BSP  for standard slow rotating isotropic NS, EDIT 23 mei 2019
C                  
C     *********************************************************
      IMPLICIT DOUBLE PRECISION (A-H,K,M,O-Z) 
C      INTEGER I, J, IM, NS, LI, N, IL, IN    
C      DIMENSION YA(10), EK(5,10), Y(10)
       INTEGER IL
C--------------------------------------------------------
C result save in file X.dat 
C--------------------
      OPEN (unit=8,STATUS='unknown',FILE='SINPA_FSUMI_set1.dat')
      OPEN (unit=9,STATUS='unknown',FILE='SINPA_FSUCRMI_set1.dat')

      HC  = 197.327D0
      PI  = 3.14159265358979D0      
      GS=1.325D-12
      MSS=1.1155D15
  
C---------------------------------------------------------------------
C  PCC is pressure in center
C  TUCT is trail initial condition for matric component nu

       DO 10 IL=278,278,1
       PCC=1.0D0*IL
       TUCT=0.1D-8

c       PCC=20D0
C------------------------------------------------------------------------
c Initial steps to calculate the correct initial condition for 
C matric component nu
C   ROS is radius in km
C   GMOS is mass functional in solar mass
C   MNURT is matric component nu in R
C   Rot is the correct initial condition for matric component nu
C
      CALL TOVI(PCC,TUCT,ROS,GMOS,MNURT)


C----------------------------------------------------------------------
      RNS=ROS*1.D3
      DBS=1.D0-2.D0*GS*GMOS*MSS/RNS

      KC=0.5D0*DLOG(DBS)-MNURT
      ROT= TUCT + KC

C----------------------------------------
C  Check matric nu
C----------------------------------------- 
c     CALL TOVI(PCC,ROT,ROS,GMOS,MAMA)
c      CMNUR=0.5D0*DLOG(1.D0-2.D0*GS*GMOS*MSS/RNS)
c      WRITE(*,*)MAMA,MNURT,CMNUR
C--------------------------------------------------      
C   ROS2 is radius in km calculate using initial correct nu
C   GMOS2 is mass functional in solar mass calculate using initial correct nu
C   MAMA is matric component nu in R calculate using initial correct nu
C   OMEGA is rotation frequency and KAPPA is nedded to calculate moment
C   of inertia
C   MOMIN is I/MR^2 dimesionless
C   MI is moment of inertia in 10^45 g cm^2
c     PMIN is stop criteria in the edge of NS
c     MX is correction of the mass estracted from mass functional
c    RGMOS2 is mass of NS with correct nu       
c----------------------------------------------------------
       PMIN=1.0D-9
       CALL TOVMI(PCC,ROT,ROS2,GMOS2,MNURT,OMEGA,KAPPA,PMIN,MX)
       RNS2=ROS2*1.D3
c-----------------------------------------------------------------------       
c       MOMIN=KAPPA/(GS*GMOS*MSS*RNS2*RNS2)
c     MI=MOMIN*1.98892D33*1.D10*GMOS*ROS2*ROS2/1.0D45
c------------------------------------------------------
c     edit anto
       RGMOS2=MX
       MOMIN=KAPPA/(GS*RGMOS2*MSS*RNS2*RNS2)
       MI=MOMIN*1.98892D33*1.D10*RGMOS2*ROS2*ROS2/1.0D45
c----------------------------------------------------------------------
!     b3 carrefull every EOS  has different PT
!     core only       
!     PT is stop criteria in the interface between core and inner crust
       
       PT=.4D0
       CALL TOVMI(PCC,ROT,RC,GMC,MNUC,OMEGAC,KAPPAC,PT,MXC)
       RNST=RC*1.D3
     
c       MOMINC=KAPPAC/(GS*GMC*MSS*RNST*RNST)
c       MIC=MOMINC*1.98892D33*1.D10*GMC*RT*RT/1.0D45

c       MICR=MI-MIC
c       MGCR=GMOS2-GMC
c       RPMIC=MICR/MI*1D2
c       RPMGC= MGCR/GMOS2*1D2       
c-----------------------------------------------------------------------       
c     edit anto
c     RGMC is mass of the core
c     MICR is moment inertia of the core
c     MGCR is mass of the crust
c     RPMIC is moment inertia ratio crust to total
c     RPMGC is mass ratio crust to total       

       
       RGMC=MXC
       
       MOMINC=KAPPAC/(GS*RGMC*MSS*RNST*RNST)
       MIC=MOMINC*1.98892D33*1.D10*RGMC*RC*RC/1.0D45

       MICR=MI-MIC
       MGCR=RGMOS2-RGMC
       RPMIC=MICR/MI*1D2
       RPMGC= MGCR/RGMOS2*1D2  
       

       WRITE(*,*)IL

       WRITE(8,*)IL,PCC,ROS2,RC,RGMOS2,GMOS2,MOMIN,MI
       WRITE(9,*)IL,RGMOS2,MGCR,MICR,RPMIC,RPMGC

 10   CONTINUE

       
      STOP
      END

C----------------------------------------------------------
C TOV Inertia Moment 
C--------------------------------------------
     
      SUBROUTINE TOVMI(PCC,TUCT,ROS,GMOS,MNURT,OMEGA,KAPPA,PMIN,MX)
      IMPLICIT DOUBLE PRECISION (A-H,K,M,O-Z) 
      INTEGER I, J, IM, NS, LI, N, IN    
      DIMENSION YA(10), EK(5,10), Y(10)
      HC  = 197.327D0

      OPEN (unit=2,STATUS='unknown',FILE='SINPA_PTANG_set1.dat')

C     IM = NUMBER OF EQUATIONS (7)
C     IN =  NUMBER OF FIRST ORDER DIFFERENTIAL EQUATIONS (6)


      IM=7
      IN=IM-1

C---------------------------------------------------
C     Y(1)=Pressure, 
C     Y(2)=mass correction,
C     Y(3)=Matric Nu
C     Y(4)=Omega, 
C     Y(5)=Kappa,
C     Y(6)=Star Mass,
C----------------------------------------------------
C     Y(7)=Energy Density, 

         
      Y(1)=PCC
      Y(3)=TUCT

      Y(2)=0.1D-8      
      Y(4)=0.1D-8
      Y(5)=0.1D-8
      Y(6)=0.1D-8
      

c--------------------------------------------------------------------------
c Compute initial Energy density
c---------------------------------------------------------------------      

      
      Y(7)=FED(PCC)


     
C     PU=INTERVAL OF radius FOR PRINTING, NS=NUMBER OF STEP IN ONE PRINT
C     INTERVAL OF T,XL=MAXIMUM radius TO STOP CALCULATION

      PU=1.0D-1
      NS=32
      XL=30.0D3

      H=PU/NS
      XP=1.0D-3
      HH=H/(2.0D0)

C     LINE NUMBER INITIALIZATION

      LI=0
 

 28   LI=LI+1

C     XB=OLD radius, XP=NEW radius, XM=MIDPOINT radius

      DO N=1,NS
         XB=XP
         XP=XP+H
         XM=XB+HH


C    COMPUTE K1, L1, M1, N1, O1, X1

         J=1
         DO I=1,IM
            YA(I)=Y(I)
         END DO
         XA=XB

   
         CALL FUNCX(EK,J,YA,XA,H,PTANG)

C    COMPUTE K2, L2, M2, N2, O2, X2

         J=2
         
         DO I=1,IN
            YA(I)=Y(I)+EK(1,I)/(2.D0)
         END DO
            P0=YA(1)
c--------------------------------------------------------------------------
c Call Presure vs energy and baryon densities parametrization (EOS)
c---------------------------------------------------------------------      

        ED=FED(P0)
        YA(7)=ED
c---------------------------------------------------------------------
                     
         XA=XM

         CALL FUNCX(EK,J,YA,XA,H,PTANG)

C    COMPUTE K3, L3, M3, N3, O3, X3

         J=3
         DO I=1,IN
            YA(I)=Y(I)+EK(2,I)/(2.D0)
         END DO
     

          P0=YA(1)

c--------------------------------------------------------------------------
c Call Presure vs energy and baryon densities parametrization (EOS)
c---------------------------------------------------------------------      

        ED=FED(P0)
        YA(7)=ED    
c---------------------------------------------------------------------- 
                               
         XA=XM


         CALL FUNCX(EK,J,YA,XA,H,PTANG)

C    COMPUTE K4, L4, M4, N4, O4, X4

         J=4
         DO I=1,IM
            YA(I)=Y(I)+EK(3,I)
         END DO

          P0=YA(1)

c--------------------------------------------------------------------------
c Call Presure vs energy and baryon densities parametrization (EOS)
c---------------------------------------------------------------------      

        ED=FED(P0)
        YA(7)=ED

c---------------------------------------------------------------------
                 

         XA=XP

         CALL FUNCX(EK,J,YA,XA,H,PTANG)

C    4-TH ORDER RUNGE KUTTA SCHEME

         DO I=1,IN
            Y(I)=Y(I)+(EK(1,I)+2.D0*EK(2,I)+2.D0*EK(3,I)+EK(4,I))/6.D0
         END DO
          P0=Y(1)

c--------------------------------------------------------------------------
c Call Presure vs energy and baryon density parametrization (EOS)
c---------------------------------------------------------------------      

        ED=FED(P0)
        Y(7)=ED
c---------------------------------------------------------------------  
                   
          
       END DO

       WRITE(2,*) Y(1),PTANG,XP/1.D3


       PS=Y(1)
         
c       PT=2.863D-1 
c       PMIN=1.0D-9 
      
       IF (PS .GT. PMIN  ) GOTO 28
     
       
      ROS=(XP/1.D3)
      GMOS=Y(2)
      MNURT=Y(3)
      MX=Y(6)

      OMET=Y(4)
      KAPAT=Y(5)
      ETA=1.D0/(OMET+2.D0*KAPAT/(XP*XP*XP))

      OMEGA=ETA*OMET
      KAPPA=ETA*KAPAT
     

   
      RETURN
      END





C--------------------------------------------------------------
C  TOV initial condition for nu
C----------------------------------------------------------

      SUBROUTINE TOVI(PCC,TUCT,ROS,GMOS,MNURT)
      IMPLICIT DOUBLE PRECISION (A-H,K,M,O-Z) 
      INTEGER I, J, IM, NS, LI, N, IN    
      DIMENSION YA(10), EK(5,10), Y(10)

      OPEN (unit=3,STATUS='unknown',FILE='SINPA_PTANG2_set1.dat')

      HC  = 197.327D0

C     IM = NUMBER OF EQUATIONS
C------------------------------------------
C     IN =  NUMBER OF FIRST ORDER DIFFERENTIAL EQUATIONS
C     Y(1)=Pressure, 
C     Y(2)=mass correction,
C     Y(3)=Matric Nu,  
C----------------------------------------------
C     Y(4)=Energy Density, 


      IM=4
      IN=IM-1  

      Y(1)=PCC
      Y(2)=0.1D-8
      Y(3)=TUCT

      
c--------------------------------------------------------------------------
c Call Presure vs energy and baryon densities parametrization (EOS)
c---------------------------------------------------------------------      
    
      Y(4)=FED(PCC)
     
     
C     PU=INTERVAL OF radius FOR PRINTING, NS=NUMBER OF STEP IN ONE PRINT
C     INTERVAL OF T,XL=MAXIMUM radius TO STOP CALCULATION

      PU=1.0D-1
      NS=16
      XL=20.0D3

      H=PU/NS
      XP=1.0D-3
      HH=H/(2.0D0)

C     LINE NUMBER INITIALIZATION

      LI=0
 

 28   LI=LI+1

C     XB=OLD radius, XP=NEW radius, XM=MIDPOINT radius

      DO N=1,NS
         XB=XP
         XP=XP+H
         XM=XB+HH

C    COMPUTE K1, L1, M1

         J=1
         DO I=1,IM
            YA(I)=Y(I)
         END DO
         XA=XB
   
         CALL FUNCT(EK,J,YA,XA,H,PTANG)

C    COMPUTE K2, L2, M2

         J=2
         
         DO I=1,IN
            YA(I)=Y(I)+EK(1,I)/(2.D0)
         END DO
         
        P0=YA(1)
c--------------------------------------------------------------------------
c Call Presure vs energy and baryon densities parametrization (EOS)
c---------------------------------------------------------------------      

        ED=FED(P0)
        YA(4)=ED
c---------------------------------------------------------------------

        
         XA=XM

         CALL FUNCT(EK,J,YA,XA,H,PTANG)

C    COMPUTE K3, L3, M3

         J=3
         DO I=1,IN
            YA(I)=Y(I)+EK(2,I)/(2.D0)
         END DO
     

          P0=YA(1)

c--------------------------------------------------------------------------
c Call Presure vs energy and baryon densities parametrization (EOS)
c---------------------------------------------------------------------      

        ED=FED(P0)
        YA(4)=ED 
                 
c---------------------------------------------------------------------- 
           
         XA=XM

         CALL FUNCT(EK,J,YA,XA,H,PTANG)

C    COMPUTE K4, L4, M4

         J=4
         DO I=1,IM
            YA(I)=Y(I)+EK(3,I)
         END DO

          P0=YA(1)

c--------------------------------------------------------------------------
c Call Presure vs energy and baryon densities parametrization (EOS)
c---------------------------------------------------------------------      

        ED=FED(P0)
        YA(4)=ED

c---------------------------------------------------------------------
                

         XA=XP

         CALL FUNCT(EK,J,YA,XA,H,PTANG)

C    4-TH ORDER RUNGE KUTTA SCHEME

         DO I=1,IN
            Y(I)=Y(I)+(EK(1,I)+2.D0*EK(2,I)+2.D0*EK(3,I)+EK(4,I))/6.D0
         END DO
          P0=Y(1)

c--------------------------------------------------------------------------
c Call Presure vs energy and baryon density parametrization (EOS)
c---------------------------------------------------------------------      

        ED=FED(P0)
        Y(4)=ED
c---------------------------------------------------------------------  
                  
          
       END DO

       WRITE(3,*) Y(1),PTANG,XP/1.D3,Y(4)

       PS=Y(1)
       PMIN=1.0D-9

 
     
      IF (PS .GT. PMIN  ) GOTO 28

      ROS=(XP/1.D3)
      GMOS=Y(2)
      MNURT=Y(3)
     
      
      RETURN
      END


       SUBROUTINE FUNCX(EK,J,YA,XA,H,PTANG)
C     *********************************************************
C     DEFINES TOV EQUATIONS 
C     STANDARD used to calculate Moment of inertia
C     *********************************************************
      IMPLICIT DOUBLE PRECISION (A-H,K-Z) 
      INTEGER J   
      DIMENSION EK(5,10), YA(10)
      PI  = 3.14159265358979D0      
      GS=1.325D-12
      MSS=1.1155D15
      HC  = 197.327D0
      RHOA=0.1
 
      PRESS=YA(1)
      MASST=YA(2)
      MNU=YA(3)
      OMGT=YA(4)
      KAPT=YA(5)
      
      EDEN=YA(7)
      DFEDP=DFED(PRESS)
      EXPMNU=EXP(MNU)
      EXPMMNU=EXP(-MNU)

C     *********************************************************
C     INPUT FREE PARAMETER 
C     ALPHA, BETA, GAMMA, THETA, CHI, KAPPA
C     *********************************************************
      
      ALP = 0.9D0
      BET = 1.D0
      GAM = 1.D0
      THET = 0.D0
      CHI  = 1.D0
      KAPP = 0.D0

C     *********************************************************
C     EQUATION FOR  
C     ALPHABAR, BETABAR, GAMMABAR, CHIBAR, KAPPABAR, SIGMA
C     *********************************************************
      
      EDEFF=EDEN+THET*PRESS

      ALPBAR=ALP-1.D0

      BETBAR=((BET-THET-1.D0)*PRESS/EDEFF)/(1.D0+PRESS/EDEFF)

      GAMBAR=(GAM-1.D0)*(GS*MASST*MSS/XA)
     &        /(1.D0-(2.D0*GS*MASST*MSS/XA)
     &        /(1.D0-2.D0*GS*MASST*MSS/XA))

      CHIBAR=(CHI-1.D0)*(4.D0*PI*XA*XA*XA/(MASST*MSS))
     &        /(1.D0+4.D0*PI*XA*XA*XA*PRESS/(MASST*MSS))

      KAPPBAR=(KAPP/4.D0)*(EDEN/RHOA)*DFEDP
     &        /(1.D0+(KAPP/4.D0)*(EDEN/RHOA)*DFEDP)

      DEL=(1.D0+ALPBAR)*(1.D0+BETBAR)*(1.D0+CHIBAR)
     &    *(1.D0+GAMBAR)*(1.D0+KAPPBAR)-1.D0

      DPRESS=-GS*EDEFF*MASST*MSS/(XA*XA)
     &       *(1.D0+PRESS/EDEFF)
     &       *(1.D0+4.D0*PI*XA*XA*XA*PRESS/(MSS*MASST))
     &       /(1.D0-2.D0*GS*MASST*MSS/XA)

      SIG=-XA/2.D0*(DPRESS)*DEL
      PTANG=PRESS-SIG

C    **********************************************************

      EK(J,1)=-GS*ALP*EDEN*MASST*MSS*H/(XA*XA)
     &        *(1.D0+BET*PRESS/EDEN)
     &       *(1.D0+4.D0*CHI*PI*XA*XA*XA*PRESS/(MSS*MASST))
     &       /(1.D0-2.D0*GAM*GS*MASST*MSS/XA)
     &       /(1.D0+(KAPP/4.D0)*(EDEN/RHOA)*DFEDP)
 
      EK(J,2)=4.D0*PI*XA*XA*EDEFF*H/MSS
 
      EK(J,3)=GS*MASST*MSS*H/(XA*XA)
     &       *(1.D0+4.D0*PI*XA*XA*XA*PRESS/(MSS*MASST))
     &       /(1.D0-2.D0*GS*MASST*MSS/XA)

      EK(J,4)=6.D0*EXPMNU*H/DSQRT(1.D0-2.D0*GS*MASST*MSS/XA)
     &     *KAPT/(XA*XA*XA*XA)

      EK(J,5)=GS*8.D0*PI*(XA*XA*XA*XA)*EXPMMNU*EDEFF*H/3.D0
     &        *(1.D0+PRESS/EDEFF)*OMGT
     &        /DSQRT(1.D0-2.D0*GS*MASST*MSS/XA)
     &        *(1.D0+SIG/(EDEFF+PRESS))
 
      EK(J,6)=4.D0*PI*XA*XA*EDEN*H/MSS

      RETURN
      END


      SUBROUTINE FUNCT(EK,J,YA,XA,H,PTANG)
C     *********************************************************
C     DEFINES TOV EQUATIONS 
C     STANDARD used to calculate initial condition for nu
C     *********************************************************
      IMPLICIT DOUBLE PRECISION (A-H,K-Z) 
      INTEGER J   
      DIMENSION EK(5,10), YA(10)
      PI  = 3.14159265358979D0      
      GS=1.325D-12
      MSS=1.1155D15
      HC  = 197.327D0
      RHOA=1.D6
 
      EDEN=YA(4)  
      PRESS=YA(1)
      MASST=YA(2)
      MNU=YA(3)
      DFEDP=DFED(PRESS)

C     *********************************************************
C     INPUT FREE PARAMETER 
C     ALPHA, BETA, GAMMA, THETA, CHI, KAPPA
C     *********************************************************
      
      ALP = 0.9D0
      BET = 1.D0
      GAM = 1.D0
      THET = 0.D0
      CHI  = 1.D0
      KAPP = 0.D0

C     *********************************************************
C     EQUATION FOR  
C     ALPHABAR, BETABAR, GAMMABAR, CHIBAR, KAPPABAR, SIGMA
C     *********************************************************
      
      EDEFF=EDEN+THET*PRESS

      ALPBAR=ALP-1.D0

      BETBAR=((BET-THET-1.D0)*PRESS/EDEFF)/(1.D0+PRESS/EDEFF)

      GAMBAR=(GAM-1.D0)*(GS*MASST*MSS/XA)
     &        /(1.D0-(2.D0*GS*MASST*MSS/XA)
     &        /(1.D0-2.D0*GS*MASST*MSS/XA))

      CHIBAR=(CHI-1.D0)*(4.D0*PI*XA*XA*XA/(MASST*MSS))
     &        /(1.D0+4.D0*PI*XA*XA*XA*PRESS/(MASST*MSS))

      KAPPBAR=(KAPP/4.D0)*(EDEN/RHOA)*DFEDP
     &        /(1.D0+(KAPP/4.D0)*(EDEN/RHOA)*DFEDP)

      DEL=(1.D0+ALPBAR)*(1.D0+BETBAR)*(1.D0+CHIBAR)
     &    *(1.D0+GAMBAR)*(1.D0+KAPPBAR)-1.D0

      DPRESS=-GS*EDEFF*MASST*MSS/(XA*XA)
     &       *(1.D0+PRESS/EDEFF)
     &       *(1.D0+4.D0*PI*XA*XA*XA*PRESS/(MSS*MASST))
     &       /(1.D0-2.D0*GS*MASST*MSS/XA)

      SIG=-XA/2.D0*(DPRESS)*DEL
      PTANG=PRESS-SIG

C    **********************************************************

      EK(J,1)=-GS*ALP*EDEN*MASST*MSS*H/(XA*XA)
     &        *(1.D0+BET*PRESS/EDEN)
     &       *(1.D0+4.D0*CHI*PI*XA*XA*XA*PRESS/(MSS*MASST))
     &       /(1.D0-2.D0*GAM*GS*MASST*MSS/XA)
     &       /(1.D0+(KAPP/4.D0)*(EDEN/RHOA)*DFEDP)
 
      EK(J,2)=4.D0*PI*XA*XA*EDEFF*H/MSS
 
      EK(J,3)=GS*MASST*MSS*H/(XA*XA)
     &       *(1.D0+4.D0*PI*XA*XA*XA*PRESS/(MSS*MASST))
     &       /(1.D0-2.D0*GS*MASST*MSS/XA)


      RETURN
      END

C---------------------------------------------------------------------
C  Energy density as a function of pressure
C------------------------------------------------------------------
 
      FUNCTION FED(P0)
      IMPLICIT DOUBLE PRECISION (A-H,K-Z)

        IF ( P0 .GT. 50.D0 ) THEN


        FED= 161.43665801008726 + 8.47997299273598*P0 - 
     -  0.09826229411057467*P0**2 + 
     -  0.0013156381303586313*P0**3 - 
     -  0.000012864149909705581*P0**4 + 
     -  9.116179524905738D-8*P0**5 - 
     -  4.684969168970786D-10*P0**6 + 
     -  1.7404361302193784D-12*P0**7 - 
     -  4.616594985598891D-15*P0**8 + 
     -  8.5116292059392D-18*P0**9 - 
     -  1.0350255851534616D-20*P0**10 + 
     -  7.456624264857415D-24*P0**11 - 
     -  2.408900534028873D-27*P0**12 




  

        ELSE IF ( P0 .GT. 0.400D0   .AND. P0 .LE. 50.D0 ) THEN


        FED=54.845753912199584 + 53.03467578766301*P0 - 
     -  10.776095185802605*P0**2 + 
     -  1.5318888345399237*P0**3 - 
     -  0.13600308691053628*P0**4 + 
     -  0.007827767531319797*P0**5 - 
     -  0.0003016803693443823*P0**6 + 
     -  7.925858361018508D-6*P0**7 - 
     -  1.4224821353631722D-7*P0**8 + 
     -  1.7149566130559053D-9*P0**9 - 
     -  1.3275330916140444D-11*P0**10 + 
     -  5.958743513395005D-14*P0**11 - 
     -  1.17858114665137D-16*P0**12

     
     
       ELSE IF (P0 .GT. 4.99313436D-4 .AND. P0 .LE. 0.400D0  ) THEN


       FED=0.19039558865010497 + 731.8259161144139*P0 - 
     -  11042.062335028828*P0**2 + 
     -  140627.79691249077*P0**3 - 
     -  1.150292238514299D6*P0**4 + 
     -  6.126157702916716D6*P0**5 - 
     -  2.1883529222886838D7*P0**6 + 
     -  5.343972827178214D7*P0**7 - 
     -  8.954616484589607D7*P0**8 + 
     -  1.0135890089373134D8*P0**9 - 
     -  7.411364266572945D7*P0**10 + 
     -  3.1613140195446998D7*P0**11 - 
     -  5.97556924893294D6*P0**12


        ELSE
        
       FED=7.405868060399274D-4 + 714.60658392886D0*P0
     &  - 1.1556601395474602D6*P0**2 + 2.365618005585925D9*P0**3
     &  - 1.752008202465829D12*P0**4

   
       
        END IF

   
      RETURN
      END

C---------------------------------------------------------------------
C  Turunan Energy density as a function of pressure (dEps/dP)
C------------------------------------------------------------------
 
      FUNCTION DFED(P0)
      IMPLICIT DOUBLE PRECISION (A-H,K-Z)

        IF ( P0 .GT. 50.D0 ) THEN

        DFED= 8.47997299273598 - 
     -  2.D0*0.09826229411057467*P0 + 
     -  3.D0*0.0013156381303586313*P0**2 - 
     -  4.D0*0.000012864149909705581*P0**3 + 
     -  5.D0*9.116179524905738D-8*P0**4 - 
     -  6.D0*4.684969168970786D-10*P0**5 + 
     -  7.D0*1.7404361302193784D-12*P0**6 - 
     -  8.D0*4.616594985598891D-15*P0**7 + 
     -  9.D0*8.5116292059392D-18*P0**8 - 
     -  10.D0*1.0350255851534616D-20*P0**9 + 
     -  11.D0*7.456624264857415D-24*P0**10 - 
     -  12.D0*2.408900534028873D-27*P0**11

        ELSE IF ( P0 .GE.  3.122D-1 .AND. P0 .LE. 50.D0 ) THEN

        DFED= 53.03467578766301 - 
     -  2.D0*10.776095185802605*P0 + 
     -  3.D0*1.5318888345399237*P0**2 - 
     -  4.D0*0.13600308691053628*P0**3 + 
     -  5.D0*0.007827767531319797*P0**4 - 
     -  6.D0*0.0003016803693443823*P0**5 + 
     -  7.D0*7.925858361018508D-6*P0**6 - 
     -  8.D0*1.4224821353631722D-7*P0**7 + 
     -  9.D0*1.7149566130559053D-9*P0**8 - 
     -  10.D0*1.3275330916140444D-11*P0**9 + 
     -  11.D0*5.958743513395005D-14*P0**10 - 
     -  12.D0*1.17858114665137D-16*P0**11
    
        ELSE IF (P0 .GT. 4.99313436D-4 .AND. P0 .LT. 3.122D-1) THEN

        DFED= 731.8259161144139 - 
     -  2.D0*11042.062335028828*P0 + 
     -  3.D0*140627.79691249077*P0**2 - 
     -  4.D0*1.150292238514299D6*P0**3 + 
     -  5.D0*6.126157702916716D6*P0**4 - 
     -  6.D0*2.1883529222886838D7*P0**5 + 
     -  7.D0*5.343972827178214D7*P0**6 - 
     -  8.D0*8.954616484589607D7*P0**7 + 
     -  9.D0*1.0135890089373134D8*P0**8 - 
     -  10.D0*7.411364266572945D7*P0**9 + 
     -  11.D0*3.1613140195446998D7*P0**10 - 
     -  12.D0*5.97556924893294D6*P0**11

        ELSE
        
        DFED= 714.60658392886D0
     &  - 2.D0*1.1556601395474602D6*P0
     &  + 3.D0*2.365618005585925D9*P0**2
     &  - 4.D0*1.752008202465829D12*P0**3
        
        END IF

      RETURN
      END

c---------------------------------------------------------------------
C end of the code
