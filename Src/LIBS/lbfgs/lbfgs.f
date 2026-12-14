       SUBROUTINE LBFGS(N,M,X,G,E,DXMAX,GTOL,CNTROL,H,IH)
c
C Directs a limited memory BFGS minimization of a function which
C is evaluated by the calling program.
c
c The minimization program is from 
c
c       [1] R. H. Byrd, P. Lu, J. Nocedal and C. Zhu, ``A limited
c       memory algorithm for bound constrained optimization'',
c       SIAM J. Scientific Computing 16 (1995), no. 5, pp. 1190--1208.
c
c and this subroutine is a wrapper written 3 October 2006 
c by J.L. Martins to make it the most SIMILAR possible to 
c conjgr subroutine of SIESTA.
c
c  THE DIMENSIONS AND VARIABLES ARE NOT THE SAME!!!!!!!!!!!!!
c
c  A stop of setulb with a large gradient is not convergence.
c  19 November 2026. JLM+claude
c
c  FACTR 1.0D5  4 December 2026. JLM+claude
c
c  REAL*8 replaced by real(REAL64), constants of kind REAL64, character(len=n).
c  5 December 2026. JLM+claude
c
c  The length of the first step after a start is the smallest of STEP1, DXMAX
c  and STEPR*|G| (it was always DXMAX).  A restart near the minimum does not
c  leave the converged structure.  14 December 2026. JLM+claude
c
c  DXMAX is the largest change of each variable in all the steps, STPLIM of
c  setulb (it was only the length of the first).  14 December 2026. JLM+claude
c
c  If the gradient satisfies GTOL returns with X unchanged (it was the next
c  trial position).  14 December 2026. JLM+claude
c
C  N     : INPUT SPACE DIMENSIONALITY
C  M     ; MAXIMUM NUMBER OF VARIABLE METRIC CORRECTIONS
C          USED TO DEFINE THE LIMITED MEMORY MATRIX
C  X     : INPUT POSITION AT WHICH GRADIENT HAS BEEN EVALUATED AND
C          OUTPUT NEW POSITION AT WHICH GRADIENT MUST BE EVALUATED NEXT
C  G     : INPUT GRADIENT (WITH A MINUS SIGN, OR ACTIVATE A LINE BELOW)
C  E     ; ENERGY/ENTHALPY
C  DXMAX : INPUT MAXIMUM ALLOWED DISPLACEMENT IN EACH STEP
C  GTOL  : INPUT MAXIMUM FINAL VALUE FOR GRADIENT COMPONENT
C  cntrol: MUST BE MADE ZERO BEFORE
C          FIRST CALL. IF IT IS ZERO ON OUTPUT, MINIMIZATION IS
C          CONVERGED FOR THE INPUT X. OTHERWISE, CALCULATE GRADIENT AT THE NEW
C          POSITION AND CALL AGAIN THIS ROUTINE. 
c          If it is -1 an error has ocurred, if it is -2 the minimization
c          stopped with a gradient larger than gtol.
C
C          DO NOT MODIFY ANY
C          ARGUMENT OTHER THAN G BETWEEN CALLS.
C
C  H,IH  : AUXILIARY ARRAY WHICH MUST NOT BE MODIFIED BETWEEN CALLS
C

       IMPLICIT NONE
       INTEGER, PARAMETER :: REAL64 = SELECTED_REAL_KIND(12)
C
C      Passed variables
C      
       INTEGER N,M
       REAL(REAL64) X(N),G(N),E,DXMAX(N),GTOL(N),CNTROL
C
C      Passed work variables (should not be changed)
C       
       REAL(REAL64) H( (2*M+7)*N + 11*M*M+8*M )
       INTEGER IH(4*N) 
C
C      Local variables
c       
       CHARACTER(LEN=60) TASK,CSAVE
       INTEGER IPRINT,ISAVE(44)
       LOGICAL LSAVE(4)
       REAL(REAL64) DSAVE(29)
       REAL(REAL64) FACTR,GTX
       REAL(REAL64) SCAL,GNORM,DXM,STPLIM
       INTEGER I,ICONV
       
       SAVE CSAVE,DSAVE,ISAVE,LSAVE
       SAVE TASK,IPRINT,FACTR,SCAL
C
C      FIRST STEP.  STEPR IS THE INVERSE OF A TYPICAL SECOND DERIVATIVE
C      (BOHR**2/HARTREE), STEP1 THE LARGEST LENGTH (BOHR)
C
       REAL(REAL64), PARAMETER :: STEPR = 1.0_REAL64
       REAL(REAL64), PARAMETER :: STEP1 = 0.01_REAL64
C
C      CONVERGED, KEEPS X
C
       ICONV = 1
       DO I=1,N
         IF(ABS(G(I)) .GT. GTOL(I)) ICONV = 0
       ENDDO
       IF(ICONV .EQ. 1) THEN
         CNTROL = 0.0_REAL64
         RETURN
       ENDIF
C
       IF (NINT(CNTROL) .EQ. 0) THEN
         DO I=1,N
           H(N+I) = 0.0_REAL64
           H(2*N+I) = 0.0_REAL64
           IH(I) = 0
         ENDDO
         FACTR = 1.0E5_REAL64
         TASK = 'START'
         IPRINT = -1        
C
C        SETULB STARTS WITH A STEP OF LENGTH ONE IN THE TRANSFORMED
C        COORDINATES.  SCAL DOES NOT CHANGE THE FOLLOWING STEPS,
C        ALWAYS LIMITED TO DXMAX BY STPLIM.
C
         GNORM = 0.0_REAL64
         DXM = 0.0_REAL64
         DO I=1,N
           GNORM = GNORM + G(I)*G(I)
           DXM = MAX(DXM,DXMAX(I))
         ENDDO
         GNORM = SQRT(GNORM)
         SCAL = MIN(DXM,STEP1,STEPR*GNORM)/DXM
       ENDIF
C
       STPLIM = 1.0_REAL64/SCAL
C
C      CHANGES THE METRIC SO THAT TRANSFORMED DXMAX IS IDENTITY
C       
       GTX = GTOL(1)*DXMAX(1)*SCAL
       DO I=1,N
         X(I) = X(I)/(DXMAX(I)*SCAL)
         H(I) = -G(I)*DXMAX(I)*SCAL
         GTX = MIN(GTX,GTOL(I)*DXMAX(I)*SCAL)
       ENDDO
       
       
       DO I=1,10
         IF(TASK(1:2) .EQ. 'FG') GOTO 503
       
          CALL SETULB(N,M,X,H(N+1),H(2*N+1),IH(1),E,H(1),FACTR,
     1                GTX,STPLIM,H(3*N+1),IH(N+1),TASK,IPRINT,
     2                CSAVE,LSAVE,ISAVE,DSAVE)
     
       ENDDO
       
 503   CONTINUE
       
          CALL SETULB(N,M,X,H(N+1),H(2*N+1),IH(1),E,H(1),FACTR,
     1                GTX,STPLIM,H(3*N+1),IH(N+1),TASK,IPRINT,
     2                CSAVE,LSAVE,ISAVE,DSAVE)
     
       DO I=1,10
         IF(TASK(1:5) .NE. 'NEW_X' ) GOTO 504
       
          CALL SETULB(N,M,X,H(N+1),H(2*N+1),IH(1),E,H(1),FACTR,
     1                GTX,STPLIM,H(3*N+1),IH(N+1),TASK,IPRINT,
     2                CSAVE,LSAVE,ISAVE,DSAVE)
            
       ENDDO
       
 504   CONTINUE
 
       DO I=1,N
         X(I) = X(I)*DXMAX(I)*SCAL
       ENDDO
       
       IF(TASK(1:2) .EQ. 'FG' .OR. TASK(1:5) .EQ. 'NEW_X') THEN
         CNTROL = 1.0_REAL64
       ELSEIF(TASK(1:4) .EQ. 'CONV') THEN
c
c        setulb also stops when the energy no longer decreases (factr)
c
         CNTROL =-2.0_REAL64
       ELSE
         CNTROL =-1.0_REAL64
       ENDIF

       RETURN
       END
