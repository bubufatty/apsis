C APSIS DATA-DRIVEN REPLACEMENT FOR THE SOFA iau_DAT ENTRY POINT.
C
C iau_DAT is the one SOFA routine that the SOFA license explicitly
C permits applications to replace.  The canonical SOFA algorithms remain
C unchanged; this wrapper supplies Delta(AT) from a table configured
C once during process initialization.  Before configuration, and for
C dates before the configured table, it delegates to the renamed
C official 2023-10-11 implementation, apsis_SOFA_DAT_BUILTIN.

      SUBROUTINE apsis_CONFIGURE_DAT ( N, MJD, DATS, VFROM, VUNTIL,
     :                                 SHA256, J )
      IMPLICIT NONE
      INTEGER N, J, I
      DOUBLE PRECISION MJD(N), DATS(N), VFROM, VUNTIL
      CHARACTER*64 SHA256
      INTEGER MAXREC
      PARAMETER ( MAXREC = 128 )
      LOGICAL CONFIGURED
      INTEGER NREC
      DOUBLE PRECISION RMJD(MAXREC), RDAT(MAXREC), VALID_FROM,
     :                 VALID_UNTIL
      CHARACTER*64 DATA_SHA256
      COMMON /APSIS_DAT_STATE/ CONFIGURED, NREC, RMJD, RDAT,
     :                         VALID_FROM, VALID_UNTIL, DATA_SHA256
      SAVE /APSIS_DAT_STATE/

      J = 0
      IF ( CONFIGURED ) THEN
         J = 1
         RETURN
      END IF
      IF ( N.LT.1 .OR. N.GT.MAXREC ) THEN
         J = -1
         RETURN
      END IF
      IF ( VFROM.NE.VFROM .OR. VUNTIL.NE.VUNTIL .OR.
     :     VFROM.GT.VUNTIL ) THEN
         J = -2
         RETURN
      END IF
      DO 1 I=1,N
         IF ( MJD(I).NE.MJD(I) .OR. DATS(I).NE.DATS(I) ) THEN
            J = -3
            RETURN
         END IF
         IF ( MJD(I).NE.DNINT(MJD(I)) .OR.
     :        DATS(I).NE.DNINT(DATS(I)) ) THEN
            J = -3
            RETURN
         END IF
         IF ( I.GT.1 ) THEN
            IF ( MJD(I).LE.MJD(I-1) ) THEN
               J = -4
               RETURN
            END IF
            IF ( ABS(DATS(I)-DATS(I-1)).NE.1D0 ) THEN
               J = -5
               RETURN
            END IF
         END IF
 1    CONTINUE
      IF ( ABS(MJD(1)-VFROM).GT.1D-9 .OR.
     :     ABS(MJD(1)-41317D0).GT.1D-9 .OR.
     :     ABS(DATS(1)-10D0).GT.1D-9 .OR.
     :     VUNTIL.LE.MJD(N) ) THEN
         J = -6
         RETURN
      END IF

      NREC = N
      DO 2 I=1,N
         RMJD(I) = MJD(I)
         RDAT(I) = DATS(I)
 2    CONTINUE
      VALID_FROM = VFROM
      VALID_UNTIL = VUNTIL
      DATA_SHA256 = SHA256
      CONFIGURED = .TRUE.
      END

      SUBROUTINE apsis_DAT_PROVIDER_STATE ( ISCONFIGURED, VFROM,
     :                                      VUNTIL, SHA256 )
      IMPLICIT NONE
      LOGICAL ISCONFIGURED, CONFIGURED
      INTEGER MAXREC, NREC
      PARAMETER ( MAXREC = 128 )
      DOUBLE PRECISION VFROM, VUNTIL, RMJD(MAXREC), RDAT(MAXREC),
     :                 VALID_FROM, VALID_UNTIL
      CHARACTER*64 SHA256, DATA_SHA256
      COMMON /APSIS_DAT_STATE/ CONFIGURED, NREC, RMJD, RDAT,
     :                         VALID_FROM, VALID_UNTIL, DATA_SHA256
      SAVE /APSIS_DAT_STATE/

      ISCONFIGURED = CONFIGURED
      VFROM = VALID_FROM
      VUNTIL = VALID_UNTIL
      SHA256 = DATA_SHA256
      END

      SUBROUTINE iau_DAT ( IY, IM, ID, FD, DELTAT, J )
      IMPLICIT NONE
      INTEGER IY, IM, ID, J
      DOUBLE PRECISION FD, DELTAT
      INTEGER MAXREC, NREC, JS, I
      PARAMETER ( MAXREC = 128 )
      LOGICAL CONFIGURED
      DOUBLE PRECISION RMJD(MAXREC), RDAT(MAXREC), VALID_FROM,
     :                 VALID_UNTIL, DJM0, DJM, QUERY
      CHARACTER*64 DATA_SHA256
      COMMON /APSIS_DAT_STATE/ CONFIGURED, NREC, RMJD, RDAT,
     :                         VALID_FROM, VALID_UNTIL, DATA_SHA256
      SAVE /APSIS_DAT_STATE/

      IF ( .NOT.CONFIGURED ) THEN
         CALL apsis_SOFA_DAT_BUILTIN ( IY, IM, ID, FD, DELTAT, J )
         RETURN
      END IF

      CALL iau_CAL2JD ( IY, IM, ID, DJM0, DJM, JS )
      IF ( JS.LT.0 ) THEN
         J = JS
         DELTAT = 0D0
         RETURN
      END IF
      IF ( FD.LT.0D0 .OR. FD.GT.1D0 ) THEN
         J = -4
         DELTAT = 0D0
         RETURN
      END IF
      QUERY = DJM + FD

C Preserve the official pre-1972 drift model.
      IF ( QUERY.LT.VALID_FROM ) THEN
         CALL apsis_SOFA_DAT_BUILTIN ( IY, IM, ID, FD, DELTAT, J )
         RETURN
      END IF

      DELTAT = RDAT(1)
      DO 1 I=NREC,1,-1
         IF ( QUERY.GE.RMJD(I) ) THEN
            DELTAT = RDAT(I)
            GO TO 2
         END IF
 1    CONTINUE
 2    CONTINUE
      IF ( QUERY.GE.VALID_UNTIL ) THEN
         J = 1
      ELSE
         J = 0
      END IF
      END

      BLOCK DATA apsis_DAT_PROVIDER_INITIALIZER
      IMPLICIT NONE
      INTEGER MAXREC, NREC
      PARAMETER ( MAXREC = 128 )
      LOGICAL CONFIGURED
      DOUBLE PRECISION RMJD(MAXREC), RDAT(MAXREC), VALID_FROM,
     :                 VALID_UNTIL
      CHARACTER*64 DATA_SHA256
      COMMON /APSIS_DAT_STATE/ CONFIGURED, NREC, RMJD, RDAT,
     :                         VALID_FROM, VALID_UNTIL, DATA_SHA256
      SAVE /APSIS_DAT_STATE/
      DATA CONFIGURED /.FALSE./, NREC /0/
      DATA VALID_FROM /0D0/, VALID_UNTIL /0D0/
      DATA DATA_SHA256 /' '/
      END
