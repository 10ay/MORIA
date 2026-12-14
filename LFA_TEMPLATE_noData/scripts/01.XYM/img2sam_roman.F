
c *****************************************************
c *****************************************************
c *****                                           *****
c *****                                           *****
c *****    img2sam_roman                          *****
c *****                                           *****
c *****                                           *****
c *****************************************************
c *****************************************************
c
c  This routine will take a list of images, and a list
c  of MAT files and will combine the images into a single
c  stacked image.  The input file will be called
c  "IN.img2sam_roman" and will have 3 or 4 columns, like:
c
c      001 ../DATA/r0105402002001002006_0001_wfi14_f146_cal.fits 0
c      002 ../DATA/r0105402002001002006_0002_wfi14_f146_cal.fits 0
c      003 ../DATA/r0105402002001002006_0003_wfi14_f146_cal.fits 0
c
c  The first column is the image number (image NNN goes with
c  the xym2mat file MAT.NNN), the second the Roman/WFI _cal.fits
c  image (real*4 SCI extension, plus a DQ extension; any size,
c  e.g. a full 4088x4088 detector or a cutout, but all of the
c  images have to be the same size),
c  and the third column is a correction to the sky. (It will
c  be subtracted from the exposure before stacking; it is in
c  the units of the image, DN/s, and is optional.)  The fourth
c  column (optional; NONE is the same as leaving it out) is the
c  STDGDC distortion file that was given to xym2mat with "s"
c  for that exposure.
c
c  The way it makes the stacked image is to go through the
c  destination image pixel by pixel.  It determines which
c  location in each of the NIMs images corresponds to that
c  location, then it lists the pixel values at those points.
c  It takes these NIMs "samples" for the destination-pixel
c  value and does some sigma clipping on them to remove
c  CRs and bad pixels.
c
c  Differences from the HST version (img2sam_wfc3uv.F):
c
c    * The distortion correction comes from the STDGDC file
c      in the fourth column.  The 6-param linear fit to each
c      MAT file goes from the master frame into the frame of
c      the positions that xym2mat used for that exposure; with
c      a STDGDC file that is the distortion-corrected frame, and
c      the inverse correction of the file then gives the raw
c      pixel.  The stack is in the frame of the xym2mat reference
c      (so a star at (x,y) in MATCHUP.XYM is at pixel (x,y) of
c      the stack).  With no STDGDC file the linear fit goes
c      straight into the raw pixel frame, as it did before there
c      was a distortion solution.  All of the exposures have to
c      use the same STDGDC file (one detector).
c
c    * The size of the input images is read from the SCI header
c      of the first one.  The output covers the footprints of
c      all of the exposures in the master frame.  It starts at
c      master-frame pixel (1,1) and is at least as big as an
c      input image, like before.  If a footprint reaches below
c      1 in x or y (a cutout with a STDGDC file can be shifted
c      by tens of pixels), the output starts there instead, and
c      the LTV1/LTV2 cards give the shift: DS9 "physical"
c      coordinates of the stack are then MATCHUP coordinates.
c
c    * The images are kept as real*4 in DN/s (not integer*2
c      counts), and the output image is real*4, with NaN where
c      no exposure contributes.
c
c    * Bad pixels are identified from the NaNs in the SCI
c      extension and the DO_NOT_USE bit of the DQ extension.
c
c    * Each exposure is put on the photometric scale of the
c      master frame using the mag differences in its MAT file
c      (same as before).
c
c    * With no STDGDC file:  if the output frame is not
c      oversampled and exposure 001 is (essentially) the master
c      frame, then the WCS of exposure 001 (TAN-SIP) is copied
c      into the output header.
c
c    * With a STDGDC file the distortion is gone from the stack,
c      so the output header gets a linear (TAN) WCS instead:
c      the best linear fit to the WCS of exposure 001, mapped
c      into the frame of the stack.  The rms of that fit is
c      printed out; it is how much the STDGDC file and the SIP
c      distortion of the image header disagree.
c
c    * The images can also be the _cal.asdf files themselves
c      (full 4088x4088 detectors; rst1pass on the .asdf, as in
c      01_asdf.commands), so no conversion to FITS is needed.
c      The SCI and DQ arrays are read with readasdf_r4 (Jay's
c      ASDF reader in rst1pass, 02.ASDF_TOOLS), and the bad
c      pixels are flagged exactly as for a _cal.fits.  An ASDF
c      file has no FITS WCS, so for the output WCS the TAN-SIP
c      header cards of exposure 001 are read from the text file
c      <name>.wcshdr in this directory (asdf_wcs_hdr.py writes
c      it from the gwcs of the .asdf; run_img2sam.src does that).
c      Without that file the output has no WCS.  FITS and ASDF
c      images can be mixed.
c
c  To compile (ASDF = the rst1pass source/02.ASDF_TOOLS directory):
c
c      gfortran -O2 img2sam_roman.F -o img2sam_roman \
c         $ASDF/asdf_uncompress_lz4_f90.f90 \
c         $ASDF/asdf_uncompress_lz4_c.c $ASDF/readasdf_r4.f
c
c  (run_img2sam.src does this)
c
c  based on img2sam by
c  Jay Anderson
c  jay@eeyore.rice.edu
c  Aug 17, 2004 ; updated for WFC3/UV Mar 4, 2011
c  adapted for Roman/WFI Oct 2026
c
c--------------------------------------------------------------



c------------------------------------
c byte order for the STDGDC fits reader
c
#define _LINUX_ .true.

c------------------------------------
c max number of images to be stacked
c
#define _NIMS_ 99

c------------------------------------
c oversampling of the output image; the size of the input
c images comes from their headers, and the size of the
c output image and its offset (XOFF0,YOFF0) are worked out
c from the footprints of the exposures in the master frame
c

#define _F_            1

c
c
c   XMETA = (_F_)*(XREF-XOFF0)    ! (XOFF0,YOFF0) is the
c   YMETA = (_F_)*(YREF-YOFF0)    !  REF frame coord of the
c                                 !  lower left image coord (0,0)
c                                 !  (not actually in the image)
c
c------------------------------------
c largest output image allowed (pixels on a side); a bigger
c footprint means a bad MAT file
c
#define _NOMAX_ 20000


c------------------------------------
c which pixels of the input images not to use:
c those with any of the _DQBAD_ bits set in the DQ
c extension (1 = DO_NOT_USE), those that are NaN, and
c those outside of the range _PIXLO_ to _PIXHI_ (DN/s).
c _PIXBAD_ is what such pixels get set to internally.
c
#define _DQBAD_  1
#define _PIXLO_  -100.0
#define _PIXHI_  1.0e5
#define _PIXBAD_ -9.0e9

c------------------------------------
c floor (DN/s) for the sigma used in the rejection when
c there are 10 or fewer samples; should be something like
c the noise in the background of a single exposure.
c
#define _SIGFLR_ 0.5

c------------------------------------
c max number of stars in each mat field
c
#define _NMATMX_ 199999

c------------------------------------
c max number of header cards kept for the WCS
c
#define _NCMAX_ 500

      program img2sam_roman
      use, intrinsic :: ieee_arithmetic
      implicit none

      real*4, allocatable :: pixnima(:,:,:)
      real*4, allocatable :: pixo(:,:)

      integer NIM, NIMs
      character*200 FILENAME(_NIMS_)
      character*200 FILEOUT
      character*300 LINE
      logical USED(_NIMS_)
      real*8 XOFF(_NIMS_), YOFF(_NIMS_)
      real*8 AG(_NIMS_), BG(_NIMS_), CG(_NIMS_), DG(_NIMS_)
      real*8 GA(_NIMS_), GB(_NIMS_), GC(_NIMS_), GD(_NIMS_)
      real*8 Xo(_NIMS_), Yo(_NIMS_), Wo(_NIMS_), Zo(_NIMS_)
      real*8 DELTA
      real*8 xc, yc
      real*8 xr, yr
      real*8 XCEN, YCEN
      integer i, j
      integer ir,jr
      real*8  plist(_NIMS_)
      character clist(99999)
      real*8 bar,sig
      integer NL,NLu
      integer n
      character*3 FIX
      real hmb, histmode_r4
      real*8 xref, yref
      real*4 rnan

      real*8 x1(_NMATMX_), y1(_NMATMX_), m1(_NMATMX_)
      real*8 x2(_NMATMX_), y2(_NMATMX_), m2(_NMATMX_)
      integer NMATs, NMATu
      integer NBAD
      real*8  DSKYu, DSKY(_NIMS_)
      real*8  dm(_NMATMX_)
      real    FRAT(_NIMS_)

      character*80 CARDS(_NCMAX_), CARDW(_NCMAX_)
      integer      NCARDS, NCARDW
      logical      DOWCS
      real*8       dcrpix1, dcrpix2

      character*200 GDCFILE(_NIMS_), GDCU
      logical       DOGDC
c MORIA: the reverse arrays of every different STDGDC file
c (one per detector), IGDC(NIM) = which one exposure NIM uses
      integer       NGDC, IGDC(_NIMS_), KG
      character*200 GDCLIST(_NIMS_)
      integer*4, allocatable :: xcg(:,:), ycg(:,:)
      integer       NXGC, NYGC, NXCG, NYCG, XGC0, YGC0
      integer       NXCGk(_NIMS_), NYCGk(_NIMS_)
      integer       XGC0k(_NIMS_), YGC0k(_NIMS_), NCGMAX

      integer NXI, NYI, NXO, NYO, NS, k, side
      real*8  XOFF0, YOFF0
      real*8  fxmin, fxmax, fymin, fymax

      rnan = ieee_value(rnan,ieee_quiet_nan)

      NXI = 0
      NYI = 0

c--------------------------------------------------
c
c read in the basic info:  image names
c and the transformations from the indiv frame (x2,y2)
c into the master frame (x1,y1)
c
      print*,'MAT INFO: '
      NIMs = 0
      do NIM = 1, _NIMS_
         USED(NIM) = .false.
         enddo
      open(10,file='IN.img2sam_roman',status='old',err=901)
  2   continue
      read(10,'(a300)',end=1) LINE
      if (LINE.eq.' ') goto 2
      if (LINE(1:1).eq.'#') goto 2
      call parse_inline(LINE,NIM,FILEOUT,DSKYu,GDCU)
      if (NIM.gt._NIMS_.or.NIM.lt.1) then
         print*,' THIS ROUTINE WAS COMPILED ONLY TO ALLOW FOR '
         print*,' _NIMS_ = ',_NIMS_,' IMAGES.  THERE IS AN IMAGE'
         print*,'  NIM   = ',NIM,' IN THIS IN.img2sam_roman FILE'
         stop
         endif
      DSKY(NIM) = DSKYu
      GDCFILE(NIM) = GDCU
      FRAT(NIM) = 1.00
      USED(NIM) = .true.
      if (NIM.gt.NIMs) NIMs = NIM
      FILENAME(NIM) = FILEOUT
c
c     the size of the input images, from the first one
c
      if (NXI.eq.0) then
         call fits_imsize(FILENAME(NIM),NXI,NYI)
         XCEN = NXI/2
         YCEN = NYI/2
         print*,'INPUT IMAGE SIZE: ',NXI,NYI
         endif
      write(FILEOUT,'(''MAT.'',i3.3)') NIM
      open(11,file=FILEOUT,status='old',err=902)
      NMATs = 0
  3   continue
      if (NMATs.ge._NMATMX_) then
         print*,'Increase _NMATMX_ ',(_NMATMX_)
         stop
         endif
      read(11,*,end=4) x1(NMATs+1),y1(NMATs+1),
     .                 x2(NMATs+1),y2(NMATs+1),
     .                 m1(NMATs+1),m2(NMATs+1)
      NMATs = NMATs + 1
      dm(NMATs) = m1(NMATs)-m2(NMATs)
      goto 3
  4   continue
      close(11)
      call glob_fit6nrDP(x1,y1,x2,y2,NMATs,
     .                   AG(NIM),BG(NIM),CG(NIM),DG(NIM),
     .                   Xo(NIM),Yo(NIM),Wo(NIM),Zo(NIM))
      DELTA = AG(NIM)*DG(NIM)-CG(NIM)*BG(NIM)
      GA(NIM) =  DG(NIM)/DELTA
      GB(NIM) = -BG(NIM)/DELTA
      GC(NIM) = -CG(NIM)/DELTA
      GD(NIM) =  AG(NIM)/DELTA
      XOFF(NIM) = GA(NIM)*(XCEN-Wo(NIM))
     .          + GB(NIM)*(YCEN-Zo(NIM))
     .          + Xo(NIM)-XCEN
      YOFF(NIM) = GC(NIM)*(XCEN-Wo(NIM))
     .          + GD(NIM)*(YCEN-Zo(NIM))
     .          + Yo(NIM)-YCEN
      call barsig(dm,NMATs,bar,sig,NMATu,clist)
      write(*,113) NIM,NMATs,AG(NIM),BG(NIM),CG(NIM),DG(NIM),
     .             XOFF(NIM),YOFF(NIM),bar,sig,
     .             trim(FILENAME(NIM))
 113  format(i3.3,4x,i6,4x,4f13.7,4x,2f14.2,4x,2f10.3,5x,a)

      FRAT(NIM) = 10**(-bar/2.5)

      goto 2
  1   continue
      close(10)


      print*,' '
      print*,' NIMs: ',NIMs
      print*,' '
      if (NIMs.lt.1) stop

c--------------------------------------------------
c
c the distortion solution: the reverse (corrected --> raw)
c arrays of the STDGDC files are read in here, once.  MORIA:
c each exposure has its own STDGDC file (4th column of
c IN.img2sam_roman), so that the exposures can be on different
c detectors; the arrays of each different file are kept.  It was
c one file for all of them.  Either all have a file or none.
c
      GDCU = ' '
      NGDC = 0
      do NIM = 1, NIMs
         IGDC(NIM) = 0
         if (USED(NIM)) then
            if (GDCU.eq.' ') GDCU = GDCFILE(NIM)
            if ((GDCFILE(NIM)(1:4).eq.'NONE').neqv.
     .          (GDCU(1:4).eq.'NONE')) then
               print*,'SOME EXPOSURES HAVE A STDGDC FILE, SOME NOT:'
               print*,'   ',trim(GDCU)
               print*,'   ',trim(GDCFILE(NIM))
               stop
               endif
            do KG = 1, NGDC
               if (GDCLIST(KG).eq.GDCFILE(NIM)) IGDC(NIM) = KG
               enddo
            if (IGDC(NIM).eq.0) then
               NGDC = NGDC + 1
               GDCLIST(NGDC) = GDCFILE(NIM)
               IGDC(NIM) = NGDC
               endif
            endif
         enddo
      DOGDC = GDCU(1:4).ne.'NONE'.and.GDCU(1:4).ne.'NULL'
      if (DOGDC) then
         NCGMAX = 0
         do KG = 1, NGDC
            print*,'STDGDC ',KG,': ',trim(GDCLIST(KG))
            call stdgc_dims(GDCLIST(KG),NXGC,NYGC,NXCGk(KG),NYCGk(KG),
     .                      XGC0k(KG),YGC0k(KG))
            NCGMAX = max(NCGMAX,NXCGk(KG)*NYCGk(KG))
            enddo
c        one column of length NCGMAX per file; stdgc_getrev and
c        stdgc_cor2raw see it as an NXCGk x NYCGk array
         allocate(xcg(NCGMAX,NGDC))
         allocate(ycg(NCGMAX,NGDC))
         do KG = 1, NGDC
            call stdgc_dims(GDCLIST(KG),NXGC,NYGC,NXCG,NYCG,XGC0,YGC0)
            call stdgc_getrev(GDCLIST(KG),NXGC,NYGC,NXCG,NYCG,
     .                        xcg(1,KG),ycg(1,KG))
            enddo
       else
         print*,'STDGDC: NONE (no distortion correction)'
       endif
      print*,' '

c--------------------------------------------------
c
c the size of the output image:  go around the edge of each
c exposure, take it into the master frame (raw --> corrected
c with the STDGDC file, then the MAT transformation), and
c cover all of it.  The output starts at master-frame pixel
c (1,1) unless something is below that, and it is never
c smaller than an input image (so a full-detector stack has
c the same size and frame as before)
c
      fxmin =  1d30
      fxmax = -1d30
      fymin =  1d30
      fymax = -1d30
      NS = max(NXI,NYI)
      if (NS.gt.400) NS = 400
      do NIM = 1, NIMs
         if (.not.USED(NIM)) goto 25
         do side = 1, 4
         do k = 0, NS
            if (side.le.2) then
               xr = 1 + k*(NXI-1.0d0)/NS
               yr = 1
               if (side.eq.2) yr = NYI
             else
               xr = 1
               if (side.eq.4) xr = NXI
               yr = 1 + k*(NYI-1.0d0)/NS
             endif
            xc = xr
            yc = yr
            if (DOGDC) then
               call xryr2xcyc_stdgc(xr,yr,xc,yc,GDCFILE(NIM))
               if (xc.lt.-9000) goto 24
               endif
            xref = XCEN + XOFF(NIM) + GA(NIM)*(xc-XCEN)
     .                              + GB(NIM)*(yc-YCEN)
            yref = YCEN + YOFF(NIM) + GC(NIM)*(xc-XCEN)
     .                              + GD(NIM)*(yc-YCEN)
            fxmin = min(fxmin,xref)
            fxmax = max(fxmax,xref)
            fymin = min(fymin,yref)
            fymax = max(fymax,yref)
 24         continue
            enddo
            enddo
 25      continue
         enddo
      if (fxmax.lt.fxmin) then
         print*,'NONE OF THE EXPOSURES MAPS INTO THE MASTER FRAME'
         stop
         endif
      XOFF0 = min(0d0,floor(fxmin)-1d0)
      YOFF0 = min(0d0,floor(fymin)-1d0)
      NXO = max((_F_)*NXI,ceiling((_F_)*(fxmax-XOFF0)))
      NYO = max((_F_)*NYI,ceiling((_F_)*(fymax-YOFF0)))
      write(*,'('' FOOTPRINT IN THE MASTER FRAME: x '',2f10.2,
     .          ''   y '',2f10.2)') fxmin,fxmax,fymin,fymax
      write(*,'('' OUTPUT IMAGE: '',i6,'' x'',i6,
     .          ''  offset (XOFF0,YOFF0) = '',2f8.1)')
     .          NXO,NYO,XOFF0,YOFF0
      if (NXO.gt.(_NOMAX_).or.NYO.gt.(_NOMAX_)) then
         print*,'THE OUTPUT IMAGE WOULD BE BIGGER THAN _NOMAX_ = ',
     .          (_NOMAX_),'; CHECK THE MAT FILES'
         stop
         endif
      print*,' '


c--------------------------------------------------
c
c read in the fits image associated with each image number;
c flag the bad pixels, subtract the sky correction and put
c the image on the photometric scale of the master frame
c
      allocate(pixnima(NXI,NYI,NIMs))
      NCARDW = 0

      do NIM = 1, NIMs
         if (.not.USED(NIM)) goto 20
         print*,'---> NIM: ',NIM,trim(FILENAME(NIM))
         call readfits_roman(FILENAME(NIM),pixnima(1,1,NIM),
     .                       NXI,NYI,NBAD,CARDS,NCARDS)
         if (NCARDW.eq.0) then    ! keep the header of the first one
            NCARDW = NCARDS
            do n = 1, NCARDS
               CARDW(n) = CARDS(n)
               enddo
            endif
         do j = 0001, NYI
         do i = 0001, NXI
            if (pixnima(i,j,NIM).gt.(_PIXBAD_)/2)
     .          pixnima(i,j,NIM) = (pixnima(i,j,NIM)-DSKY(NIM))
     .                              *FRAT(NIM)
            enddo
            enddo

         hmb = histmode_r4(0001,NXI,0001,NYI,pixnima(1,1,NIM),
     .                     NXI,NYI)
         write(*,116) NIM,hmb,NBAD,
     .         AG(NIM),BG(NIM),CG(NIM),DG(NIM),
     .         XOFF(NIM),YOFF(NIM),FRAT(NIM)
 116     format(i3.3,1x,f8.2,1x,i8,1x,4f11.7,1x,2f10.2,2x,f10.4)
 20      continue
         enddo


c----------------------------
c
c initiate the output image
c
      allocate(pixo(NXO,NYO))
      do j = 0001, NYO
      do i = 0001, NXO
         pixo(i,j) = rnan
         enddo
         enddo

c--------------------------------------------------------
c
c Below, go through the pixels of the output image one by
c one, find out which pixel in each exposure it maps to,
c and combine the samples
c
      do j = 0001,NYO
      do i = 0001,NXO
         xref = 1.*i/(_F_)+ XOFF0
         yref = 1.*j/(_F_)+ YOFF0
         NL = 0
         do NIM = 1, NIMs
            if (.not.USED(NIM)) goto 30
            xc = XCEN + AG(NIM)*(xref-XCEN-XOFF(NIM))
     .                + BG(NIM)*(yref-YCEN-YOFF(NIM))
            yc = YCEN + CG(NIM)*(xref-XCEN-XOFF(NIM))
     .                + DG(NIM)*(yref-YCEN-YOFF(NIM))
c
c           (xc,yc) is the location in the frame that the positions
c           used by xym2mat were in:  the distortion-corrected
c           frame if there is a STDGDC file (the inverse correction
c           then gives the raw pixel; it is (-1,-1) off of the
c           detector), and the raw pixel frame if there is not.
c
            xr = xc
            yr = yc
            if (DOGDC) then
               KG = IGDC(NIM)
               call stdgc_cor2raw(xc,yc,xr,yr,xcg(1,KG),ycg(1,KG),
     .                            NXCGk(KG),NYCGk(KG),
     .                            XGC0k(KG),YGC0k(KG))
               endif
            ir = int(xr+0.5)  ! pixel location in image # NIM
            jr = int(yr+0.5)  ! (I don't do any interpolation here)
            if (ir.ge.1.and.ir.le.NXI.and.
     .          jr.ge.1.and.jr.le.NYI) then
                if (pixnima(ir,jr,NIM).gt.(_PIXBAD_)/2) then
                   NL = NL + 1
                   plist(NL) = pixnima(ir,jr,NIM)
                   clist(NL) = ' '
                   endif
                endif
 30         continue
            enddo

         NLu = 0
         call dbubble(plist,NL)

         if (NL.le.10) then
             call barsig_sns(plist,NL,bar,sig,NLu)   ! if there are fewer than 10, then use
           else                                      !    specialized statistics...
             call barsig(plist,NL,bar,sig,NLu,clist) ! here's where I avg all the estimates together
           endif

         FIX = '   '
         if (NL.ne.NLu) FIX = '***'
         if (i.eq.NXO/2.and.j.eq.j/100*100)
     .   write( *,111) xref,yref,i,j,NLu,NL,bar,sig,
     .                 FIX,(plist(n),clist(n),n=1,NL)
 111     format(f8.2,1x,f8.2,1x,i5.5,1x,i5.5,1x,
     .          i2,1x,i2,1x,f9.2,1x,f8.2,1x,a3,5x,99(f9.2,a))
         if (NL.ge.1) pixo(i,j) = bar

         enddo
         enddo

c---------------------------------------------
c
c the output image can carry the WCS of exposure 001 if
c it is not oversampled and if exposure 001 is in the
c master frame to within an offset
c
      DOWCS = (_F_).eq.1.and.USED(1).and.NCARDW.gt.0
      if (DOGDC) DOWCS = .false.
      if (DOWCS) then
         if (abs(AG(1)-1).gt.5e-5.or.abs(BG(1)).gt.5e-5.or.
     .       abs(CG(1)).gt.5e-5.or.abs(DG(1)-1).gt.5e-5)
     .       DOWCS = .false.
         endif
      dcrpix1 = 0
      dcrpix2 = 0
      if (DOWCS) then
         dcrpix1 = XOFF(1) - XOFF0
         dcrpix2 = YOFF(1) - YOFF0
         print*,' '
         print*,'WCS of exposure 001 copied into the output, with'
         write(*,'(''   CRPIX shifted by '',2f9.3)') dcrpix1,dcrpix2
         endif
c
c with a distortion correction the stack gets a linear WCS,
c fit to the (TAN-SIP) WCS of exposure 001
c
      if (DOGDC.and.USED(1).and.NCARDW.gt.0) then
         call wcs_linear_gdc(CARDW,NCARDW,GDCFILE(1),
     .                       GA(1),GB(1),GC(1),GD(1),
     .                       XCEN,YCEN,XOFF(1),YOFF(1),
     .                       NXI,NYI,XOFF0,YOFF0,DOWCS)
         endif
      if (.not.DOWCS) then
         NCARDW = 0
         print*,' '
         print*,'NO WCS put in the output image.'
         endif

c---------------------------------------------
c
c output the final stacked image
c
      FILEOUT = 'outputq.fits'
      call writfits_r4_wcs(FILEOUT,pixo,NXO,NYO,
     .                     CARDW,NCARDW,dcrpix1,dcrpix2,NIMs,
     .                     XOFF0,YOFF0)
      print*,'  writfits_r4: ',trim(FILEOUT)


      stop

 901  continue
      print*,'CANNOT OPEN IN.img2sam_roman'
      stop
 902  continue
      print*,'CANNOT OPEN ',trim(FILEOUT)
      stop
      end


c--------------------------------------------
c
c pull the image number, the image name, the (optional)
c sky correction and the (optional) STDGDC file out of a line
c of the IN.img2sam_roman file.  (A list-directed read cannot
c be used, since the "/" in "../DATA/..." would end it.)  The
c names may be in quotes.
c
      subroutine parse_inline(LINE,NIM,FNAME,DSKY,GDCNAME)
      implicit none
      character*(*) LINE
      integer       NIM
      character*(*) FNAME
      real*8        DSKY
      character*(*) GDCNAME

      integer i, i1, i2, NTOK, LL

      NIM   = 0
      FNAME = ' '
      DSKY  = 0.
      GDCNAME = 'NONE'

      LL   = len_trim(LINE)
      NTOK = 0
      i    = 1
 1    continue
      if (i.gt.LL) return
      if (LINE(i:i).eq.' '.or.LINE(i:i).eq.char(9)) then
         i = i + 1
         goto 1
         endif
      i1 = i
 2    continue
      if (i.le.LL) then
         if (LINE(i:i).ne.' '.and.LINE(i:i).ne.char(9)) then
            i = i + 1
            goto 2
            endif
         endif
      i2 = i-1
      NTOK = NTOK + 1
      if (NTOK.eq.1) read(LINE(i1:i2),*,err=900) NIM
      if (NTOK.eq.2) then
         if (LINE(i1:i1).eq.'"'.or.LINE(i1:i1).eq.'''') i1 = i1+1
         if (LINE(i2:i2).eq.'"'.or.LINE(i2:i2).eq.'''') i2 = i2-1
         FNAME = LINE(i1:i2)
         endif
      if (NTOK.eq.3) read(LINE(i1:i2),*,err=900) DSKY
      if (NTOK.eq.4) then
         if (LINE(i1:i1).eq.'"'.or.LINE(i1:i1).eq.'''') i1 = i1+1
         if (LINE(i2:i2).eq.'"'.or.LINE(i2:i2).eq.'''') i2 = i2-1
         GDCNAME = LINE(i1:i2)
         return
         endif
      goto 1

 900  continue
      print*,'CANNOT MAKE SENSE OF THIS LINE OF IN.img2sam_roman: '
      print*,trim(LINE)
      stop
      end


c--------------------------------------------
c
c bubble sort a real*8 into ascending order
c
      subroutine dbubble(r1,NTOT)
      implicit none
      real*8 r1(1)
      integer NTOT
      integer n
      real*8 temp
      logical change
 777  continue
      change = .false.
      do n = 1, NTOT-1
         if (r1(n).gt.r1(n+1)) then
            temp = r1(n)
            r1(n) = r1(n+1)
            r1(n+1) = temp
            change = .true.
            endif
         enddo
      if (change) goto 777
      end

c-----------------------------------------
c
c this routine does a least squares solution (with no
c data rejection or weighting) for the 6-param linear
c fit for:
c
c
c    x2 = A*(x1-x1o) + B*(y1-y1o) + x2o
c    y2 = C*(x1-x1o) + D*(y1-y1o) + y2o
c
c it may look like there are 8 params, but two of the
c offsets are arbitrary and are just set to the centroid
c of the distribution.
c
 
      subroutine glob_fit6nrDP(x1,y1,x2,y2,NUSE,
     .                         A,B,C,D,x1o,y1o,x2o,y2o)
      implicit none
 
      real*8 x1(1), y1(1)
      real*8 x2(1), y2(1)
      integer NUSE
      real*8 A, B, C, D
      real*8 x1o, y1o, x2o, y2o
 
      real*8 sxx, sx, swx, szx
      real*8 syy, sy, swy, szy
      real*8 sw,  sz, sxy
      real*8 dlta
      real*8 dsxx, dsyy, dsxy
      real*8 dswx, dswy, dszx, dszy
 
      integer n
 
      if (NUSE.lt.3) goto 999
 
      x1o = 0
      y1o = 0
      x2o = 0
      y2o = 0
      do n = 1, NUSE
         x1o = x1o + x1(n)
         y1o = y1o + y1(n)
         x2o = x2o + x2(n)
         y2o = y2o + y2(n)
         enddo
 
      x1o = x1o/NUSE
      y1o = y1o/NUSE
      x2o = x2o/NUSE
      y2o = y2o/NUSE
 
      sxx = 0.0
      sx  = 0.0
      syy = 0.0
      sy  = 0.0
      swx = 0.0
      swy = 0.0
      szx = 0.0
      szy = 0.0
      sw  = 0.0
      sz  = 0.0
      sxy = 0.0
      do n = 1, NUSE
         sxy = sxy + (x1(n)-x1o)*(y1(n)-y1o)
         sxx = sxx + (x1(n)-x1o)*(x1(n)-x1o)
         sx  = sx  + (x1(n)-x1o)
         syy = syy + (y1(n)-y1o)*(y1(n)-y1o)
         sy  = sy  + (y1(n)-y1o)
         swx = swx + (x2(n)-x2o)*(x1(n)-x1o)
         swy = swy + (x2(n)-x2o)*(y1(n)-y1o)
         sw  = sw  + (x2(n)-x2o)
         szx = szx + (y2(n)-y2o)*(x1(n)-x1o)
         szy = szy + (y2(n)-y2o)*(y1(n)-y1o)
         sz  = sz  + (y2(n)-y2o)
         enddo
 
 
      dsxx = sx*sx - NUSE*sxx
      dsyy = sy*sy - NUSE*syy
      dsxy = sx*sy - NUSE*sxy
 
      dlta = dsxx*dsyy - dsxy*dsxy
 
      if (dlta.eq.0) goto 999
 
      dswx = sw*sx - NUSE*swx
      dswy = sw*sy - NUSE*swy
      dszx = sz*sx - NUSE*szx
      dszy = sz*sy - NUSE*szy
 
      A =   (dswx*dsyy-dswy*dsxy)/dlta
      B =   (dswy*dsxx-dswx*dsxy)/dlta
      C =   (dszx*dsyy-dszy*dsxy)/dlta
      D =   (dszy*dsxx-dszx*dsxy)/dlta
 
c      print*,'x1o: ',x1o,y1o
c      print*,'x2o: ',x2o,y2o
 
      return
 
 999  continue
      A  = 1
      B  = 0
      C  = 0
      D  = 1
      x1o = 0
      y1o = 0
      x2o = 0
      y2o = 0
      return
      end

c---------------------------------------------------
c
c this is the routine that takes in several estimates
c of the pixel value and computes *some* kind of
c sigma clipped average for them.
c
      subroutine barsig(xlist,NTOT,bar,sig,NUSE,clist)
      implicit none
 
      integer NTOT
      real*8 xlist(NTOT)
      real*8 bar
      real*8 sig
      integer NUSE
      character clist(NTOT)
 
      integer n
      real*8    bsum, ssum
      integer nsum
      integer NIT
 
 
      bar = 0.e0
      sig = 9e9
      do NIT = 01, 12
         bsum = 0.
         ssum = 0.
         nsum = 0.
         do n = 1, NTOT
            clist(n) = '*'
            if (abs(xlist(n)-bar).le.2.25*sig) then
               bsum = bsum + xlist(n)
               ssum = ssum + abs(xlist(n)-bar)
               nsum = nsum + 1
               clist(n) = ' '
               endif
            enddo
         if (nsum.gt.0) bar = bsum/ nsum
         if (nsum.gt.1) sig = ssum/(nsum-1)
         enddo
      NUSE = nsum
      if (nsum.le.1) sig = 0.999
 
      return
      end

c---------------------------------------------------
c
c find the most common value within a region of an
c image; this just finds the value below which 10%
c of the pixels land.
c
      real function histmode_r4(i1,i2,j1,j2,pixarr,NX,NY)
      implicit none
 
      integer   i1,i2,j1,j2
      integer   NX,NY
      real      pixarr(NX,NY)
 
      integer i, j, h
      integer mhi, mlo
      real hist_summ
 
      integer htot
      integer hist(500)
      integer hcum(500)
 
      real    tmin
      integer hmin, hh
      integer dmin
      integer dcum
      integer cmin
 
      integer ntot
      real    ptot
 
      do h = 1,500
         hist(h) = 0
         hcum(h) = 0
         enddo
 
      htot = 0
      do i = i1,i2
      do j = j1,j2
         if (i.lt.0001) goto 2
         if (j.lt.0001) goto 2
         if (i.gt.NX) goto 2
         if (j.gt.NY) goto 2
         if (pixarr(i,j).ge.10000) goto 2
         if (pixarr(i,j).le.-0900) goto 2
         h = pixarr(i,j)+100
         if (h.lt.  1) goto 2
         if (h.gt.500) goto 2
         hist(h) = hist(h) + 1
         htot = htot + 1
 2       continue
         enddo
         enddo
 
 
      histmode_r4 = 0
 
      hcum(1) = hist(1)
      do h = 2, 500
         hcum(h) = hcum(h-1) + hist(h)
         if (hcum(h).lt.0.1*htot) histmode_r4 = h-100
         enddo
 
 
      hmin = 1
      dmin = 499
      do h = 1, 350
         do hh = h+1,500
            dcum = hcum(hh)-hcum(h)
            if (dcum.gt.htot*0.33) goto 3
            enddo
  3      continue
         if (hh-h.lt.dmin.or.
     .       hh-h.eq.dmin.and.
     .       (dcum.gt.cmin)) then
            dmin = hh-h
            hmin = h
            cmin = dcum
c            print*,'---> h: ',h,dmin,cmin
            endif
         enddo
 
      ptot = 0.
      ntot = 0
      do h = hmin-1-dmin/3,hmin+dmin+dmin/3+1
         ptot = ptot + hist(h)*(h-100)
         ntot = ntot + hist(h)
c         write(*,'(i4,1x,i8)') h-100,hist(h)
         enddo
      histmode_r4 = ptot/ntot
 
      return
 
      end

c-----------------------------------------------------
c
c barsig for small number statistics... N<=6
c
c
      subroutine barsig_sns(xlist,NTOTT,bar,sig,NUSE)
      implicit none
 
      integer NTOTT
      real*8  xlist(10)
      real*8  bar
      real*8  sig
      integer NUSE
 
      integer NTOT
      integer n
      real bar1, sig1
      real bar2, sig2
      real bar3, sig3
      real*8 slist(10)
 
      NTOT = NTOTT
 
      if (NTOT.gt.10) then
         print*,'barsig_sns called with NTOT>6: ',NTOT
         stop
         endif
 
      if (NTOT.eq.0) then
         bar = 0.
         sig = 0.
         NUSE = 0
         return
         endif
 
      do n = 1, NTOT
         slist(n) = xlist(n)
         enddo
 
      NTOT = NTOTT
 777  continue
      call dbubble(slist,NTOT)
 
      if (NTOT.eq.10) then
         bar1 = (slist(1)+slist(2)+slist(3)+slist(4)
     .          +slist(5)+slist(6)+slist(7)+slist(8))/8
         sig1 = (slist(7)-slist(2))/2.5
         bar2 = (slist(2)+slist(3)+slist(4)+slist(5)
     .          +slist(6)+slist(7)+slist(8)+slist(9))/8
         sig2 = (slist(8)-slist(3))/2.5
         bar = bar1
         sig = sig1
         if (sig2.lt.sig1) then
            bar = bar2
            sig = sig2
            endif
         if (sig.lt.(_SIGFLR_)) sig = (_SIGFLR_)
         if (sig.lt.0.10*abs(bar)) sig = 0.10*abs(bar)
         if (slist(10).gt.bar+3*sig) then
            NTOT = 9
            goto 777
            endif
         if (slist(01).lt.bar-3*sig) then
            NTOT = 9
            slist(1) = slist(2)
            slist(2) = slist(3)
            slist(3) = slist(4)
            slist(4) = slist(5)
            slist(5) = slist(6)
            slist(6) = slist(7)
            slist(7) = slist(8)
            slist(8) = slist(9)
            slist(9) = slist(10)
            goto 777
            endif
         bar = (slist(1)+slist(2)+slist(3)+slist(4)
     .         +slist(5)+slist(6)+slist(7)+slist(8)
     .         +slist(9)+slist(10))/10
         sig = (abs(slist(01)-bar)
     .         +abs(slist(02)-bar)
     .         +abs(slist(03)-bar)
     .         +abs(slist(04)-bar)
     .         +abs(slist(05)-bar)
     .         +abs(slist(06)-bar)
     .         +abs(slist(07)-bar)
     .         +abs(slist(08)-bar)
     .         +abs(slist(09)-bar)
     .         +abs(slist(10)-bar))/9
         NUSE = 10
         goto 666
         endif
 
      if (NTOT.eq.9) then
         bar1 = (slist(1)+slist(2)+slist(3)+slist(4)
     .          +slist(5)+slist(6)+slist(7))/7
         sig1 = (slist(7)-slist(2))/3.0
         bar2 = (slist(2)+slist(3)+slist(4)+slist(5)
     .          +slist(6)+slist(7)+slist(8))/7
         sig2 = (slist(8)-slist(3))/3.0
         bar = bar1
         sig = sig1
         if (sig2.lt.sig1) then
            bar = bar2
            sig = sig2
            endif
         if (sig.lt.(_SIGFLR_)) sig = (_SIGFLR_)
         if (sig.lt.0.10*abs(bar)) sig = 0.10*abs(bar)
         if (slist(9).gt.bar+3*sig) then
            NTOT = 8
            goto 777
            endif
         if (slist(1).lt.bar-3*sig) then
            NTOT = 8
            slist(1) = slist(2)
            slist(2) = slist(3)
            slist(3) = slist(4)
            slist(4) = slist(5)
            slist(5) = slist(6)
            slist(6) = slist(7)
            slist(7) = slist(8)
            slist(8) = slist(9)
            goto 777
            endif
         bar = (slist(1)+slist(2)+slist(3)+slist(4)
     .         +slist(5)+slist(6)+slist(7)+slist(8)+slist(9))/9
         sig = (abs(slist(1)-bar)
     .         +abs(slist(2)-bar)
     .         +abs(slist(3)-bar)
     .         +abs(slist(4)-bar)
     .         +abs(slist(5)-bar)
     .         +abs(slist(6)-bar)
     .         +abs(slist(7)-bar)
     .         +abs(slist(8)-bar)
     .         +abs(slist(9)-bar))/8
         NUSE = 9
         goto 666
         endif
 
      if (NTOT.eq.8) then
         bar1 = (slist(1)+slist(2)+slist(3)+slist(4)+slist(5))/4
         sig1 = (slist(6)-slist(2))/3.0
         bar2 = (slist(2)+slist(3)+slist(4)+slist(5)+slist(6))/4
         sig2 = (slist(7)-slist(3))/3.0
         bar = bar1
         sig = sig1
         if (sig2.lt.sig1) then
            bar = bar2
            sig = sig2
            endif
         if (sig.lt.(_SIGFLR_)) sig = (_SIGFLR_)
         if (sig.lt.0.10*abs(bar)) sig = 0.10*abs(bar)
         if (slist(8).gt.bar+3*sig) then
            NTOT = 7
            goto 777
            endif
         if (slist(1).lt.bar-3*sig) then
            NTOT = 7
            slist(1) = slist(2)
            slist(2) = slist(3)
            slist(3) = slist(4)
            slist(4) = slist(5)
            slist(5) = slist(6)
            slist(6) = slist(7)
            slist(7) = slist(8)
            goto 777
            endif
         bar = (slist(1)+slist(2)+slist(3)+slist(4)
     .         +slist(5)+slist(6)+slist(7)+slist(8))/8
         sig = (abs(slist(1)-bar)
     .         +abs(slist(2)-bar)
     .         +abs(slist(3)-bar)
     .         +abs(slist(4)-bar)
     .         +abs(slist(5)-bar)
     .         +abs(slist(6)-bar)
     .         +abs(slist(7)-bar)
     .         +abs(slist(8)-bar))/7
         NUSE = 8
         goto 666
         endif
 
      if (NTOT.eq.7) then
         bar1 = (slist(1)+slist(2)+slist(3)+slist(4))/4
         sig1 = (slist(5)-slist(1))/3.0
         bar2 = (slist(2)+slist(3)+slist(4)+slist(5))/4
         sig2 = (slist(6)-slist(2))/3.0
         bar = bar1
         sig = sig1
         if (sig2.lt.sig1) then
            bar = bar2
            sig = sig2
            endif
         if (sig.lt.(_SIGFLR_)) sig = (_SIGFLR_)
         if (sig.lt.0.10*abs(bar)) sig = 0.10*abs(bar)
         if (slist(7).gt.bar+3*sig) then
            NTOT = 6
            goto 777
            endif
         if (slist(1).lt.bar-3*sig) then
            NTOT = 6
            slist(1) = slist(2)
            slist(2) = slist(3)
            slist(3) = slist(4)
            slist(4) = slist(5)
            slist(5) = slist(6)
            slist(6) = slist(7)
            goto 777
            endif
         bar = (slist(1)+slist(2)+slist(3)+
     .          slist(4)+slist(5)+slist(6)+slist(7))/7
         sig = (abs(slist(1)-bar)
     .         +abs(slist(2)-bar)
     .         +abs(slist(3)-bar)
     .         +abs(slist(4)-bar)
     .         +abs(slist(5)-bar)
     .         +abs(slist(6)-bar)
     .         +abs(slist(7)-bar))/6
         NUSE = 7
         goto 666
         endif
 
      if (NTOT.eq.6) then
         bar1 = (slist(1)+slist(2)+slist(3)+slist(4))/4
         sig1 = (slist(4)-slist(1))/2.5
         bar2 = (slist(2)+slist(3)+slist(4)+slist(5))/4
         sig2 = (slist(5)-slist(2))/2.5
         bar = bar1
         sig = sig1
         if (sig2.lt.sig1) then
            bar = bar2
            sig = sig2
            endif
         if (sig.lt.(_SIGFLR_)) sig = (_SIGFLR_)
         if (sig.lt.0.10*abs(bar)) sig = 0.10*abs(bar)
         if (slist(6).gt.bar+3*sig) then
            NTOT = 5
            goto 777
            endif
         if (slist(1).lt.bar-3*sig) then
            NTOT = 5
            slist(1) = slist(2)
            slist(2) = slist(3)
            slist(3) = slist(4)
            slist(4) = slist(5)
            slist(5) = slist(6)
            goto 777
            endif
         bar = (slist(1)+slist(2)+slist(3)+
     .          slist(4)+slist(5)+slist(6))/6
         sig = (abs(slist(1)-bar)
     .         +abs(slist(2)-bar)
     .         +abs(slist(3)-bar)
     .         +abs(slist(4)-bar)
     .         +abs(slist(5)-bar)
     .         +abs(slist(6)-bar))/5
         NUSE = 6
         goto 666
         endif
 
      if (NTOT.eq.5) then
         if (slist(3).gt.35000.and.
     .       slist(2).lt.01000.and.
     .       slist(1).lt.01000) then
               NTOT = 2
               goto 777
               endif
         bar1 = (slist(1)+slist(2)+slist(3)+slist(4))/4
         sig1 = (slist(4)-slist(1))/2
         bar2 = (slist(2)+slist(3)+slist(4)+slist(5))/4
         sig2 = (slist(5)-slist(2))/2
         bar3 = (slist(1)+slist(2)+slist(3))/3
         sig3 = (slist(3)-slist(1))*1.5
         bar = bar1
         sig = sig1
         if (sig2.lt.sig1) then
            bar = bar2
            sig = sig2
            endif
         if (sig3.lt.sig1) then
            bar = bar3
            sig = sig3
            endif
         if (sig.lt.(_SIGFLR_)) sig = (_SIGFLR_)
         if (sig.lt.0.10*abs(bar)) sig = 0.10*abs(bar)
         if (slist(5).gt.bar+3*sig) then
            NTOT = 4
            goto 777
            endif
         if (slist(1).lt.bar-3*sig) then
            NTOT = 4
            slist(1) = slist(2)
            slist(2) = slist(3)
            slist(3) = slist(4)
            slist(4) = slist(5)
            goto 777
            endif
         bar = (slist(1)+slist(2)+slist(3)+
     .          slist(4)+slist(5))/5
         sig = (abs(slist(1)-bar)
     .         +abs(slist(2)-bar)
     .         +abs(slist(3)-bar)
     .         +abs(slist(4)-bar)
     .         +abs(slist(5)-bar))/4
         NUSE = 5
         goto 666
         endif
      if (NTOT.eq.4) then
         if (slist(3).gt.35000.and.
     .       slist(2).lt.01000.and.
     .       slist(1).lt.01000) then
               NTOT = 2
               goto 777
               endif
         bar1 = (slist(1)+slist(2)+slist(3))/3
         sig1 = (slist(3)-slist(1))
         bar2 = (slist(2)+slist(3)+slist(4))/3
         sig2 = (slist(4)-slist(2))
         bar3 = (slist(1)+slist(2))/2
         sig3 = (slist(2)-slist(1))*3
         bar = bar1
         sig = sig1
         if (sig2.lt.sig1) then
            bar = bar2
            sig = sig2
            endif
         if (sig3.lt.sig1) then
            bar = bar3
            sig = sig3
            endif
         if (sig.lt.(_SIGFLR_)) sig = (_SIGFLR_)
         if (sig.lt.0.10*abs(bar)) sig = 0.10*abs(bar)
         if (slist(4).gt.bar+3*sig) then
            NTOT = 3
            goto 777
            endif
         if (slist(1).lt.bar-3*sig) then
            NTOT = 3
            slist(1) = slist(2)
            slist(2) = slist(3)
            slist(3) = slist(4)
            goto 777
            endif
         bar = (slist(1)+slist(2)+slist(3)+slist(4))/4
         sig = (abs(slist(1)-bar)
     .         +abs(slist(2)-bar)
     .         +abs(slist(3)-bar)
     .         +abs(slist(4)-bar))/3
         NUSE = 4
         goto 666
         endif
      if (NTOT.eq.3) then
         bar1 = (slist(1)+slist(2))/2
         sig1 = (slist(2)-slist(1))
         bar2 = (slist(2)+slist(3))/2
         sig2 = (slist(3)-slist(2))
         bar = bar1
         sig = sig1
         if (sig2.lt.sig1) then
            bar = bar2
            sig = sig2
            endif
         if (sig.lt.(_SIGFLR_)) sig = (_SIGFLR_)
         if (sig.lt.0.10*abs(bar)) sig = 0.10*abs(bar)
         if (slist(3).gt.bar+3*sig) then
            NTOT = 2
            goto 777
            endif
         if (slist(1).lt.bar-3*sig) then
            NTOT = 2
            slist(1) = slist(2)
            slist(2) = slist(3)
            goto 777
            endif
         bar = (slist(1)+slist(2)+slist(3))/3
         sig = (abs(slist(1)-bar)
     .         +abs(slist(2)-bar)
     .         +abs(slist(3)-bar))/2
         NUSE = 3
         goto 666
         endif
      if (NTOT.eq.2) then
         bar = slist(1)
         sig = (_SIGFLR_)
         if (sig.lt.(_SIGFLR_)) sig = (_SIGFLR_)
         if (sig.lt.0.10*abs(bar)) sig = 0.10*abs(bar)
         if (slist(2).gt.bar+5*sig) then
            NUSE = 1
            bar = slist(1)
            sig = 999.9
            goto 666
            endif
         if (abs(slist(2)).lt.20.and.slist(1).lt.-50) then
            NUSE = 1
            bar = slist(2)
            sig = 999.9
            goto 666
            endif
         bar = (slist(1)+slist(2))/2
         sig = (slist(2)-slist(1))/2
         NUSE = 2
         goto 666
         endif
      if (NTOT.eq.1) then
         bar = slist(1)
         sig = 999.9
         NUSE = 1
         goto 666
         endif
 
      print*,' '
      print*,'---> STOP...'
      print*,' '
      print*,'---> SHOULD NOT BE HERE.'
      print*,' '
 
 666  continue
      return
 
      end


c*********************************************
c****
c**** FITS routines for the Roman/WFI _cal.fits images
c****
c*********************************************

c--------------------------------------------
c
c this finds the extension named EXTN in the multi-extension
c fits file that is open (access='stream') on unit LU.  It
c returns the byte position of the start of the data (IPOS,
c which is 0 if there is no such extension), BITPIX and the
c image dimensions, and the header cards of the extension.
c
      subroutine fits_findext(LU,EXTN,IPOS,BITPIX,NX,NY,
     .                        CARDS,NCARDS)
      implicit none
      integer       LU
      character*8   EXTN
      integer*8     IPOS
      integer       BITPIX, NX, NY
      character*80  CARDS(_NCMAX_)
      integer       NCARDS

      character*2880 buffc
      character*80   card
      character*8    field, ename
      integer*8      ip, nbyte
      integer        naxes, pcount, gcount
      integer        ios, k, q

      IPOS = 0
      ip   = 1

 100  continue
      BITPIX = 8
      naxes  = 0
      NX     = 0
      NY     = 0
      pcount = 0
      gcount = 1
      ename  = ' '
      NCARDS = 0

 110  continue
      read(LU,pos=ip,iostat=ios) buffc
      if (ios.ne.0) return           ! ran off the end of the file
      ip = ip + 2880
      do k = 0, 35, 1
         card  = buffc(k*80+1:k*80+80)
         field = card(1:8)
         if (field.eq.'BITPIX  ') read(card(11:30),*) BITPIX
         if (field.eq.'NAXIS   ') read(card(11:30),*) naxes
         if (field.eq.'NAXIS1  ') read(card(11:30),*) NX
         if (field.eq.'NAXIS2  ') read(card(11:30),*) NY
         if (field.eq.'PCOUNT  ') read(card(11:30),*) pcount
         if (field.eq.'GCOUNT  ') read(card(11:30),*) gcount
         if (field.eq.'EXTNAME ') then
            ename = card(12:19)
            do q = 1, 8
               if (ename(q:q).eq.'''') ename(q:8) = ' '
               enddo
            endif
         if (field.eq.'END     ') goto 120
         if (NCARDS.lt._NCMAX_) then
            NCARDS = NCARDS + 1
            CARDS(NCARDS) = card
            endif
         enddo
      goto 110

 120  continue
      nbyte = 0
      if (naxes.ge.1) then
         nbyte = abs(BITPIX)/8
         nbyte = nbyte*NX
         if (naxes.ge.2) nbyte = nbyte*NY
         endif
      nbyte = (nbyte+pcount)*gcount

      if (ename.eq.EXTN) then
         IPOS = ip
         return
         endif

      ip = ip + ((nbyte+2879)/2880)*2880
      goto 100

      end


c--------------------------------------------
c
c the size of the SCI extension of an image
c
      subroutine fits_imsize(FILE,NX,NY)
      implicit none
      character*(*) FILE
      integer       NX, NY

      character*80  CARDS(_NCMAX_)
      integer       NCARDS
      character*8   EXTN
      integer*8     ipos
      integer       bitpix
      logical       ex

      if (index(FILE,'.asdf').gt.0) then
         inquire(file=FILE,exist=ex)
         if (.not.ex) goto 900
         NX = 4088      ! readasdf_r4 reads full WFI detectors only
         NY = 4088
         return
         endif

      open(12,file=FILE,status='old',err=900,
     .     form='UNFORMATTED',access='STREAM',
     .     convert='BIG_ENDIAN')
      EXTN = 'SCI'
      call fits_findext(12,EXTN,ipos,bitpix,NX,NY,CARDS,NCARDS)
      close(12)
      if (ipos.eq.0.or.NX.lt.1.or.NY.lt.1) then
         print*,'fits_imsize: no SCI image in'
         print*,'   FILE: ',trim(FILE)
         stop
         endif
      return

 900  continue
      print*,'fits_imsize: CANNOT OPEN ',trim(FILE)
      stop
      end


c--------------------------------------------
c
c this reads in the real*4 SCI extension of a Roman/WFI
c _cal.fits image, and sets to _PIXBAD_ all the pixels
c that should not be used:  the NaNs, those outside of
c the range _PIXLO_ to _PIXHI_, and those that have any of
c the _DQBAD_ bits set in the DQ extension.  It also returns
c the header cards of the SCI extension (for the WCS).
c
      subroutine readfits_roman(FILE,pix,NX,NY,NBAD,CARDS,NCARDS)
      use, intrinsic :: ieee_arithmetic
      implicit none

      character*(*) FILE
      integer       NX, NY
      real*4        pix(NX,NY)
      integer       NBAD
      character*80  CARDS(_NCMAX_)
      integer       NCARDS

      integer*4, allocatable :: idq(:,:)
      character*80  CARDQ(_NCMAX_)
      integer       NCARDQ
      character*8   EXTN
      integer*8     ipos
      integer       bitpix, NXU, NYU
      integer       i, j, ios

      if (index(FILE,'.asdf').gt.0) then
         call readasdf_roman(FILE,pix,NX,NY,NBAD,CARDS,NCARDS)
         return
         endif

      open(12,file=FILE,status='old',err=900,
     .     form='UNFORMATTED',access='STREAM',
     .     convert='BIG_ENDIAN')

      EXTN = 'SCI'
      call fits_findext(12,EXTN,ipos,bitpix,NXU,NYU,CARDS,NCARDS)
      if (ipos.eq.0) then
         print*,'readfits_roman: no SCI extension in'
         print*,'   FILE: ',trim(FILE)
         stop
         endif
      if (bitpix.ne.-32.or.NXU.ne.NX.or.NYU.ne.NY) then
         print*,'readfits_roman: '
         print*,'   expected a real*4 SCI image of ',NX,NY
         print*,'   but found BITPIX = ',bitpix
         print*,'             NAXIS1 = ',NXU
         print*,'             NAXIS2 = ',NYU
         print*,'   FILE: ',trim(FILE)
         stop
         endif
      read(12,pos=ipos,iostat=ios) pix
      if (ios.ne.0) goto 910

      NBAD = 0
      do j = 1, NY
      do i = 1, NX
         if (ieee_is_nan(pix(i,j))) then
            pix(i,j) = (_PIXBAD_)
          else
            if (pix(i,j).lt.(_PIXLO_)) pix(i,j) = (_PIXBAD_)
            if (pix(i,j).gt.(_PIXHI_)) pix(i,j) = (_PIXBAD_)
          endif
         enddo
         enddo

c
c     the DQ image is unsigned (BZERO = 2**31), but that only
c     changes the top bit, so the flag bits can be tested as is
c
      EXTN = 'DQ'
      call fits_findext(12,EXTN,ipos,bitpix,NXU,NYU,CARDQ,NCARDQ)
      if (ipos.eq.0.or.bitpix.ne.32.or.
     .    NXU.ne.NX.or.NYU.ne.NY) then
         print*,'readfits_roman: no usable DQ extension; only '
         print*,'   the pixel values are used to flag bad pixels'
         print*,'   FILE: ',trim(FILE)
       else
         allocate(idq(NX,NY))
         read(12,pos=ipos,iostat=ios) idq
         if (ios.ne.0) goto 910
         do j = 1, NY
         do i = 1, NX
            if (iand(idq(i,j),_DQBAD_).ne.0) pix(i,j) = (_PIXBAD_)
            enddo
            enddo
         deallocate(idq)
       endif

      do j = 1, NY
      do i = 1, NX
         if (pix(i,j).lt.(_PIXBAD_)/2) NBAD = NBAD + 1
         enddo
         enddo

      close(12)
      return

 900  continue
      print*,'READFITS_ROMAN ERROR: cannot open'
      print*,'   FILE: ',trim(FILE)
      stop
 910  continue
      print*,'READFITS_ROMAN ERROR: cannot read the pixels of'
      print*,'   FILE: ',trim(FILE)
      stop

      end


c--------------------------------------------
c
c the same as readfits_roman, for a Roman/WFI _cal.asdf:
c the SCI (data) and DQ arrays come from readasdf_r4, and the
c same pixels are set to _PIXBAD_ (NaN, outside of _PIXLO_ to
c _PIXHI_, any of the _DQBAD_ bits set in the DQ).  The header
c cards (for the WCS) are those of the text file <name>.wcshdr
c in the current directory (80-character FITS cards, one per
c line, from asdf_wcs_hdr.py); NCARDS = 0 if there is none.
c
      subroutine readasdf_roman(FILE,pix,NX,NY,NBAD,CARDS,NCARDS)
      use, intrinsic :: ieee_arithmetic
      implicit none

      character*(*) FILE
      integer       NX, NY
      real*4        pix(NX,NY)
      integer       NBAD
      character*80  CARDS(_NCMAX_)
      integer       NCARDS

      integer*4, allocatable :: idq(:,:)
      character(len=200) FILEI
      character(len=80)  ahdr(108)
      character*200 HDRFILE
      character*80  CARD
      integer       i, j, ia, ib
      logical       ex

      if (NX.ne.4088.or.NY.ne.4088) then
         print*,'readasdf_roman: an ASDF image is 4088x4088, but'
         print*,'   the images were expected to be ',NX,NY
         print*,'   FILE: ',trim(FILE)
         stop
         endif
      if (len_trim(FILE).gt.185) then
         print*,'readasdf_roman: the path is too long for readasdf_r4'
         print*,'   FILE: ',trim(FILE)
         stop
         endif
      inquire(file=FILE,exist=ex)
      if (.not.ex) then
         print*,'READASDF_ROMAN ERROR: cannot open'
         print*,'   FILE: ',trim(FILE)
         stop
         endif

      FILEI = FILE
      allocate(idq(NX,NY))
      call readasdf_r4(FILEI,pix,idq,ahdr)

      NBAD = 0
      do j = 1, NY
      do i = 1, NX
         if (ieee_is_nan(pix(i,j))) then
            pix(i,j) = (_PIXBAD_)
          else
            if (pix(i,j).lt.(_PIXLO_)) pix(i,j) = (_PIXBAD_)
            if (pix(i,j).gt.(_PIXHI_)) pix(i,j) = (_PIXBAD_)
          endif
         if (iand(idq(i,j),_DQBAD_).ne.0) pix(i,j) = (_PIXBAD_)
         if (pix(i,j).lt.(_PIXBAD_)/2) NBAD = NBAD + 1
         enddo
         enddo
      deallocate(idq)

c
c     the WCS cards, from <name>.wcshdr (name = the file name
c     without the directory and the .asdf)
c
      ia = index(FILE,'/',back=.true.) + 1
      ib = index(FILE,'.asdf',back=.true.) - 1
      HDRFILE = FILE(ia:ib)//'.wcshdr'
      NCARDS = 0
      open(13,file=HDRFILE,status='old',err=50)
  40  continue
      read(13,'(a80)',end=45) CARD
      if (CARD(1:8).eq.'END     ') goto 45
      if (CARD.eq.' ') goto 40
      if (NCARDS.ge._NCMAX_) goto 45
      NCARDS = NCARDS + 1
      CARDS(NCARDS) = CARD
      goto 40
  45  continue
      close(13)
      print*,'   WCS cards: ',NCARDS,' from ',trim(HDRFILE)
  50  continue
      return
      end


c--------------------------------------------
c
c this writes out a simple real*4 fits image.  If NCARDS>0,
c then the cards in CARDS (the header of an image extension)
c are copied into the header, except for the ones that
c describe the structure of the extension; (DCRPIX1,DCRPIX2)
c gets added to the reference pixel of the WCS.
c
      subroutine writfits_r4_wcs(FILE,pix,PXDIMX,PXDIMY,
     .                           CARDS,NCARDS,DCRPIX1,DCRPIX2,NIMs,
     .                           XOFF0,YOFF0)
      implicit none

      character*(*) FILE
      integer       PXDIMX,PXDIMY
      real*4        pix(PXDIMX,PXDIMY)
      character*80  CARDS(_NCMAX_)
      integer       NCARDS
      real*8        DCRPIX1, DCRPIX2
      integer       NIMs
      real*8        XOFF0, YOFF0

      character*80  card
      character*8   field
      character*1   pad(2880)
      integer       n, nc, npad, ios
      integer*8     nbyte
      real*8        crpix

      open(12,file=FILE,status='replace',err=900,
     .     form='UNFORMATTED',access='STREAM',
     .     convert='BIG_ENDIAN')

      nc = 0
      write(card,'(''SIMPLE  = '',l20)') .true.
      write(12) card
      write(card,'(''BITPIX  = '',i20)') -32
      write(12) card
      write(card,'(''NAXIS   = '',i20)') 2
      write(12) card
      write(card,'(''NAXIS1  = '',i20)') PXDIMX
      write(12) card
      write(card,'(''NAXIS2  = '',i20)') PXDIMY
      write(12) card
      write(card,'(''NIMS    = '',i20,'' / exposures stacked'')') NIMs
      write(12) card
c     image = LTM*physical + LTV, physical = master (MATCHUP) frame
      write(card,'(''LTV1    = '',f20.4)') -(_F_)*XOFF0
      write(12) card
      write(card,'(''LTV2    = '',f20.4)') -(_F_)*YOFF0
      write(12) card
      write(card,'(''LTM1_1  = '',f20.4)') 1.0d0*(_F_)
      write(12) card
      write(card,'(''LTM2_2  = '',f20.4)') 1.0d0*(_F_)
      write(12) card
      nc = 10

      do n = 1, NCARDS
         card  = CARDS(n)
         field = card(1:8)
         if (field.eq.'XTENSION') goto 10
         if (field.eq.'BITPIX  ') goto 10
         if (field(1:5).eq.'NAXIS') goto 10
         if (field.eq.'PCOUNT  ') goto 10
         if (field.eq.'GCOUNT  ') goto 10
         if (field.eq.'EXTNAME ') goto 10
         if (field.eq.'EXTVER  ') goto 10
         if (field.eq.'BSCALE  ') goto 10
         if (field.eq.'BZERO   ') goto 10
         if (field.eq.'        ') goto 10
         if (field(1:3).eq.'LTV') goto 10
         if (field(1:3).eq.'LTM') goto 10
         if (field.eq.'CRPIX1  ') then
            read(card(11:30),*) crpix
            write(card,'(''CRPIX1  = '',f20.4)') crpix+DCRPIX1
            endif
         if (field.eq.'CRPIX2  ') then
            read(card(11:30),*) crpix
            write(card,'(''CRPIX2  = '',f20.4)') crpix+DCRPIX2
            endif
         write(12) card
         nc = nc + 1
 10      continue
         enddo

      card = 'COMMENT stacked image from img2sam_roman'
      write(12) card
      card = 'END'
      write(12) card
      nc = nc + 2

      do n = 1, 2880
         pad(n) = ' '
         enddo
      npad = 36*((nc+35)/36) - nc
      do n = 1, npad
         write(12) (pad(ios),ios=1,80)
         enddo

      write(12,iostat=ios) pix
      if (ios.ne.0) goto 900

      do n = 1, 2880
         pad(n) = char(0)
         enddo
      nbyte = 4
      nbyte = nbyte*PXDIMX*PXDIMY
      npad  = ((nbyte+2879)/2880)*2880 - nbyte
      if (npad.gt.0) write(12) (pad(n),n=1,npad)

      close(12)
      return

 900  continue
      print*,'WRITFITS_R4_WCS ERROR'
      print*,'   FILE: ',trim(FILE)
      stop

      end


c*********************************************
c****
c**** distortion (STDGDC) routines
c****
c*********************************************

c--------------------------------------------
c
c the dimensions of the arrays in a STDGDC file
c
      subroutine stdgc_dims(FILE,NXGC,NYGC,NXCG,NYCG,XGC0,YGC0)
      implicit none
      character*(*) FILE
      integer       NXGC, NYGC, NXCG, NYCG, XGC0, YGC0

      integer        k, ios
      character*08   FIELD
      character*20   STREAM
      character*2880 buffc

      NXGC = 0
      NYGC = 0
      NXCG = 0
      NYCG = 0
      XGC0 = 0
      YGC0 = 0
      open(10,file=FILE,status='old',err=900,recl=2880,
     .     form='UNFORMATTED',access='DIRECT')
      read(10,rec=1,iostat=ios) buffc
      close(10)
      if (ios.ne.0) goto 900
      do k = 0, 35
         FIELD  = buffc(k*80+01:k*80+08)
         STREAM = buffc(k*80+11:k*80+30)
         if (FIELD.eq.'NDIM_XGC') read(STREAM,*) NXGC
         if (FIELD.eq.'NDIM_YGC') read(STREAM,*) NYGC
         if (FIELD.eq.'NDIM_XCG') read(STREAM,*) NXCG
         if (FIELD.eq.'NDIM_YCG') read(STREAM,*) NYCG
         if (FIELD.eq.'XGC_0   ') read(STREAM,*) XGC0
         if (FIELD.eq.'YGC_0   ') read(STREAM,*) YGC0
         enddo
      if (NXGC.lt.1.or.NYGC.lt.1.or.NXCG.lt.1.or.NYCG.lt.1) goto 900
      return

 900  continue
      print*,'STDGC_DIMS: cannot open/understand the STDGDC file'
      print*,'   FILE: ',trim(FILE)
      stop
      end


c--------------------------------------------
c
c read in the reverse (corrected --> raw) arrays of a STDGDC
c file; they come after the two forward arrays and the
c pixel-area array
c
      subroutine stdgc_getrev(FILE,NXGC,NYGC,NXCG,NYCG,xcg,ycg)
      implicit none
      character*(*) FILE
      integer       NXGC, NYGC, NXCG, NYCG
      integer*4     xcg(NXCG,NYCG), ycg(NXCG,NYCG)

      integer*4, allocatable :: skip4(:,:)
      integer*2, allocatable :: skip2(:,:)
      integer i

      open(10,file=FILE,status='old',err=900,recl=2880,
     .     form='UNFORMATTED',access='DIRECT')
      allocate(skip4(NXGC,NYGC))
      allocate(skip2(NXGC,NYGC))
      i = 2
      call getext_i4(skip4,NXGC,NYGC,i)
      call getext_i4(skip4,NXGC,NYGC,i)
      call getext_i2(skip2,NXGC,NYGC,i)
      call getext_i4(xcg,NXCG,NYCG,i)
      call getext_i4(ycg,NXCG,NYCG,i)
      deallocate(skip4,skip2)
      close(10)
      return

 900  continue
      print*,'STDGC_GETREV: cannot open the STDGDC file'
      print*,'   FILE: ',trim(FILE)
      stop
      end


c--------------------------------------------
c
c distortion-corrected position --> raw detector position,
c from the reverse arrays of a STDGDC file (the same thing
c that extract_stdgc does with SENSE=-1); the raw position is
c (-1,-1) where the detector does not go
c
      subroutine stdgc_cor2raw(xc,yc,xr,yr,xcg,ycg,
     .                         NXCG,NYCG,XGC0,YGC0)
      implicit none
      real*8    xc, yc, xr, yr
      integer   NXCG, NYCG, XGC0, YGC0
      integer*4 xcg(NXCG,NYCG), ycg(NXCG,NYCG)

      real*8  xcu, ycu, fx, fy
      integer ipix, jpix

      xr = -1
      yr = -1
      xcu = 1 + (xc-XGC0)
      ycu = 1 + (yc-YGC0)
      ipix = int(xcu)
      jpix = int(ycu)
      if (ipix.lt.     1) return
      if (ipix.gt.NXCG-1) return
      if (jpix.lt.     1) return
      if (jpix.gt.NYCG-1) return
      if (xcg(ipix  ,jpix  ).le.-2000000000) return
      if (xcg(ipix+1,jpix  ).le.-2000000000) return
      if (xcg(ipix  ,jpix+1).le.-2000000000) return
      if (xcg(ipix+1,jpix+1).le.-2000000000) return
      fx = xcu-ipix
      fy = ycu-jpix
      xr = (1-fx)*(1-fy)*xcg(ipix  ,jpix  )/1d5
     .   + (1-fx)*( fy )*xcg(ipix  ,jpix+1)/1d5
     .   + ( fx )*(1-fy)*xcg(ipix+1,jpix  )/1d5
     .   + ( fx )*( fy )*xcg(ipix+1,jpix+1)/1d5
      yr = (1-fx)*(1-fy)*ycg(ipix  ,jpix  )/1d5
     .   + (1-fx)*( fy )*ycg(ipix  ,jpix+1)/1d5
     .   + ( fx )*(1-fy)*ycg(ipix+1,jpix  )/1d5
     .   + ( fx )*( fy )*ycg(ipix+1,jpix+1)/1d5
      return
      end


c--------------------------------------------
c
c This turns the header cards of exposure 001 (TAN-SIP WCS, in
c raw pixels) into a linear TAN WCS for the stack, which is in
c a distortion-corrected frame.  For a grid of raw pixels it
c works out the tangent-plane position from the CD matrix and
c SIP polynomials of the header, and the pixel of the stack
c from the STDGDC file and the MAT.001 transformation
c
c    xref = XCEN + XOFF + GA*(xcor-XCEN) + GB*(ycor-YCEN)
c    yref = YCEN + YOFF + GC*(xcor-XCEN) + GD*(ycor-YCEN)
c
c and then fits a 6-param linear transformation between the
c two.  The CRPIX and CD cards are replaced with the fit, the
c CTYPEs become plain TAN, and the SIP cards are blanked out
c (blank cards are not written).  OK comes back false if the
c header does not have a CD-matrix WCS.
c
      subroutine wcs_linear_gdc(CARDS,NCARDS,GDCFILE,
     .                          GA,GB,GC,GD,XCEN,YCEN,XOFF,YOFF,
     .                          NXI,NYI,XOFF0,YOFF0,OK)
      implicit none
      character*80  CARDS(_NCMAX_)
      integer       NCARDS
      character*(*) GDCFILE
      real*8        GA, GB, GC, GD, XCEN, YCEN, XOFF, YOFF
      integer       NXI, NYI
      real*8        XOFF0, YOFF0
      logical       OK

      integer NG
      parameter (NG=41)
      real*8  pu(NG*NG), pv(NG*NG), xi(NG*NG), et(NG*NG)
      real*8  crpix1, crpix2, cd11, cd12, cd21, cd22
      real*8  sipa(0:9,0:9), sipb(0:9,0:9)
      logical got(6)
      real*8  val, xr, yr, u, v, f, g, xc, yc, xref, yref
      real*8  A, B, C, D, puo, pvo, xio, eto, dlta, dx, dy
      real*8  rms, rmax, dd, scl
      character*8 field
      integer n, i, j, p, q, NPT, ios

      OK = .false.
      do p = 0, 9
      do q = 0, 9
         sipa(p,q) = 0.
         sipb(p,q) = 0.
         enddo
         enddo
      do n = 1, 6
         got(n) = .false.
         enddo

      do n = 1, NCARDS
         field = CARDS(n)(1:8)
         if (CARDS(n)(9:9).ne.'=') goto 10
         if (field(1:5).eq.'CTYPE') goto 10
         read(CARDS(n)(11:80),*,iostat=ios) val
         if (ios.ne.0) goto 10
         if (field.eq.'CRPIX1  ') then
            crpix1 = val
            got(1) = .true.
            endif
         if (field.eq.'CRPIX2  ') then
            crpix2 = val
            got(2) = .true.
            endif
         if (field.eq.'CD1_1   ') then
            cd11 = val
            got(3) = .true.
            endif
         if (field.eq.'CD1_2   ') then
            cd12 = val
            got(4) = .true.
            endif
         if (field.eq.'CD2_1   ') then
            cd21 = val
            got(5) = .true.
            endif
         if (field.eq.'CD2_2   ') then
            cd22 = val
            got(6) = .true.
            endif
         if ((field(1:2).eq.'A_'.or.field(1:2).eq.'B_').and.
     .        field(4:4).eq.'_'.and.field(6:8).eq.'   ') then
            p = ichar(field(3:3))-ichar('0')
            q = ichar(field(5:5))-ichar('0')
            if (p.ge.0.and.p.le.9.and.q.ge.0.and.q.le.9) then
               if (field(1:1).eq.'A') sipa(p,q) = val
               if (field(1:1).eq.'B') sipb(p,q) = val
               endif
            endif
 10      continue
         enddo
      do n = 1, 6
         if (.not.got(n)) return
         enddo

      NPT = 0
      do j = 1, NG
      do i = 1, NG
         xr = 1 + (i-1)*(NXI-1.0d0)/(NG-1)
         yr = 1 + (j-1)*(NYI-1.0d0)/(NG-1)
         u = xr-crpix1
         v = yr-crpix2
         f = 0.
         g = 0.
         do p = 0, 9
         do q = 0, 9
            if (sipa(p,q).ne.0) f = f + sipa(p,q)*u**p*v**q
            if (sipb(p,q).ne.0) g = g + sipb(p,q)*u**p*v**q
            enddo
            enddo
         call xryr2xcyc_stdgc(xr,yr,xc,yc,GDCFILE)
         if (xc.gt.-9000) then
            xref = XCEN + XOFF + GA*(xc-XCEN) + GB*(yc-YCEN)
            yref = YCEN + YOFF + GC*(xc-XCEN) + GD*(yc-YCEN)
            NPT = NPT + 1
            pu(NPT) = (xref-XOFF0)*(_F_)
            pv(NPT) = (yref-YOFF0)*(_F_)
            xi(NPT) = (cd11*(u+f) + cd12*(v+g))*3600.0d0
            et(NPT) = (cd21*(u+f) + cd22*(v+g))*3600.0d0
            endif
         enddo
         enddo
      if (NPT.lt.10) return

      call glob_fit6nrDP(pu,pv,xi,et,NPT,A,B,C,D,puo,pvo,xio,eto)
      dlta = A*D-B*C
      if (dlta.eq.0) return
      scl = sqrt(abs(dlta))        ! arcsec per pixel of the stack

      rms  = 0.
      rmax = 0.
      do n = 1, NPT
         dx = xio + A*(pu(n)-puo) + B*(pv(n)-pvo) - xi(n)
         dy = eto + C*(pu(n)-puo) + D*(pv(n)-pvo) - et(n)
         dd = sqrt(dx**2+dy**2)/scl
         rms = rms + dd**2
         if (dd.gt.rmax) rmax = dd
         enddo
      rms = sqrt(rms/NPT)

c
c     the reference pixel is where the fit says xi = eta = 0
c
      crpix1 = puo + (-D*xio + B*eto)/dlta
      crpix2 = pvo + ( C*xio - A*eto)/dlta
      cd11 = A/3600.0d0
      cd12 = B/3600.0d0
      cd21 = C/3600.0d0
      cd22 = D/3600.0d0

      do n = 1, NCARDS
         field = CARDS(n)(1:8)
         if (field.eq.'CRPIX1  ')
     .      write(CARDS(n),'(''CRPIX1  = '',f20.4)') crpix1
         if (field.eq.'CRPIX2  ')
     .      write(CARDS(n),'(''CRPIX2  = '',f20.4)') crpix2
         if (field.eq.'CD1_1   ')
     .      write(CARDS(n),'(''CD1_1   = '',1pe20.12)') cd11
         if (field.eq.'CD1_2   ')
     .      write(CARDS(n),'(''CD1_2   = '',1pe20.12)') cd12
         if (field.eq.'CD2_1   ')
     .      write(CARDS(n),'(''CD2_1   = '',1pe20.12)') cd21
         if (field.eq.'CD2_2   ')
     .      write(CARDS(n),'(''CD2_2   = '',1pe20.12)') cd22
         if (field.eq.'CTYPE1  ') CARDS(n) = 'CTYPE1  = ''RA---TAN'''
         if (field.eq.'CTYPE2  ') CARDS(n) = 'CTYPE2  = ''DEC--TAN'''
         if (field(1:2).eq.'A_' .or.field(1:2).eq.'B_'.or.
     .       field(1:3).eq.'AP_'.or.field(1:3).eq.'BP_')
     .       CARDS(n) = ' '
         enddo

      OK = .true.
      print*,' '
      print*,'Linear (TAN) WCS put in the output, fit to the WCS'
      print*,'of exposure 001 through the STDGDC file:'
      write(*,'(''   pixel scale '',f9.5,'' arcsec/pix'')') scl
      write(*,'(''   CRPIX       '',2f10.3)') crpix1,crpix2
      write(*,'(''   STDGDC vs SIP of the header: rms '',f7.3,
     .          '' pix, max '',f7.3,'' pix'')') rms,rmax
      return
      end


c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/GC/STDGDCs/extract_stdgc.f"
c****                                         
c*********************************************
                                              
 
c------------------------------------------------------
c
c
c
      subroutine extract_stdgc(xr,yr,xc,yc,mc,FILE_STDGC,SENSE)
      implicit none
 
      real*8 xr, yr
      real*8 xc, yc, mc
      character*200 FILE_STDGC
      integer SENSE
 
      save
 
      logical FIRST
      data    FIRST/.true./
 
      character*200 FILE_STDGCu
      character*200 FILE_STDGCc
 
      integer   NDIM_XGC, NDIM_YGC
      integer*4 XGC_0, NDIM_XCG
      integer*4 YGC_0, NDIM_YCG
 
      integer i, ios
      integer k
      character*08   FIELD
      character*20   STREAM
      character*2880 buffc
 
      real*8  fx,   fy
      real*8  xcu,  ycu
      integer ipix, jpix
 
      integer*4, dimension(:,:), allocatable :: xgc
      integer*4, dimension(:,:), allocatable :: ygc
      integer*2, dimension(:,:), allocatable :: mgc
      integer*4, dimension(:,:), allocatable :: xcg
      integer*4, dimension(:,:), allocatable :: ycg
 
      if (FILE_STDGC(1:4).eq.'NONE'.or.
     .    FILE_STDGC(1:4).eq.'NULL') then
         if (SENSE.eq.0) then
            mc = 0.
            return
            endif
         if (SENSE.eq.1) then ! forward...
            xc = xr
            yc = yr
            return
            endif
         if (SENSE.eq.-1) then ! forward...
            xr = xc
            yr = yc
            return
            endif
         endif
 
      if (FIRST) FILE_STDGCc = ' '
 
      FILE_STDGCu = FILE_STDGC
      do k = 196,2,-1
         if (FILE_STDGCu(k:k+4).eq.'.fits')
     .       FILE_STDGCu = FILE_STDGCu(1:k+4)
         enddo
 
      if (FILE_STDGCc.ne.FILE_STDGCu) then
          FILE_STDGCc = FILE_STDGCu
c         print*,'EXTRACT_STDGC --- OPEN(10): ',FILE_STDGCc
          open(10,file=FILE_STDGCc,
     .         status='old',
     .         err   =900,
     .         recl  =2880,
     .         form  ='UNFORMATTED',
     .         access='DIRECT')
          i = 1
          read(10,rec=i,iostat=ios) buffc
          do k = 0, 35
             FIELD  = buffc(k*80+01:k*80+08)
             STREAM = buffc(k*80+11:k*80+30)
             if (FIELD.eq.'NDIM_XGC') read(STREAM,*) NDIM_XGC
             if (FIELD.eq.'NDIM_YGC') read(STREAM,*) NDIM_YGC
             if (FIELD.eq.'NDIM_XCG') read(STREAM,*) NDIM_XCG
             if (FIELD.eq.'NDIM_YCG') read(STREAM,*) NDIM_YCG
             if (FIELD.eq.'XGC_0   ') read(STREAM,*) XGC_0
             if (FIELD.eq.'YGC_0   ') read(STREAM,*) YGC_0
             enddo
          if (.not.FIRST) deallocate(xgc,ygc,mgc,xcg,ycg)
          allocate(xgc(NDIM_XGC,NDIM_YGC))
          allocate(ygc(NDIM_XGC,NDIM_YGC))
          allocate(mgc(NDIM_XGC,NDIM_YGC))
          allocate(xcg(NDIM_XCG,NDIM_YCG))
          allocate(ycg(NDIM_XCG,NDIM_YCG))
          i = 2
          call getext_i4(xgc,NDIM_XGC,NDIM_YGC,i)
          call getext_i4(ygc,NDIM_XGC,NDIM_YGC,i)
          call getext_i2(mgc,NDIM_XGC,NDIM_YGC,i)
          call getext_i4(xcg,NDIM_XCG,NDIM_YCG,i)
          call getext_i4(ycg,NDIM_XCG,NDIM_YCG,i)
          close(10)
          FIRST = .false.
          endif
 
      if (SENSE.eq.1) then ! forward...
          ipix = int(xr)
          jpix = int(yr)
          xc = -9999
          yc = -9999
 
          if (ipix.lt.       1-1) return
          if (ipix.gt.NDIM_XGC+1) return
          if (jpix.lt.       1-1) return
          if (jpix.gt.NDIM_YGC+1) return
 
          if (ipix.lt.1) ipix = 1
          if (jpix.lt.1) jpix = 1
          if (ipix.gt.NDIM_XGC-1) ipix = NDIM_XGC-1
          if (jpix.gt.NDIM_YGC-1) jpix = NDIM_YGC-1
 
          fx = xr-ipix
          fy = yr-jpix
          xc = (1-fx)*(1-fy)*xgc(ipix  ,jpix  )/1d5
     .       + (1-fx)*( fy )*xgc(ipix  ,jpix+1)/1d5
     .       + ( fx )*(1-fy)*xgc(ipix+1,jpix  )/1d5
     .       + ( fx )*( fy )*xgc(ipix+1,jpix+1)/1d5
          yc = (1-fx)*(1-fy)*ygc(ipix  ,jpix  )/1d5
     .       + (1-fx)*( fy )*ygc(ipix  ,jpix+1)/1d5
     .       + ( fx )*(1-fy)*ygc(ipix+1,jpix  )/1d5
     .       + ( fx )*( fy )*ygc(ipix+1,jpix+1)/1d5
          return
          endif
 
      if (SENSE.eq.0) then ! find the zeropoint...
          ipix = int(xr)
          jpix = int(yr)
          mc = 0.000
          if (ipix.lt.         1) return
          if (ipix.gt.NDIM_XGC-1) return
          if (jpix.lt.         1) return
          if (jpix.gt.NDIM_YGC-1) return
          fx = xr-ipix
          fy = yr-jpix
          mc = (1-fx)*(1-fy)*mgc(ipix  ,jpix  )/1d4
     .       + (1-fx)*( fy )*mgc(ipix  ,jpix+1)/1d4
     .       + ( fx )*(1-fy)*mgc(ipix+1,jpix  )/1d4
     .       + ( fx )*( fy )*mgc(ipix+1,jpix+1)/1d4
          return
          endif
 
      if (SENSE.eq.-1) then ! reverse
          xcu =  1 + (xc-XGC_0)
          ycu =  1 + (yc-YGC_0)
          ipix = int(xcu)
          jpix = int(ycu)
          xr = -1
          yr = -1
          if (ipix.lt.         1) return
          if (ipix.gt.NDIM_XCG-1) return
          if (jpix.lt.         1) return
          if (jpix.gt.NDIM_YCG-1) return
          if (xcg(ipix  ,jpix  ).le.-2000000000) return
          if (xcg(ipix+1,jpix  ).le.-2000000000) return
          if (xcg(ipix  ,jpix+1).le.-2000000000) return
          if (xcg(ipix+1,jpix+1).le.-2000000000) return
           fx = xcu-ipix
           fy = ycu-jpix
           xr = (1-fx)*(1-fy)*xcg(ipix  ,jpix  )/1d5
     .        + (1-fx)*( fy )*xcg(ipix  ,jpix+1)/1d5
     .        + ( fx )*(1-fy)*xcg(ipix+1,jpix  )/1d5
     .        + ( fx )*( fy )*xcg(ipix+1,jpix+1)/1d5
           yr = (1-fx)*(1-fy)*ycg(ipix  ,jpix  )/1d5
     .        + (1-fx)*( fy )*ycg(ipix  ,jpix+1)/1d5
     .        + ( fx )*(1-fy)*ycg(ipix+1,jpix  )/1d5
     .        + ( fx )*( fy )*ycg(ipix+1,jpix+1)/1d5
           return
           endif
 
      print*,'ILLEGAL SENSE',SENSE
      stop
 
  900 continue
      print*,'file open error'
      print*,'  FILE_STDGCc: ',FILE_STDGCc
      print*,'  FILE_SGDGC : ',FILE_STDGC
      stop
      end
 
 
c--------------------------------------------------------------------
c
c
      subroutine getext_i4(pix,NDIMX,NDIMY,i)
      implicit none
 
      integer NDIMX, NDIMY
      integer*4 PIX(NDIMX,NDIMY)
      integer i
 
      integer o
      integer nbyte0
      integer nbyteE
      integer nbyte1
      integer nbyte2
      integer nbper
      integer ifirst, i1, i2, ios
      integer np1, np2, npt
      integer nbu, npu
 
      character*2880 buffc
      byte buffb(2880)
      equivalence (buffc,buffb)
 
      byte      b(4)
      integer*4 ii
      equivalence(ii,b)
 
      integer ipix, jpix
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      nbper  = 4*NDIMX*NDIMY
      npt    =   NDIMX*NDIMY
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
      do i = i1, i2, 1
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/4 + 1
         np2 = (nbyteE-nbyte1)/4 + 1
         read(10,rec=i,iostat=ios) buffc
         do o = 1, 720
            npu = np1+o-1
            nbu = (o-1)*4
            ii  = 0
            ipix = npu - (npu-1)/NDIMX*NDIMX
            jpix =   1 + (npu-1)/NDIMX
            if (ipix.ge.1.and.ipix.le.NDIMX.and.
     .          jpix.ge.1.and.jpix.le.NDIMY) then
                if (.not.(_LINUX_)) then
                   b(1) = buffb(nbu+1)
                   b(2) = buffb(nbu+2)
                   b(3) = buffb(nbu+3)
                   b(4) = buffb(nbu+4)
                   endif
                if ((_LINUX_)) then
                   b(4) = buffb(nbu+1)
                   b(3) = buffb(nbu+2)
                   b(2) = buffb(nbu+3)
                   b(1) = buffb(nbu+4)
                   endif
                pix(ipix,jpix) = ii
                endif
            enddo!o
         enddo!i
 
      i = i2 + 1
 
      return
      end
 
 
 
c--------------------------------------------------------------------
c
c
      subroutine getext_i2(pix,NDIMX,NDIMY,i)
      implicit none
 
      integer NDIMX, NDIMY
      integer*2 PIX(NDIMX,NDIMY)
      integer i
 
      integer o
      integer nbyte0
      integer nbyteE
      integer nbyte1
      integer nbyte2
      integer nbper
      integer ifirst, i1, i2, ios
      integer np1, np2, npt
      integer nbu, npu
 
      character*2880 buffc
      byte buffb(2880)
      equivalence (buffc,buffb)
 
      byte      b(2)
      integer*2 ii
      equivalence(ii,b)
 
      integer ipix, jpix
 
      ifirst = i+1
      i1 = i
      i2 = i
 
      nbper  = 2*NDIMX*NDIMY
      npt    =   NDIMX*NDIMY
      nbyte1 = 1
      nbyte2 = nbper
      i1 = i+1 + nbyte1/2880
      i2 = i+1 + nbyte2/2880
 
      do i = i1, i2, 1
         nbyte0 = (i-ifirst)*2880+   1
         nbyteE = (i-ifirst)*2880+2880
         np1 = (nbyte0-nbyte1)/2 + 1
         np2 = (nbyteE-nbyte1)/2 + 1
         read(10,rec=i,iostat=ios) buffc
         do o = 1, 1440
            npu = np1+o-1
            nbu = (o-1)*2
            ii  = 0
            ipix = npu - (npu-1)/NDIMX*NDIMX
            jpix =   1 + (npu-1)/NDIMX
            if (ipix.ge.1.and.ipix.le.NDIMX.and.
     .          jpix.ge.1.and.jpix.le.NDIMY) then
                if (.not.(_LINUX_)) then
                   b(1) = buffb(nbu+1)
                   b(2) = buffb(nbu+2)
                   endif
                if ((_LINUX_)) then
                   b(2) = buffb(nbu+1)
                   b(1) = buffb(nbu+2)
                   endif
                pix(ipix,jpix) = ii
                endif
            enddo!o
         enddo!i
 
      i = i2 + 1
 
      return
      end
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/GC/STDGDCs/xryr2mc_stdgc.f"
c****                                         
c*********************************************
                                              
 
c------------------------------------------------------
c
c mc should be the pixel area correction
c
c
      subroutine xryr2mc_stdgc(xr,yr,mc,FILE_STDGC)
      implicit none
 
      real*8 xr, yr
      real*8 mc
      character*(*) FILE_STDGC
      real*8 xc, yc
 
      call extract_stdgc(xr,yr,xc,yc,mc,FILE_STDGC,0)  ! 0 = pix area correction
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/GC/STDGDCs/xcyc2xryr_stdgc.f"
c****                                         
c*********************************************
                                              
 
c------------------------------------------------------
c
      subroutine xcyc2xryr_stdgc(xc,yc,xr,yr,FILE_STDGC)
      implicit none
 
      real*8 xc, yc
      real*8 xr, yr
      character*(*) FILE_STDGC
      real*8 mc
 
      call extract_stdgc(xr,yr,xc,yc,mc,FILE_STDGC,-1)  ! -1 = reverse
 
      return
      end
 
 
                                              
c*********************************************
c****                                         
c**** #include "/user/jayander/FORTRAN/GC/STDGDCs/xryr2xcyc_stdgc.f"
c****                                         
c*********************************************
                                              
 
c------------------------------------------------------
c
      subroutine xryr2xcyc_stdgc(xr,yr,xc,yc,FILE_STDGC)
      implicit none
 
      real*8 xr, yr
      real*8 xc, yc
      character*(*) FILE_STDGC
      real*8 mc
 
      call extract_stdgc(xr,yr,xc,yc,mc,FILE_STDGC,1)  ! 1 = forward
 
      return
      end



c--------------------------------------------
c
c rd2x and rd2y (tangent-plane x, y of an RA, Dec), copied
c from rst1pass.F:  readasdf_r4 (02.ASDF_TOOLS) needs them
c
#ifndef _PI_
#define _PI_    3.141592653589793238462643d0
#endif

      double precision function rd2x(r,d,r0,d0)
      implicit none
 
      double precision :: r, d
      double precision :: r0,d0
 
      double precision :: cosra, sinra
      double precision :: cosde, sinde
      double precision :: cosd0, sind0
      double precision :: rrrr
      double precision :: xrad
      double precision :: x, y, z
      double precision :: xx,yy,zz
 
      cosra = cos((r-r0)*(_PI_)/180.0d0)
      sinra = sin((r-r0)*(_PI_)/180.0d0)
 
      cosde = cos(d *(_PI_)/180.0d0)
      sinde = sin(d *(_PI_)/180.0d0)
      cosd0 = cos(d0*(_PI_)/180.0d0)
      sind0 = sin(d0*(_PI_)/180.0d0)
 
      rrrr = sind0*sinde + cosd0*cosde*cosra
 
 
      xrad = cosde*sinra/rrrr
      rd2x = xrad*180.0d0/_PI_
 
      x  = cosde*cos(r *(_PI_)/180.0d0)
      y  = cosde*sin(r *(_PI_)/180.0d0)
      z  = sinde
      xx = cosd0*cos(r0*(_PI_)/180.0d0)
      yy = cosd0*sin(r0*(_PI_)/180.0d0)
      zz = sind0
 
      if (x*xx + y*yy + z*zz.lt.0d0) rd2x = 90.0d0
 
 
      return
      end


      double precision function rd2y(r,d,r0,d0)
      implicit none
 
      double precision :: r, d
      double precision :: r0,d0
 
      double precision :: cosra, sinra
      double precision :: cosde, sinde
      double precision :: cosd0, sind0
      double precision :: rrrr
      double precision :: yrad
      double precision :: x, y, z
      double precision :: xx,yy,zz
 
      cosra = cos((r-r0)*(_PI_)/180.0d0)
      sinra = sin((r-r0)*(_PI_)/180.0d0)
      cosde = cos(d *(_PI_)/180.0d0)
      sinde = sin(d *(_PI_)/180.0d0)
      cosd0 = cos(d0*(_PI_)/180.0d0)
      sind0 = sin(d0*(_PI_)/180.0d0)
 
      rrrr = sind0*sinde + cosd0*cosde*cosra
 
      yrad = (cosd0*sinde-sind0*cosde*cosra)/rrrr
      rd2y = yrad*180.0d0/_PI_
 
      x  = cosde*cos(r *(_PI_)/180.0d0)
      y  = cosde*sin(r *(_PI_)/180.0d0)
      z  = sinde
      xx = cosd0*cos(r0*(_PI_)/180.0d0)
      yy = cosd0*sin(r0*(_PI_)/180.0d0)
      zz = sind0
 
      if (x*xx + y*yy + z*zz.lt.0.0d0) rd2y = 90.0d0
 
      return
      end
