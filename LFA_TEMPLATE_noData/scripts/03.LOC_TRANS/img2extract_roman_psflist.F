c *****************************************************
c *****************************************************
c *****                                           *****
c *****    img2extract_roman_psflist              *****
c *****                                           *****
c *****************************************************
c *****************************************************
c
c  Roman/WFI version of MORIA's img2extract_wfc3uv_psflist.
c
c  For each star of a list (the NEARBY_SIM_STARS or the
c  NOTFAR_CAL_STARS file of the CMD module; star #1 can be the
c  target) it goes through every exposure and writes out all of
c  the good pixels within _RR_ (15) pixels of the star, with
c  their positions in the reference frame of the list:
c
c      img2extract_roman_psflist <star list> <tag>
c
c  writes img2extract_roman_psflist_<tag>.uvp.  It reads:
c
c    * the star list: x y m1 m2 u per line ("#" lines skipped),
c      in the reference (MATCHUP / NEARBY_REF_STARS) frame
c    * IN.img2sam_roman: image number, image, sky correction
c      (DN/s) and STDGDC file (or NONE), one exposure per line,
c      as for img2sam_roman
c    * MAT.nnn: the local transformations from xym2mat (made
c      with NEARBY_REF_STARS.XYIVB_targ as the reference)
c
c  Each raw pixel (i,j) goes into the distortion-corrected frame
c  of its exposure with the STDGDC file (if there is one; it is
c  the frame the MAT files were made in) and then into the
c  reference frame with the 6-param fit to its MAT file.
c
c  The output has the same columns as the HST version, so that
c  uvp2psf can read it:
c
c    xref yref pix  NIM i j  xcor ycor  xref-x0 yref-y0 r  NST u  err
c
c  plus a 14th column, err: the 1-sigma error of the pixel (DN/s)
c  from the ERR extension of the _cal image, which the FIT module
c  (uvp2tri_roman) uses for the noise of each pixel.  uvp2psf only
c  reads the first 12 columns.  Pixels with no good ERR value (NaN
c  or <= 0) are left out like the other bad pixels.
c
c  Differences from the HST version:
c    * the images are Roman/WFI _cal.fits (real*4 SCI + DQ), of
c      any size (all the same), and pix is in DN/s (sky-corrected
c      with the 3rd column of IN.img2sam_roman), not counts
c    * the distortion comes from the STDGDC file instead of the
c      WFC3/UVIS solution compiled in; there is no chip gap
c    * bad pixels (NaN, DQ DO_NOT_USE, out of range) are left out
c      instead of being written with a value of -750
c    * only the pixels in a box around each star are looked at
c    * up to _NIMS_ = 99 exposures (it was 20)
c
c  To compile:
c
c      gfortran -O2 img2extract_roman_psflist.F -o img2extract_roman_psflist
c
c  based on img2extract_wfc3uv_psflist (MORIA; J. Anderson)
c  adapted for Roman/WFI Oct 2026
c
c--------------------------------------------------------------

#define _LINUX_ .true.

c max number of exposures
#define _NIMS_ 99

c max number of stars in the list
#define _NSTMX_ 999

c radius (pixels) around each star that is extracted; uvp2psf
c takes the sky from 8.5 to 13.5 pixels
#define _RR_ 15.0d0

c not used here, but the shared routines below need it
#define _F_ 1

c which pixels not to use (same as img2sam_roman)
#define _DQBAD_  1
#define _PIXLO_  -100.0
#define _PIXHI_  1.0e5
#define _PIXBAD_ -9.0e9
#define _SIGFLR_ 0.5

c max number of stars in each MAT file
#define _NMATMX_ 199999

c max number of header cards
#define _NCMAX_ 500

      program img2extract_roman_psflist
      implicit none

      real*4, allocatable :: pixnima(:,:,:)
      real*4, allocatable :: errnima(:,:,:)

      integer NIM, NIMs
      character*200 FILENAME(_NIMS_)
      character*200 FILEOUT, STRING
      character*300 LINE
      character*20  tag
      logical USED(_NIMS_)
      real*8 AG(_NIMS_), BG(_NIMS_), CG(_NIMS_), DG(_NIMS_)
      real*8 GA(_NIMS_), GB(_NIMS_), GC(_NIMS_), GD(_NIMS_)
      real*8 Xo(_NIMS_), Yo(_NIMS_), Wo(_NIMS_), Zo(_NIMS_)
      real*8 DELTA
      real*8 DSKYu, DSKY(_NIMS_)

      real*8 x1(_NMATMX_), y1(_NMATMX_), m1(_NMATMX_)
      real*8 x2(_NMATMX_), y2(_NMATMX_), m2(_NMATMX_)
      real*8 dm(_NMATMX_)
      character clist(_NMATMX_)
      integer NMATs, NMATu
      real*8 bar, sig

      character*200 GDCFILE(_NIMS_), GDCU
      logical       DOGDC
      character*80  CARDS(_NCMAX_)
      integer       NCARDS, NBAD, NXI, NYI

      integer NST, NSTs
      integer N_L(_NSTMX_), U_L(_NSTMX_)
      real*8  x_L(_NSTMX_), y_L(_NSTMX_)
      real*8  mi_L(_NSTMX_), mv_L(_NSTMX_)

      real*8  x0, y0, xs, ys, xr, yr, xc, yc
      real*8  xref, yref, rref
      real    pixe
      integer i, j, i1, i2, j1, j2
      integer NOUT, NOUTS

      if (iargc().ne.2) then
         print*,' img2extract_roman_psflist takes 2 args: '
         print*,'  1: a file that contains a list of PSF donor'
         print*,'     stars ; star #1 could be the target star'
         print*,'  2: output file tag                         '
         stop
         endif
      call getarg(1,STRING)
      call getarg(2,tag)

c--------------------------------------------------
c
c the list of stars
c
      open(10,file=STRING,status='old',err=903)
      NSTs = 0
  191 read(10,'(a200)',end=192) STRING
      if (STRING(1:1).eq.'#'.or.STRING.eq.' ') goto 191
      if (NSTs.ge._NSTMX_) then
         print*,'MORE THAN _NSTMX_ = ',(_NSTMX_),' STARS IN THE LIST'
         stop
         endif
      read(STRING,*) x_L(NSTs+1), y_L(NSTs+1),
     .              mi_L(NSTs+1), mv_L(NSTs+1),
     .              u_L(NSTs+1)
      NSTs = NSTs + 1
      N_L(NSTs) = NSTs
      goto 191
  192 close(10)

      print*,' '
      print*,'STARS TO EXTRACT --- '
      print*,' '
      print*,'NSTs: ',NSTs
      do NST = 1, NSTs
         write(*,'(i3.3,1x,2f10.3,1x,2f9.4,3x,i2)')
     .         N_L(NST),x_L(NST),y_L(NST),mi_L(NST),mv_L(NST),u_L(NST)
         enddo
      print*,' '

c--------------------------------------------------
c
c the images and the transformations from the frame of each
c exposure (x2,y2) into the reference frame (x1,y1)
c
      print*,'MAT INFO: '
      NIMs = 0
      NXI  = 0
      NYI  = 0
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
      USED(NIM) = .true.
      if (NIM.gt.NIMs) NIMs = NIM
      FILENAME(NIM) = FILEOUT
      if (NXI.eq.0) then
         call fits_imsize(FILENAME(NIM),NXI,NYI)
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
      if (NMATs.lt.3) then
         print*,'FEWER THAN 3 STARS IN ',trim(FILEOUT)
         stop
         endif
c
c     x2 = Wo + AG*(x1-Xo) + BG*(y1-Yo)  (reference --> exposure)
c     x1 = Xo + GA*(x2-Wo) + GB*(y2-Zo)  (exposure --> reference)
c
      call glob_fit6nrDP(x1,y1,x2,y2,NMATs,
     .                   AG(NIM),BG(NIM),CG(NIM),DG(NIM),
     .                   Xo(NIM),Yo(NIM),Wo(NIM),Zo(NIM))
      DELTA = AG(NIM)*DG(NIM)-CG(NIM)*BG(NIM)
      GA(NIM) =  DG(NIM)/DELTA
      GB(NIM) = -BG(NIM)/DELTA
      GC(NIM) = -CG(NIM)/DELTA
      GD(NIM) =  AG(NIM)/DELTA
      call barsig(dm,NMATs,bar,sig,NMATu,clist)
      write(*,113) NIM,NMATs,AG(NIM),BG(NIM),CG(NIM),DG(NIM),
     .             bar,sig,trim(FILENAME(NIM))
 113  format(i3.3,4x,i6,4x,4f13.7,4x,2f10.3,5x,a)
      goto 2
  1   continue
      close(10)

      print*,' '
      print*,' NIMs: ',NIMs
      print*,' '
      if (NIMs.lt.1) stop

c--------------------------------------------------
c
c the distortion solution.  MORIA: each exposure has its own
c STDGDC file (4th column of IN.img2sam_roman), so that the
c exposures can be on different detectors.  It was one file for
c all of them.  Either all exposures have a STDGDC file or none.
c
      GDCU = ' '
      do NIM = 1, NIMs
         if (USED(NIM)) then
            if (GDCU.eq.' ') GDCU = GDCFILE(NIM)
            if ((GDCFILE(NIM)(1:4).eq.'NONE').neqv.
     .          (GDCU(1:4).eq.'NONE')) then
               print*,'SOME EXPOSURES HAVE A STDGDC FILE, SOME NOT:'
               print*,'   ',trim(GDCU)
               print*,'   ',trim(GDCFILE(NIM))
               stop
               endif
            if (GDCFILE(NIM).ne.GDCU) print*,'STDGDC of ',NIM,': ',
     .                                       trim(GDCFILE(NIM))
            endif
         enddo
      DOGDC = GDCU(1:4).ne.'NONE'.and.GDCU(1:4).ne.'NULL'
      if (DOGDC) then
         print*,'STDGDC: ',trim(GDCU)
       else
         print*,'STDGDC: NONE (no distortion correction)'
       endif
      print*,' '

c--------------------------------------------------
c
c read in the images; flag the bad pixels and subtract the
c sky correction
c
      allocate(pixnima(NXI,NYI,NIMs))
      allocate(errnima(NXI,NYI,NIMs))
      do NIM = 1, NIMs
         if (.not.USED(NIM)) goto 20
         call readfits_roman(FILENAME(NIM),pixnima(1,1,NIM),
     .                       NXI,NYI,NBAD,CARDS,NCARDS)
         call readfits_err(FILENAME(NIM),errnima(1,1,NIM),NXI,NYI)
         do j = 1, NYI
         do i = 1, NXI
            if (pixnima(i,j,NIM).gt.(_PIXBAD_)/2)
     .          pixnima(i,j,NIM) = pixnima(i,j,NIM)-DSKY(NIM)
            enddo
            enddo
         write(*,'('' ---> NIM: '',i3.3,''  bad pixels: '',i8,
     .            2x,a)') NIM,NBAD,trim(FILENAME(NIM))
 20      continue
         enddo

c--------------------------------------------------
c
c extract the pixels around each star from each exposure
c
      FILEOUT = 'img2extract_roman_psflist_'//trim(tag)//'.uvp'
      open(81,file=FILEOUT,status='replace')
      print*,' '
      print*,'EXTRACT STARS...'
      print*,'   NSTs: ',NSTs
      print*,'   NIMs: ',NIMs
      NOUTS = 0
      do NST = 1, NSTs
         x0 = x_L(NST)
         y0 = y_L(NST)
         do NIM = 1, NIMs
            if (.not.USED(NIM)) goto 30
c
c           where the star is in the raw pixels of this exposure,
c           to know which pixels to look at
c
            xc = Wo(NIM) + AG(NIM)*(x0-Xo(NIM)) + BG(NIM)*(y0-Yo(NIM))
            yc = Zo(NIM) + CG(NIM)*(x0-Xo(NIM)) + DG(NIM)*(y0-Yo(NIM))
            xs = xc
            ys = yc
            if (DOGDC) call xcyc2xryr_stdgc(xc,yc,xs,ys,GDCFILE(NIM))
            NOUT = 0
            if (xs.lt.0.or.ys.lt.0) goto 29    ! off the STDGDC grid
            i1 = max(  1,int(xs-(_RR_)-3))
            i2 = min(NXI,int(xs+(_RR_)+3)+1)
            j1 = max(  1,int(ys-(_RR_)-3))
            j2 = min(NYI,int(ys+(_RR_)+3)+1)
            do j = j1, j2
            do i = i1, i2
               if (pixnima(i,j,NIM).lt.(_PIXBAD_)/2) goto 28
               if (.not.(errnima(i,j,NIM).gt.0)) goto 28  ! also NaN
               xr = i
               yr = j
               xc = xr
               yc = yr
               if (DOGDC) then
                  call xryr2xcyc_stdgc(xr,yr,xc,yc,GDCFILE(NIM))
                  if (xc.lt.-9000) goto 28
                  endif
               xref = Xo(NIM) + GA(NIM)*(xc-Wo(NIM))
     .                        + GB(NIM)*(yc-Zo(NIM))
               yref = Yo(NIM) + GC(NIM)*(xc-Wo(NIM))
     .                        + GD(NIM)*(yc-Zo(NIM))
               rref = sqrt((xref-x0)**2+(yref-y0)**2)
               if (rref.lt.(_RR_)) then
                  pixe = pixnima(i,j,NIM)
                  write(81,181) xref,yref,pixe,
     .                          NIM,i,j,xc,yc,
     .                          xref-x0, yref-y0,rref,
     .                          NST,u_L(NST),errnima(i,j,NIM)
  181             format(1x,f9.3,1x,f9.3,1x,f12.4,
     .                   5x,i2.2,1x,i4.4,1x,i4.4,1x,f8.3,1x,f8.3,
     .                   5x,f10.3,1x,f10.3,3x,f8.2,
     .                   5x,i3.3,1x,i2.2,1x,f12.5)
                  NOUT = NOUT + 1
                  endif
 28            continue
               enddo
               enddo
 29         continue
            NOUTS = NOUTS + NOUT
            write(*,'('' NST '',i3.3,''  NIM '',i3.3,''  at '',
     .               2f9.2,''  pixels: '',i5)') NST,NIM,xs,ys,NOUT
 30         continue
            enddo
         enddo
      close(81)
      print*,' '
      print*,'PIXELS WRITTEN: ',NOUTS,'  to ',trim(FILEOUT)
      stop

 901  continue
      print*,'CANNOT OPEN IN.img2sam_roman'
      stop
 902  continue
      print*,'CANNOT OPEN ',trim(FILEOUT)
      stop
 903  continue
      print*,'CANNOT OPEN THE STAR LIST ',trim(STRING)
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
      subroutine readfits_err(FILE,err,NX,NY)
c
c     the real*4 ERR extension of a Roman/WFI _cal image (1-sigma
c     error of each pixel, DN/s); NaN where there is none
c
      use, intrinsic :: ieee_arithmetic
      implicit none
      character*(*) FILE
      integer       NX, NY
      real*4        err(NX,NY)

      character*80  CARDS(_NCMAX_)
      integer       NCARDS
      character*8   EXTN
      integer*8     ipos
      integer       bitpix, NXU, NYU, ios

      open(12,file=FILE,status='old',err=900,
     .     form='UNFORMATTED',access='STREAM',
     .     convert='BIG_ENDIAN')
      EXTN = 'ERR'
      call fits_findext(12,EXTN,ipos,bitpix,NXU,NYU,CARDS,NCARDS)
      if (ipos.eq.0.or.bitpix.ne.-32.or.NXU.ne.NX.or.NYU.ne.NY) then
         print*,'readfits_err: no real*4 ERR extension of ',NX,NY
         print*,'   FILE: ',trim(FILE)
         stop
         endif
      read(12,pos=ipos,iostat=ios) err
      close(12)
      if (ios.ne.0) then
         print*,'readfits_err: CANNOT READ THE ERR EXTENSION OF'
         print*,'   FILE: ',trim(FILE)
         stop
         endif
      return

 900  continue
      print*,'readfits_err: CANNOT OPEN ',trim(FILE)
      stop
      end


c--------------------------------------------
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
