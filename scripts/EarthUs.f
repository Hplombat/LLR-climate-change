C     Computes direction cosines Ui and Ui Uj (a/r)3 due to Moon and Sun
c   Use 9,3 
      parameter (nfx=5)		!number frequencies
      parameter (ntx=11)	!number samples
      parameter (ndx=2)		!number node frequencies
      parameter (in=4)		!min function index
      parameter (ix=9)		!max function index
c      parameter (in=1)		!min function index
c      parameter (ix=3)		!max function index
      implicit double precision (a-h, o-z)
      implicit integer (i-n)
      dimension fn(9)
      dimension px(3), py(3), pz(3)
      DIMENSION S(-120:120), C(-120:120)
      DIMENSION CORC(in:ix,-nfx:nfx,-nfx:nfx,-nfx:nfx,-nfx:nfx,0:ndx) 
      dimension CORS(in:ix,-nfx:nfx,-nfx:nfx,-nfx:nfx,-nfx:nfx,0:ndx)
      !DIMENSION COFC(in:ix,-nfx:nfx,-nfx:nfx,-nfx:nfx,-nfx:nfx,0:ndx) !Hugo:useless
      !dimension COFS(in:ix,-nfx:nfx,-nfx:nfx,-nfx:nfx,-nfx:nfx,0:ndx)
c      real*8 ratl, ratlp, ratF, ratD, ratnd 
c        !         !         !         !         !         !         !
      pi = 3.14159265358979323D0
      tp = 2 * pi
      tp2 = tp * tp
      rad = pi / 180.
      radsec = 648000. / pi
      GAUSS = 0.01720209895D0
      XMASS = 1.0
      WRITE(6,*) 'Number of divisions per 360 deg, number of freqs'
      READ(5,*) NTOP, NFREQ
      IF(NTOP.GT.ntx) THEN  ! We can't have  more than 11
        NTOP = ntx
        WRITE(6,*) 'Reset ntop =', ntx
      END IF
      IF(NFREQ.GT.(NTOP-1)/2) THEN
        NFREQ = (NTOP-1)/2
        WRITE(6,*) 'Reset nfreq =', NFREQ
      END IF
!      write(6,*) ' Samples per angle', ntop, '  Max multiplier', nfreq  

C     Store trig functions   
      DEL = TP / NTOP     
      DO  K = -9*NTOP, 9*NTOP
            karg = mod(K,ntop) 
            S(K) = DSIN(karg*DEL)
            C(K) = DCOS(karg*DEL)
!            print*, 'K=' , K , 'karg=', karg, 'C(k) =', C(k)
      end do   
      
      iau = 0
      if(iau.eq.1) then
        req = 6378.14D0 		!IAU 1976
        obl = 84381.448D0 / radsec	!IAU 1976  
        emrat = 81.3006808D0 	!IAU 1976
        semrat = 328900.507D0 	!IAU 1976
        au = 149597870.15D0     !IAU 1976
        cmabyc = 0.0032739935D0	!IAU nutation paper
        write(6,*) ' Using IAU 1976 constants'
      else
c        req = 6378.1362D0 	!updated
c        obl = 84381.409D0 / radsec	!DE 245
c        emrat = 81.300590D0	!DE 245
c        semrat = 328900.560D0	!DE 245 	
c        au = 149597870.7D0      !AU DE 245
c        cmabyc = 0.0032737634D0	!1994 AJ paper
        req = 6378.1365D0       !updated to IAG SC3/IERS 1996
        obl = 84381.4062D0 / radsec      !DE403
        emrat = 81.300585D0     !DE 403
        semrat = 328900.560D0   !DE 403
        au = 149597870.691D0    !AU DE 403
        cmabyc = 0.0032737804D0 !to give IAU psi rate - 3.0 mas/yr
        write(6,*) ' Using updated constants'
      end if
      abyc = 1 - cmabyc
      serat = semrat * (emrat+1.0D0) / emrat 
      tmrat = 1.0 / (emrat+1.0D0)
      asau = 1.0000010178D0 !Simon et al 1994
      as = asau * au
      wzrat = 1.002737812D0	!sidereal earth spin using UT sec
      cuts = 2. * 86400. * serat * (req/as)**3 / 3. 
      cutm = 2. * 86400. * req**3 / ( 3. * emrat )
      cnutm = 3. * radsec * Gauss**2 * au**3 * cmabyc * tmrat / 
     c      ( semrat * wzrat * tp)	!using km
      cnuts = 3 * radsec * gauss**2 * cmabyc / (tp*wzrat)	!using au
      smratio = serat*emrat*(384399.014d0/as)**3	!sun/moon ratio M/a3
      ej2 = 1082.6256d-6	!J2 GEM T3S
      ej3 = -2.5322d-6		!J3 GEM T3S
      ej4 = -1.61653d-6		!J4 GEM T3S
      reqm2 = 1738*1738		!IAU lunar radius
      tj2 = 204.0d-6		!Science paper lunar J2
      t22 = 22.50d-6		!Science paper lunar C22
      si = dsin(5553.6d0/radsec)
      ci = dsqrt(1-si*si)
c        !         !         !         !         !         !         !
c     solar quantities
      es = 0.01670862D0            !solar eccentricity  
      es2 = es * es 
      es3 = es2 * es 
      es4 = es2 * es2
      rcof0 = 1 + es2 / 2
      rcof1 = 3*es3/8 - es
      rcof2 = es4/3 - es2/2
      rcof3 = -3*es3 / 8
      rcof4 = -es4 / 3
      fcof1 = 2*es - es3 / 4
      fcof2 = 5*es2/4 - 11*es4/24
      fcof3 = 13*es3/12
      fcof4 = 103*es4 / 96
      am = 385000.52899D0    !lunar mean distance, ELP 2000-85 used DE200 masses
      am = am * (328900.55D0/semrat)**(1./3.)	!scaling to constant mean motion
      SEPS = DSIN(obl) 
      CEPS = DCOS(obl)
      seps2 = seps*seps
c     rates are ELP 2000 values from fit to DE200
      ratlp =  .002737778560D0      !solar mean anomaly rate 
      ratl  =  .036291647093D0      !lunar mean anomaly rate 
      ratF  =  .036748195112D0      !lunar argument of latitude
      ratD  =  .033863191993D0      !moon-sun elongation rate
      ratnd = -.0001470937854D0     !node rate wrt moving equinox
c      rats = .0027379093        !solar mean longitude rate??
!      write(6,40) emrat, semrat, serat  
!   40 format( ' mass ratios', f11.6, 2f12.3 )  
!      write(6,45) req, as, am  
!   45 format( ' earth radius', f11.5, '  distances', f17.6, f14.6 )
c      write(6,*) ' (C-A)/C', cmabyc, obl*radsec
C     
C     Zero out arrays
      DO  I = in, ix
      fn(i) = 0
      DO  jnd = 0, ndx
      DO  jl = -NFREQ, NFREQ
      DO  jlp = -NFREQ, NFREQ
      DO  jF = -NFREQ, NFREQ
      DO  jD = -NFREQ, NFREQ
      CORC(I,jl,jlp,jF,jD,jnd) = 0
      CORS(I,jl,jlp,jF,jD,jnd) = 0
      !Hugo: useless
      !COfC(I,jl,jlp,jF,jD,jnd) = 0
      !COfS(I,jl,jlp,jF,jD,jnd) = 0
      end do 
      end do 
      end do 
      end do 
      end do 
      end do 


c     set flags to control effects
      print *, 'control flags:'
      ifig = 0	!output nutations to figure axis
      ica = 1	!constant adjustment
      ij2 = 1	!J2 orbit perturbations
      ipt = 1	!planetary tilt
      ibc = 1	!barycentric terms in heliocentric orbit
      ipl = 0	!planetary terms at annual, semiannual,...(mean solar dist only)
      irl = 1	!relativity (isotropic)
      i34 = 1	!J3 and J4 terms
      ide2 = 0	!second order in differential equations
      inut = 1  !nutations acting back at 2nd and higher order
      iff = 1	!figure-figure: earth J2 x triaxial moon
      ibdl = 0	!turns on BdL equinox definition (only moon implemented)
      write(6,80) ifig, ica, inut, ide2, ij2, ipt, ibc, ipl, irl, i34,
     1 		iff, ibdl
   80 format( ' fig, ca, nut, de2, j2, pt, bc, pl, rl, J34, ff, BdL', 
     c		12i3 )

c     constant correction to solar distance from const part of radial force
      rsc = -ibc*5.65d-8 - ipl*0.710d-6 + irl*2.96d-8
c        !         !         !         !         !         !         !
      sumr = 0
      sumrin = 0
      AMP2X = 0.0
      do 1200 l = 1, ntop      !lunar mean anomaly 
      rml = -20905.3550D0*c(l) - 569.9251*c(2*l) - 23.2104*c(3*l) 
     a        - 1.1169*c(4*l) - 0.0589*c(5*l)
!      print*, 'l=',l, 'c(l) =', c(l), 'rml=', rml
      dlnl = 22639.5858D0*s(l) + 769.0257*s(2*l) + 36.1238*s(3*l) 
     a      + 1.9337*s(4*l) + 0.1110*s(5*l)
      taul = 64.2 - 16.80*s(l) - 0.44*s(2*l)	!offset from DE403
      rhol = - 99.02*c(l) - 0.38*c(2*l)
      sigil = -101.33*s(l) - 0.89*s(2*l)
      do 1150 mD = 1, ntop     !lunar D (elongation from sun) 
      rmd = rml -2955.9676D0*c(2*mD) -(3699.1109D0+ica*.0504)*c(2*mD-l) 
     a      + 246.1585*c(2*mD-2*l) - 170.7331*c(2*mD+l) 
     b      + 108.743*c(mD) - 34.783*c(4*mD-l) 
     c      - 21.636*c(4*mD-2*l) + 14.403*c(2*mD-3*l) 
     d      - 11.650*c(4*mD) - 10.445*c(2*mD+2*l) 
     e      - 8.379*c(mD-l) + 6.322*c(mD+l) + 3.258*c(3*mD-l) 
     f      - 1.739*c(mD-2*l) - 1.423*c(4*mD+l) - 1.419*c(3*mD) 
     g      + 0.8624*c(3*mD-2*l) + 0.7785*c(2*mD-4*l) 
     h      - 0.6697*c(2*mD+3*l) - 0.5142*c(4*mD-3*l)
     i      - 0.4225*c(6*mD-2*l) + 0.3785*c(mD+2*l)
     j      - 0.2866*c(6*mD-l) 
     k      - 0.1832*c(6*mD-3*l) - 0.0994*c(mD-3*l)
     l      - 0.0484*c(3*mD-3*l)
      dlnd = dlnl + (2369.9139D0+ica*0.0158)*s(2*mD) 
     a       + (4586.4383D0+ica*0.0593)*s(2*mD-l) 
     b       + 211.656*s(2*mD-2*l) + 191.956*s(2*mD+l) 
     c       - 124.988*s(mD) + 38.430*s(4*mD-l) + 30.773*s(4*mD-2*l) 
     d       - 18.585*s(mD-l) + 14.380*s(2*mD+2*l) + 13.899*s(4*mD) 
     e       + 13.194*s(2*mD-3*l) - 8.453*s(mD+l) - 3.210*s(3*mD-l)
     f       + 1.978*s(4*mD+l) - 1.753*s(mD-2*l) - 1.224*s(3*mD-2*l) 
     g       + 1.187*s(4*mD-3*l) + 1.060*s(2*mD+3*l) 
     h       + 0.9483*s(2*mD-4*l) - 0.5840*s(mD+2*l)
     i       + 0.5716*s(6*mD-2*l) + 0.4042*s(3*mD)
     j       + 0.3945*s(6*mD-l) + 0.2925*s(6*mD-3*l)
     k       - 0.1281*s(mD-3*l)    !selected bimonthly
      taud = taul - 9.94*s(2*mD-2*l) - 4.13*s(2*mD-l) + 3.46*s(mD-l)
     a       - 0.49*s(2*mD)
      rhod = rhol - 1.93*c(2*mD-l)
      sigid = sigil - 2.47*s(2*mD-l)
C     Loop over l', solar mean anomaly
      DO 1100 LP = 1, NTOP
      xlp = LP * DEL 
      rs = rcof0 + rcof1*c(lp) + rcof2*c(2*lp) 
     1     + rcof3*c(3*lp) + rcof4*c(4*lp)
      rs2 = rs*rs
!      if (l .eq.1 .and. lp.eq.1) then
!         print*, 'rs=',rs,  rcof1*c(lp), rcof2*c(2*lp) 
!      endif
c      rs3 = rs*rs*rs 
c      coefs = cuts / rs3 
      dfs = fcof1*s(lp) + fcof2*s(2*lp) 
     a     + fcof3*s(3*lp) + fcof4*s(4*lp)
      rmp = rmd - 204.5860*c(2*mD-lp) - 152.1377*c(2*mD-lp-l) 
     a     - 129.620*c(lp-l) + 104.755*c(lp+l) + 48.888*c(lp) 
     b     + 30.824*c(2*mD+lp) + 24.208*c(2*mD+lp-l) 
     c     - 16.675*c(mD+lp) - 12.831*c(2*mD-lp+l) 
     d     + 10.056*c(2*mD-lp-2*l) - 9.884*c(2*mD-2*lp) 
     e     - 7.003*c(lp-2*l) + 5.751*c(lp+2*l) - 4.950*c(2*mD-2*lp-l) 
     f     - 3.958*c(4*mD-lp-l) + 2.616*c(2*mD+lp+l) 
     g     + 2.354*c(2*mD+2*lp-l) - 2.117*c(2*lp-l) 
     h     - 1.897*c(4*mD-lp-2*l) - 1.571*c(4*mD-lp) 
     i     + 1.166*c(2*lp+l) + 1.066*c(2*lp) - 0.933*c(mD+lp+l) 
     j     - 0.8488*c(2*mD-lp+2*l) + 0.8512*c(mD+lp-l)   
     k     - 0.6575*c(2*mD-2*lp+l) + 0.5788*c(4*mD+lp-l)
     l     + 0.4976*c(mD-lp) + 0.4950*c(2*mD-lp-3*l) 
     m     - 0.4224*c(lp-3*l) - 0.4107*c(2*mD-3*lp)
     n     + 0.3551*c(lp+3*l) + 0.3430*c(2*mD-2*lp-2*l)    
     o     + 0.3323*c(mD+lp-2*l) - 0.2790*c(4*mD-2*lp-l)
     p     + 0.2556*c(3*mD-lp-l)
     *     + 0.2370*c(4*mD+lp-2*l) - 0.2126*c(3*mD+lp-l)
     *     + 0.1686*c(2*mD+lp-3*l) - 0.1481*c(2*mD-3*lp-l)
     *     + 0.1476*c(2*mD+2*lp) + 0.1437*c(2*mD+lp-2*l) !selected long period
     *     - 0.1362*c(2*lp-2*l) 
     *     + 0.1141*c(mD-lp-l) + 0.1100*c(mD-lp+l)
     *     - 0.1089*c(2*mD+2*lp-2*l) - 0.1077*c(3*mD+lp)
     *     - 0.0590*c(mD+lp+2*l) + 0.0507*c(2*lp+2*l)
      dlnp = dlnd - 666.4171*s(lp) + 205.4358*s(2*mD-lp-l) 
     a       + 164.729*s(2*mD-lp) - 147.321*s(lp-l) - 109.380*s(lp+l) 
     b       - 28.397*s(2*mD+lp-l) - 24.358*s(2*mD+lp) 
     c       + 17.954*s(mD+lp) + 14.530*s(2*mD-lp+l) 
     d       - 9.679*s(lp-2*l) + 8.606*s(2*mD-lp-2*l) 
     e       + 8.050*s(2*mD-2*lp) - 7.630*s(lp+2*l) 
     f       - 7.447*s(2*lp) + 7.371*s(2*mD-2*lp-l) 
     g       + 4.374*s(4*mD-lp-l) - 2.915*s(2*mD+lp+l) 
     h       + 2.732*s(4*mD-lp-2*l) - 2.568*s(2*lp-l) 
     i       - 2.521*s(2*mD+2*lp-l) + 2.489*s(2*mD+lp-2*l) 
     j       + 1.871*s(4*mD-lp) + 1.262*s(mD+lp+l) 
     k       + 1.177*s(2*mD-lp+2*l) - 1.162*s(2*lp+l) 
     l       + 1.0777*s(mD+lp-l) + 0.7517*s(2*mD-2*lp+l)
     m       - 0.6694*s(lp-3*l) - 0.6352*s(4*mD+lp-l)
     n       - 0.5569*s(mD-lp) - 0.5459*s(lp+3*l)
     o       + 0.4784*s(2*mD-lp-3*l) - 0.3576*s(4*mD+lp-2*l) 
     p       + 0.3497*s(mD+lp-2*l) + 0.3398*s(2*mD-3*lp) !selected bimonthly  
     1       + 0.3087*s(4*mD-2*lp-l)
     2       + 0.294*s(2*mD-2*lp-2*l) + 0.274*s(3*mD+lp-l) !and long period
     3       - 0.250*s(2*mD+2*lp-2*l) - 0.231*s(3*mD-lp-l) 
     4       - 0.193*s(2*lp-2*l) - 0.186*s(2*mD+2*lp) 
     *       + 0.1578*s(4*mD-2*lp-2*l) + 0.1499*s(3*mD+lp)
     5       - 0.1207*s(mD-lp+l) + 0.0921*s(mD+lp+2*l)  !and other
     *       - 0.0651*s(2*lp+2*l) + 0.0230*s(mD+lp-3*l)
     *       - 0.0217*s(4*mD+2*lp-l) + 0.0182*s(2*mD+lp-4*l)
     *       - 0.0134*s(2*mD+2*lp+l)
      psip = inut*( 0.1255*s(lp) + 0.0678*s(l) + 0.0016*s(2*lp) )
      epsp = inut*(-0.0001*c(lp) - 0.0010*c(l) )
      taup = taud + 90.70*s(lp) + 1.16*s(mD+lp-l) - 0.95*s(2*mD+lp-2*l)
     a		- 0.41*s(2*mD+2*lp-2*l)
      rhop = rhod + 0.23*c(lp)
      sigip = sigid 
      do 1050 mF = 1, ntop     !lunar argument of latitude 
      rmf = rmp + 79.661*c(l-2*mF) + 10.321*c(2*mD-2*mF) 
     a     + 8.752*c(2*mD-l-2*mF) - 4.421*c(2*l-2*mF) 
     b     + 4.131*c(2*mD+l-2*mF) - 3.148*c(2*mF) 
     c     - 0.7956*c(mD-2*mF) + 0.7740*c(2*mD-2*l+2*mF) 
     d     + 0.6571*c(2*mD-lp-2*mF) + 0.5963*c(2*mD-l+2*mF)
     e     - 0.5079*c(4*mD-2*mF) + 0.4726*c(2*mD-2*l-2*mF) 
     f     + 0.3346*c(lp-l+2*mF) + 0.3233*c(2*mD-lp-l-2*mF)
     g     - 0.3218*c(4*mD-l-2*mF) + 0.2840*c(2*mD+2*l-2*mF)
     h     - 0.2481*c(lp+l-2*mF) + 0.2094*c(2*mD-lp+l-2*mF)
     *     + 0.2010*c(3*mD-2*mF)
     *     - 0.1857*c(lp-2*mF) - 0.1580*c(lp+2*mF) 
     *     - 0.1357*c(2*mD+lp-2*mF) - 0.1033*c(l+2*mF) 
     *     - 0.0798*c(4*mD-2*l-2*mF)
     *     + 0.0606*c(mD+l-2*mF) - 0.0502*c(lp-2*l+2*mF)
     *     - 0.0423*c(mD-l-2*mF)
     *     + 0.0338*c(mD+lp-2*mF) + 0.0327*c(lp+2*l-2*mF)
     *     - 0.0247*c(mD-l+2*mF)
     e     + am 
      dltf = 18461.2387D0*s(mF) + 1010.1671*s(l+mF) + 999.6936*s(l-mF) 
     a      + 623.652*s(2*mD-mF) + 199.484*s(2*mD-l+mF) 
     b      + 166.574*s(2*mD-l-mF) + 117.261*s(2*mD+mF) 
     c      + 61.912*s(2*l+mF) + 33.357*s(2*mD+l-mF) 
     d      + 31.760*s(2*l-mF) + 29.577*s(2*mD-lp-mF) 
     e      + 15.566*s(2*mD-2*l-mF) + 15.122*s(2*mD+l+mF) 
     f      - 12.094*s(2*mD+lp-mF) +8.868*s(2*mD-lp-l+mF) 
     g      + 7.959*s(2*mD-lp+mF) + 7.435*s(2*mD-lp-l-mF) 
     h      - 6.731*s(lp-l-mF) + 6.580*s(4*mD-l-mF) 
     i      - 6.460*s(lp+mF) - 6.2963*s(3*mF) - 5.632*s(lp-l+mF) 
     j      - 5.368*s(mD+mF) - 5.311*s(lp+l+mF) 
     k      - 5.076*s(lp+l-mF) - 4.840*s(lp-mF) - 4.806*s(mD-mF) 
     l      + 3.984*s(3*l+mF) + 3.674*s(4*mD-mF) + 2.998*s(4*mD-l+mF)
     m      + 2.799*s(l-3*mF) + 2.414*s(4*mD-2*l+mF) 
     n      + 2.186*s(2*mD-3*mF) + 2.146*s(2*mD+2*l-mF) 
     o      + 1.766*s(2*mD-lp+l-mF) - 1.624*s(2*mD-2*l+mF) 
     p      + 1.581*s(3*l-mF) + 1.520*s(2*mD+2*l+mF) 
     q      + 1.516*s(2*mD-3*l-mF) - 1.318*s(2*mD+lp-l+mF) 
     r      - 1.2643*s(2*mD+lp+mF) + 1.1919*s(4*mD+mF) 
     s      + 1.135*s(2*mD-lp+l+mF) + 1.086*s(2*mD-2*lp-mF) 
     t      - 1.019*s(l+3*mF) - 0.8227*s(2*mD+lp+l-mF) 
     u      + 0.804*s(mD+lp-mF) + 0.803*s(mD+lp+mF) 
     v      - 0.793*s(lp-2*l-mF) - 0.791*s(2*mD+lp-l-mF)
     w      - 0.667*s(mD+l+mF) + 0.650*s(2*mD-lp-2*l-mF) 
     x      - 0.6388*s(lp+2*l+mF) + 0.6337*s(4*mD-2*l-mF)
     y      + 0.5958*s(4*mD-lp-l-mF) - 0.5889*s(mD+l-mF) 
     z      + 0.4734*s(4*mD+l-mF) - 0.4299*s(mD-l-mF) 
     A      + 0.4149*s(4*mD-lp-mF) + 0.3835*s(2*mD-2*lp+mF)
     B      - 0.3518*s(3*mD-mF) + 0.3388*s(4*mD-lp-l+mF)
     C      + 0.3291*s(2*mD-l-3*mF) + 0.3147*s(2*mD-2*lp-l+mF)
     D      - 0.3129*s(lp+2*l-mF) - 0.3052*s(3*mD-l-mF) 
     E      - 0.3013*s(lp-2*l+mF) - 0.2912*s(2*mD+l-3*mF)
     F      + 0.2686*s(2*mD-2*lp-l-mF) 
     G      + 0.2541*s(2*mD-3*l+mF) - 0.1719*s(4*mD+lp-l-mF)
     1      + 0.1393*s(mD-l+mF) - 0.1341*s(2*mD+2*lp-mF) !selected monthly 
     2      - 0.1304*s(2*l-3*mF) 			!and other
     3      - 0.1133*s(2*lp-l-mF) - 0.1133*s(2*mD+2*lp-l+mF)
     *      - 0.1097*s(mD-2*l-mF)
     4      - 0.1053*s(2*mD+2*lp-l-mF) + 0.1018*s(mD+lp+l+mF)
     *      + 0.0881*s(2*mD-lp-3*mF)
     5      + 0.0791*s(2*mD+lp-2*l-mF) - 0.0621*s(2*mD-lp-2*l+mF)
     *      - 0.0573*s(2*lp+mF) - 0.0559*s(mD+lp-l+mF) 
     6      - 0.0546*s(2*mD+lp-3*mF) + 0.0543*s(2*mD+lp-2*l+mF) 
     *      + 0.0347*s(mD+lp+l-mF) + 0.0249*s(2*mD-4*l+mF)
     7      - 0.0183*s(mD-lp+mF) + 0.0160*s(mD+lp-2*l-mF) 
     *      - 0.0148*s(2*mD+2*lp+mF)
     8      - 0.0126*s(2*mD+2*lp-2*l-mF)
c      slt = dsin(dlt/radsec)
c      clt = dcos(dlt/radsec)
      dlnf = dlnp - 411.5957*s(2*mF) + 55.1770*s(2*mD-2*mF) 
     a      - 45.100*s(l+2*mF) + 39.533*s(l-2*mF) 
     b      - 9.366*s(2*mD-l+2*mF) - 6.383*s(2*mD+l-2*mF)
     c      - 5.742*s(2*mD+2*mF) - 3.998*s(2*l+2*mF) 
     d      + 2.146*s(2*mD-lp-2*mF) - 1.437*s(2*mD+lp-2*mF) 
     e      - 1.373*s(2*l-2*mF) - 0.990*s(2*mD+l+2*mF) 
     f      - 0.5833*s(mD-2*mF) - 0.5606*s(2*mD-2*l-2*mF) 
     g      - 0.5357*s(2*mD-2*l+2*mF) - 0.4538*s(2*mD+2*l-2*mF) 
     h      - 0.4262*s(2*mD-lp-l+2*mF) + 0.4203*s(4*mF)
     i      + 0.4134*s(lp+2*mF) 
     *      + 0.3015*s(lp-l-2*mF) + 0.2634*s(lp+l+2*mF)
     *      + 0.2543*s(mD+2*mF) - 0.0802*s(l-4*mF)
     *      - 0.0752*s(2*mD-4*mF) + 0.0750*s(lp-2*mF)
     *      - 0.0359*s(mD+lp+2*mF) - 0.0235*s(2*mD+2*lp-2*mF)
c      rse2 = rs2 + roff2 + 2*rs*roff*clt*dcos(del*mD+dln/radsec-dfs)
c      rse3 = rse2*dsqrt(rse2) 	!Includes offset of earth from barycenter
c      coefs = cuts / rse3 
      tauf = taup + 16.77*s(2*l-2*mF) + 0.05*c(2*l-2*mF) 
     a		- 1.31*s(l-mF) - 6.70*c(l-mF) - 1.65*s(2*mD-2*mF)
     b		+ 1.06*c(mF) - 0.43*s(l-2*mF) 
      rhof = rhop - 78.95*s(mF) + 24.65*c(l-2*mF) - 10.54*c(2*mF)
     a		- 3.07*c(2*mD-2*mF) - 0.73*c(l+2*mF) - 0.72*s(l+mF)
     b		- 0.16*s(l-mF) - 0.68*c(l-mF) + 0.51*c(2*mD-l-2*mF)
      sigif = sigip + 78.90*c(mF) - 24.58*s(l-2*mF) - 10.07*s(2*mF)
     a		+ 3.00*s(2*mD-2*mF) + 1.414*c(l+mF) 
     b		+ 0.66*s(l-mF) + 0.70*c(l-mF) - 0.81*s(l+2*mF)
     c		- 0.48*s(2*mD-l-2*mF) - 0.35*c(l-3*mF)
C     Loop over node
      DO 1000 nd = 1, NTOP
c      xnd = nd * del
      Lpcap = mod(mF+nd-mD,ntop)
      Lcap = mod(mF+nd,ntop) 
c     !J2 and pl tilt
      rm = rmf - (ij2*0.4565+ipt*0.0052)*c(nd+l) + ipt*0.0575*s(nd+l)
     a     + (ij2*0.4528+ipt*0.0051)*c(nd-l) - ipt*0.0568*s(nd-l)
     b     + ij2*( -0.1069*c(nd+2*mD) + 0.0955*c(nd-2*mD) 
     c     - 0.0851*c(Lcap+mF-l) 
     d     - 0.0534*c(nd+2*mD-l) + 0.0386*c(nd-2*mD+l)
     e     + 0.0281*c(nd) - 0.0249*c(nd+2*l) + 0.0247*c(nd-2*l) )

!      if (l.eq.1 .and. mF .eq. 1 .and. mD .eq. 1 .and. lp .eq. 1) then
!         print*, 'nd=', nd, 'rm =', rm
!      endif
        
      dlt = dltf - (ij2*8.0451+ipt*(0.1757+(1-ibdl)*0.0033))*s(Lcap) 
     1      + ipt*(1.5000+(1-ibdl)*0.0372)*c(Lcap) 
     a      + (ij2*0.4559+ipt*0.0069)*s(Lcap-l) - ipt*0.0772*c(Lcap-l)
     b      - (ij2*0.4157+ipt*0.0065)*s(Lcap+l) + ipt*0.0722*c(Lcap+l)
     c      + ij2*0.3262*s(nd-mF) 
     d  + (ij2*.2985+ipt*0.0043)*s(Lcap-2*mD) - ipt*0.0481*c(Lcap-2*mD) 
     e  - (ij2*.0835+ipt*.0013)*s(Lcap+2*mD-l)+ipt*.0150*c(Lcap+2*mD-l)
     f      + ij2*( 0.0804*s(2*Lcap-mF) - 0.0464*s(Lcap+2*mD)
     g      + 0.0398*s(nd-l-mF) + 0.0175*s(Lcap-2*l) )
      dln = dlnf + (ij2*7.0631+ipt*0.0259)*s(nd) - ipt*0.2882*c(nd) 
     a      + (ij2*0.4933+ipt*0.0056)*s(nd+l) - ipt*0.0622*c(nd+l)
     b      + (ij2*0.4914+ipt*0.0055)*s(nd-l) - ipt*0.0615*c(nd-l)
     c     + (ij2*0.3606+ipt*0.0055)*s(Lcap+mF) - ipt*0.0613*c(Lcap+mF) 
     d      + ij2*( 0.0964*s(nd+2*mD)
     e      + 0.0657*s(nd-2*mD) + 0.0645*s(nd-l+2*mD) 
     f     + 0.0504*s(Lcap+mF-l) + 0.0384*s(Lcap+mF+l) - 0.0364*s(2*nd) 
     g      + 0.0340*s(nd+2*l) + 0.0328*s(nd-2*l) - 0.0149*s(nd-2*mF) )
      slt = dsin(dlt/radsec)
      clt = dcos(dlt/radsec)
      rm3 = rm*rm*rm
      rm4 = rm3 * rm
      rm5 = rm4 * rm
      roff = tmrat*rm/as		!Offset of earth from barycenter
      roff2 = roff*roff
      coefm = cutm / rm3 
      rse2 = rs2 + roff2 + 2*rs*roff*clt*dcos(del*mD+dln/radsec-dfs)
      rse3 = rse2*dsqrt(rse2) 	!Includes offset of earth from barycenter
      coefs = cuts / rse3 
c     !Nutations to figure axis and nutation accelerations
      psin = psip + inut*(-17.2806*s(nd) + 0.2090*s(2*nd)   
     1    - 1.2775*s(2*Lpcap) + 0.0125*s(2*Lpcap-nd) 
     2    + 0.0213*s(2*Lpcap-lp) - 0.0499*s(2*Lpcap+lp)
     3    - 0.2215*s(2*Lcap) - 0.0379*s(2*mF+nd) + 0.0025*s(2*mF)
     4     - 0.0296*s(2*Lcap+l) - 0.0051*s(Lcap+mF+l) )

     
      epsn = epsp + inut*( 9.2279*c(nd) - 0.0903*c(2*nd) 
     1    + 0.5533*c(2*Lpcap) - 0.0066*c(2*Lpcap-nd) 
     2    - 0.0092*c(2*Lpcap-lp) + 0.0216*c(2*Lpcap+lp) 
     3    + 0.0949*c(2*Lcap) + 0.0194*c(2*mF+nd) - 0.0001*c(2*mF)
     4    + 0.0126*c(2*Lcap+l) + 0.0026*c(Lcap+mF+l) )
      psiacc =   4*(ratF+ratnd)**2 * 0.2215*s(2*Lcap) 
     a         + (2*ratF+ratnd)**2 * 0.0379*s(2*mF+nd)
     b  + (2*ratF+2*ratnd+ratl)**2 * 0.0296*s(2*Lcap+l)
     c    + 4*(ratF+ratnd-ratD)**2 * 1.2775*s(2*Lpcap)
      epsacc = - 4*(ratF+ratnd)**2 * 0.0949*c(2*Lcap) 
     a         - (2*ratF+ratnd)**2 * 0.0194*c(2*mF+nd)
     b  - (2*ratF+2*ratnd+ratl)**2 * 0.0126*c(2*Lcap+l)
     c    - 4*(ratF+ratnd-ratD)**2 * 0.5533*c(2*Lpcap)
      psiacc = ide2*tp2*psiacc	!accel in "/d2
      epsacc = ide2*tp2*epsacc
      seps = dsin(obl+epsn/radsec)
      ceps = dcos(obl+epsn/radsec)
      c2bys = (1.-2*seps*seps) / seps
      tln = del * Lcap + ( dln + psin ) / radsec 
      sdecm = ceps * slt + seps * clt * dsin(tln) 
      p2m = 1.5*sdecm*sdecm - 0.5
      tau = tauf + 7.79*s(nd) - 0.65*c(nd)
      rho = rhof + 7.56*s(nd) + 9.04*c(nd)
      sigi = sigif - 9.05*s(nd) + 7.57*c(nd)
      psim = del * nd + sigi / 5553.6
      thm = ( 5553.63 + rho ) / radsec
      phim = del*mF + pi + tau / radsec - sigi / 5553.6
      ux = clt*dcos(tln)	!ecliptic coordinates wrt eqnx of date
      uy = clt*dsin(tln)
      uz = slt
      u1 = ux                   !equatorial coordinates moon wrt eqnx of date

  
      u2 = uy*ceps - uz*seps
      u3 = uy*seps + uz*ceps
      am3 = 384399.014D0**3
      abyr3 = am3 / rm3
      sln = del * Lpcap + dfs + psin / radsec
      sdecs = seps * dsin(sln)
c      p2s = 1.5*sdecs*sdecs - 0.5
      zse = rs*sdecs + roff*sdecm     !Includes offset of earth from barycenter
      p2s = 1.5*zse*zse/rse2 - 0.5
      ztide = coefs * p2s + coefm * p2m 
      zbc = ibc*(asau*rs+rsc)* 9.25d-8 * s(Lpcap-nd)	!barycentric z corr
      xes = (asau*rs+rsc)*dcos(sln) + (tmrat*rm/au)*ux !earth-sun vector, ecl 
      yes = (asau*rs+rsc)*dsin(sln) + (tmrat*rm/au)*uy
      zes = (tmrat*rm/au)*uz - zbc
      res2 = xes*xes + yes*yes + zes*zes
      res4 = res2 * res2
      res = dsqrt(res2)
      res3 = res2*res
      res5 = res4*res
      abyrs3 = 0
      isun = 1
      if(isun.eq.1) then
        us1 = xes / res                 !equatorial coordinates sun
        us2 = ( yes*ceps - zes*seps ) / res
        us3 = ( yes*seps + zes*ceps ) / res
        abyrs3 = (asau/res)**3
      end if
      fn(1) = u1
      fn(2) = u2
      fn(3) = u3
      fn(4) = u1*u1*abyr3 + smratio*abyrs3*us1*us1
      fn(5) = u1*u2*abyr3 + smratio*abyrs3*us1*us2
      fn(6) = u1*u3*abyr3 + smratio*abyrs3*us1*us3
      fn(7) = u2*u2*abyr3 + smratio*abyrs3*us2*us2
      fn(8) = u2*u3*abyr3 + smratio*abyrs3*us2*us3
      fn(9) = u3*u3*abyr3 + smratio*abyrs3*us3*us3
c      fn(1) = u1*u1 + u2*u2 + u3*u3	!special test
c      fn(2) = abyr3			!special

!      if (l.eq.1  .and. mD .eq. 1 .and. lp .eq. 1) then
!         print*, 'nd=', nd,'fn3', fn(4)
!      endif 
C     FOURIER TERMS SUMMED
c        !         !         !         !         !         !         !  
      DO  jnd = 0, ndx
            DO  jl  = -NFREQ, NFREQ
                  DO  jlp = -NFREQ, NFREQ
                        DO  jF  = -NFREQ, NFREQ
                              DO  jD  = -NFREQ, NFREQ
                      KARG = MOD(jl*l+jlp*lp+jF*mF+jD*mD+jnd*nd,NTOP)
                                    DO  I = in, ix
      CORC(I,jl,jlp,jF,jD,jnd) = CORC(I,jl,jlp,jF,jD,jnd) + 
     c     C(KARG) * fn(i)
      CORS(I,jl,jlp,jF,jD,jnd) = CORS(I,jl,jlp,jF,jD,jnd) + 
     c     S(KARG) * fn(i)
c      if (jnd .eq.0 .and. jl .eq.0 .and. jlp .eq.0 .and.
c     &     jF .eq.0 .and. jD .eq.0) then
c         print*, 'i',I ,' CORC0',CORC(I,jl,jlp,jF,jD,jnd)
c       endif
c      if (l.eq.1 .and. mF .eq. 1 .and. mD .eq. 1 .and. lp .eq. 1) then
c           print*, 'fn3', fn(4), 'CORC000 =',CORC(I,jl,jlp,jF,jD,jnd) 
c        endif 

! Hugo: The do loop close from the last opened to the first 
      end do 
      end do 
      end do 
      end do 
      end do 
      end do 
      if (l.eq.NTOP .and. mD .eq. NTOP
     &     .and. lp .eq. NTOP) then
!         print*, 'fn3', fn(4), 'nd =', nd , 'CKARG=', C(KARG),
!     &        'CORC0000 =',CORC(in,0,0,0,0,0) 
        endif 
       

     
      sumr = sumr + rm
      sumrin = sumrin + 1/rm

 1000 CONTINUE
 1050 continue
 1100 CONTINUE
 1150 continue
 1200 continue 
!      write(6,*) ' lunar coefs r>0.25 km, long>0.4", lat>0.3"  '
!      write(6,*) ' selected long period r>0.1 km', 
!     1           ' semimonthly long>0.1, monthly lat>0.02'
!      write(6,*) ' includes nutations>.03",  plus J2 and planetary tilt'
!      write(6,*) ' physical librations >0.4" '
c      write(6,*) ' last roff', roff

C     Normalize coeficients
      NTOP2 = NTOP * NTOP
      ntop5 = ntop2 * ntop2 * ntop 
      TNT = 2.0 / NTOP5
!      print*, 'CORC0 prenorm', CORC(4,0,0,0,0,0)
      DO 1300 I = in, ix
            DO 1280 jnd = 0, ndx
                  DO  jl  = -NFREQ, NFREQ
                        DO  jlp = -NFREQ, NFREQ
                              DO  jF  = -NFREQ, NFREQ
                                    DO  jD  = -NFREQ, NFREQ
      CORC(I,jl,jlp,jF,jD,jnd) = CORC(I,jl,jlp,jF,jD,jnd) * TNT
      CORS(I,jl,jlp,jF,jD,jnd) = CORS(I,jl,jlp,jF,jD,jnd) * TNT

      end do 
      end do
      end do 
      end do 
! 1270 CONTINUE
 1280 CONTINUE
!       print*, 'CORC0 postnorm', CORC(4,0,0,0,0,0)
      CORC(I,0,0,0,0,0) = CORC(I,0,0,0,0,0) / 2.
 1300 CONTINUE
!      print*, 'CORC0 postpostnorm', CORC(4,0,0,0,0,0)
!      write(6,*) ' mean lunar r and 1/<1/r> ', sumr/ntop5, ntop5/sumrin

      go to 1610
C     Integrate terms.
      SEPS = DSIN(obl) 
      CEPS = DCOS(obl)

 !Hugo: useless
!       DO  jnd = 0, ndx
!             DO  jl  = -NFREQ, NFREQ 
!                   DO  jlp = -NFREQ, NFREQ 
!                         DO  jF  = -NFREQ, NFREQ 
!                               DO  jD  = -NFREQ, NFREQ 
!       IF( (jnd.eq.0) .and. (jl.eq.0) .and. (jlp.eq.0) .and. (jF.eq.0) 
!      c    .and. (jD.eq.0) ) GO TO 1600

!  
!       FR = ( jnd*ratnd + jl*ratl + jlp*ratlp + jF*ratF + jD*ratD )
!       cop = ifig * abyc * fr / wzrat	!factor for Oppolzer L to fig 
!       fr = tp * fr
!       omcop2 = 1 - cop*cop

!       end do 
!       end do 
!       end do 
!       end do
!       end do
!  1600 continue 


c      write(6,*) jnd, ratnd, jlp, ratlp, fr 
c      DO 1590 I = in, ix
!Hugo: useless
!       COFS(1,jl,jlp,jF,jD,jnd) =  CORC(1,jl,jlp,jF,jD,jnd) / fr
!       COFC(1,jl,jlp,jF,jD,jnd) = -CORS(1,jl,jlp,jF,jD,jnd) / fr
!       COFS(2,jl,jlp,jF,jD,jnd) = ( CORC(2,jl,jlp,jF,jD,jnd) 
!      a        + (cop/seps)*CORS(3,jl,jlp,jF,jD,jnd) )/ ( fr * omcop2 ) 
!       COFC(2,jl,jlp,jF,jD,jnd) = (-CORS(2,jl,jlp,jF,jD,jnd) 
!      a        + (cop/seps)*CORC(3,jl,jlp,jF,jD,jnd) )/ ( fr * omcop2 )
!       COFS(3,jl,jlp,jF,jD,jnd) = ( CORC(3,jl,jlp,jF,jD,jnd) 
!      a         - cop*seps*CORS(2,jl,jlp,jF,jD,jnd) )/ ( fr * omcop2 ) 
!       COFC(3,jl,jlp,jF,jD,jnd) = -( CORS(3,jl,jlp,jF,jD,jnd) 
!      a         + cop*seps*CORC(2,jl,jlp,jF,jD,jnd) )/ ( fr * omcop2 )

c 1590 CONTINUE
c      AMP2 = COFC(6,J,JP)**2 + COFS(6,J,JP)**2
c      IF( AMP2 .GT. AMP2X ) AMP2X = AMP2
  
 1610 continue

C     WRITE OUT TERMS
c$$$      if( ix .eq. 3 ) then	!for three Us !Hugo: useless for us 
c$$$        WRITE(6,1620) 
c$$$ 1620   format( ' ', 5x, 'l', 2x, 2hl', 1x, 'F', 2x, 'D', 1x, 'node', 
c$$$     a        5x, ' U1', 10x, 'U2', 10x, 'U3', 7x, 'period', 2x, 
c$$$     b        'L', 2x, 'l', 1x, 'nod', 1x, 2hL', 1x, 2hl' ) 
c$$$        WRITE(6,1630) (1.d6*CORC(I,0,0,0,0,0), I=in,ix)
c$$$ 1630   FORMAT( ' Cons 0  0  0  0  0', 3f12.1 )
      if( in .eq. 4 ) then 	!for six UU(a/r)3  ! previously elif, but removed previous condition
        write(6,1640) 
 1640   format( ' ', 5x, 'l', 2x, 2hl, 1x, 'F', 2x, 'D', 1x, 'node', 
     a        4x, 'U11', 5x, 'U12', 5x, 'U13', 6x, 'U22', 6x, 'U23', 
     b		5x, 'U33', 5x, 'period' ) 
        WRITE(6,1650) (1.d6*CORC(I,0,0,0,0,0), I=in,ix)
 1650   FORMAT( ' Cons 0  0  0  0  0', f9.1, 2f8.1, 2f9.1, f8.1 )
      end if
      icterms = 0 
      sqnoise = 0
      topnoise = 0 
      btmnoise = 0 
      DO  jnd = 0, ndx
            DO  jl  = -nfreq, nfreq 
                  DO  jlp = -nfreq, nfreq 
                        DO  jF  = -nfreq, nfreq 
                              DO  jD  = -nfreq, nfreq 
      IF( (jnd.eq.0) .and. (jl.eq.0) .and. (jlp.eq.0) .and. (jF.eq.0) 
     c    .and. (jD.eq.0) ) GO TO 1750
c      IF( (jnd.EQ.0) .AND. (jlp.EQ.0) ) GO TO 1750
      PER = 1.0 / (jnd*ratnd+jl*ratl+jlp*ratlp+jF*ratF+jD*ratD) ! Period of the component  = 1/ frequency 
      if( (jnd.eq.0) .and. (per.lt.0) ) go to 1750 
      prtlim = 50.0e-6
      if( (abs(cors(in,jl,jlp,jF,jD,jnd)) .ge. prtlim ) .or. 
     a    (abs(cors(in+1,jl,jlp,jF,jD,jnd)) .ge. prtlim ) .or. 
     b    (abs(corc(in+2,jl,jlp,jF,jD,jnd)) .ge. prtlim ) .or.
     c    (abs(corc(in,jl,jlp,jF,jD,jnd)) .ge. prtlim ) .or. 
     a    (abs(corc(in+1,jl,jlp,jF,jD,jnd)) .ge. prtlim ) .or. 
     b    (abs(cors(in+2,jl,jlp,jF,jD,jnd)) .ge. prtlim )  ) then
        icterms = icterms + 1 
        !Hugo: useless variables
        !jcapL = jD + jF 
        !jcapLp = -jD 
        !jn = jnd - jF
        if(in.eq.1) then ! Hugo: useless because in==4
!       WRITE(6,1670) jl, jlp, jF, jD, jnd, 1.d6*corc(1,jl,jlp,jF,jD,jnd), 
!      a      (1.d6*cors(i,jl,jlp,jF,jD,jnd),I=2,3), PER, jcapL, jl, jn, 
!      b     jcapLp, jlp
!       WRITE(6,1680) jl, jlp, jF, jD, jnd, 1.d6*cors(1,jl,jlp,jF,jD,jnd), 
!      c      (1.d6*corc(i,jl,jlp,jF,jD,jnd),I=2,3), per
!  1670 FORMAT( ' in ', 5I3,  3F12.1, F11.3, 5I3 )
!  1680 FORMAT( ' out', 5I3,  3F12.1, F11.3 )
        else if(in.eq.4) then
        !Hugo: we can comment semid and diurn which are not used 
!        semid=-(corc(4,jl,jlp,jF,jD,jnd)-corc(7,jl,jlp,jF,jD,jnd))**2 /8
!     c		- cors(5,jl,jlp,jF,jD,jnd)**2 /2	!semidiurnal rot accel
!        diurn= -( cors(6,jl,jlp,jF,jD,jnd)**2 	!diurnal accel
!     c		+ corc(8,jl,jlp,jF,jD,jnd)**2 ) / 4

c        if((abs(semid).lt.prtlim).and.(abs(diurn).lt.prtlim)) go to 1750
c      WRITE(6,1710) jl, jlp, jF, jD, jnd, 1.d6*semid, 1.d6*diurn, 
c     a			0.0, 0.0, 0.0, 0.0, per
      WRITE(6,1710) jl, jlp, jF, jD, jnd,
     c  1.d6*corc(4,jl,jlp,jF,jD,jnd), !U11
     c      (1.d6*cors(i,jl,jlp,jF,jD,jnd),i=in+1,in+2), !U12, U13 
     c	    (1.d6*corc(i,jl,jlp,jF,jD,jnd),i=in+3,ix), ! U22,U23,U33
     c  PER ! Period 

		!, jcapL, jl, jn, jcapLp, jlp
c       WRITE(6,1720) jl, jlp, jF, jD, jnd,1.d6*cors(4,jl,jlp,jF,jD,jnd),   !Hugo: cos instead of sin and vice-versa
c     c (1.d6*corc(i,jl,jlp,jF,jD,jnd),I=5,6), 
c     c     (1.d6*cors(i,jl,jlp,jF,jD,jnd),I=in+3,ix), PER
 1710 FORMAT( ' in ', 5I3, f9.1, 2F8.1, 2f9.1, f8.1, F10.1 )
c 1720 FORMAT( ' out', 5I3, f9.4, 2F8.4, 2f9.4, f8.4, F10.3 )
        end if
c        !         !         !         !         !         !         !
        sqnoise = sqnoise + cors(in,jl,jlp,jF,jD,jnd)**2 
        if(cors(in,jl,jlp,jF,jD,jnd).gt.topnoise) topnoise = 
     c   cors(in,jl,jlp,jF,jD,jnd)
        if(cors(in,jl,jlp,jF,jD,jnd).lt.btmnoise) btmnoise = 
     c   cors(in,jl,jlp,jF,jD,jnd)
      end if

 1750 continue
      end do 
      end do
      end do
      end do
      end do
 

      write(6,*) ' Number of terms ', icterms 
      write(6,*) ' RMS noise in U1 sin', sqrt(sqnoise/icterms) 
      write(6,*) ' Max and min noise', topnoise, btmnoise 
 2500 END   
