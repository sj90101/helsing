c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c        this is the end of the debugging code and the beginning 
c        of the actual SVD routine
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c       This file contains a several specialized subroutines for the
c       construction of singular value decompositions (or rather, of
c       left singular vectors) of families of functions.  The file
c       contains 2 user-callable subroutines: svcmb and svcmb2.  The
c       following is a brief description of these subroutines.
c
c   svcmb - computes the singular values and the left singular functions
c       of the products of two sets of user-specified functions, where
c       the rank of the first collection is much smaller than the number
c       of functions. It returns to the user nested Legendre expansions
c       for all of the singular functions with corresponding singular
c       values larger than eps.
c
c   svcmb2 - computes the singular values and the left singular functions
c       of the products of two sets of user-specified functions, where
c       the ranks of BOTH collections are much smaller than the number
c       of functions. It returns to the user nested Legendre expansions
c       for all of the singular functions with corresponding singular
c       values larger than eps.
c
c       Once either of these subroutines has been called, any one of the
c       obtained singular functions (together with its derivative) can
c       be evaluated by a call to the subroutines svbld_nesteva,
c       svbld_nestev2, and svbld_nestem (see svbld).
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c
        subroutine svcmb(ier,a,b,k,funsing,par1,par2,
     1      nsings,funpol,npols,funwht,ifsvd,eps,rlams,lrlams,w,lw,
     2      ncols,nn,rints,lused,keep)
        implicit real *8 (a-h,o-z)
        dimension rlams(1),w(1),par1(1),par2(1),
     1      rints(1)
c
c       This subroutine constructs the singular values and left singular
c       functions of a set of user-specified functions of the form
c
c          \phi_i(x) * \chi_j(x),    i=1,...,nsings,  j=1,...,npols    (1)
c
c       on the interval [a,b], where the rank of the collection of
c       functions {\phi_1,\phi_2,...,\phi_nsings} is much smaller than
c       nsings. The functions {\phi_i} are provided by the user through
c       the subroutine funsing (see below) and the functions {\chi_j}
c       are provided by the user through the subroutine funpol (see
c       below).  The subroutine first constructs the SVD of the
c       collection of functions {\phi_i}, then it multiplies the
c       obtained singular vectors (scaled by the corresponding singular
c       values) by the functions {\chi_j}, and finally it constructs the
c       SVD of the collection of products. When the rank of the
c       collection {\phi_i} is much smaller than nsings, this subroutine
c       will be significantly faster than the subroutine svbld (see)
c       applied directly to the collection of functions (1) above.
c
c       The first ncols left singular functions are returned to the user
c       in the form of nested Legendre expansions; all singular
c       functions of index greater than ncols will have corresponding
c       singular values less than eps (specified by the user). The
c       singular value decomposition is computed is the sense of
c       L^2([a,b];w(x)dx), where w(x) is the user-specified weight
c       function provided by the subroutine funwht (see below).  Once
c       this subroutine has been called, any one of the obtained
c       singular functions (together with its derivative) can be
c       evaluated by a call to the subroutines svbld_nesteva,
c       svbld_nestev2, and svbld_nestem (see svbld).
c
c                       Input parameters:
c
c  a,b - the ends of the interval to be subdivided
c  k - the number of Gaussian nodes on each subinterval; must be .le. 300
c  funsing - the user-supplied subroutine evaluating the functions
c       \phi_1,\phi_2,...,\phi_{nsings} in (1) above. The calling
c       sequence of funsing must be:
c
c           funsing(x,i,par1,par2,f),
c  
c       where x is the input argument where the function is to be
c       evaluated, i is the sequence number of function, f (output) is
c       the value of the i-th function at the point x, and par1 and par2
c       are input parameters, carrying whatever information funsing
c       might need.
c
c  par1,par2 - whatever the user-supplied subroutine funsing needs
c  nsings - the number of functions in the collection {\phi_i} in (1) above
c  funpol - the user-supplied subroutine evaluating the functions 
c       \chi_1,\chi_2,...,\chi_{npols} in (1) above. The calling
c       sequence of funpol must be:
c
c           funpol(x,i,f),
c  
c       where x is the input argument where the function is to be
c       evaluated, i is the sequence number of function, and f (output)
c       is the value of the i-th function at the point x. Please note
c       that funpol is different from funsing in that it does not have
c       any additional parameters that can be used to pass auxiliary
c       information.
c
c  npols - the number of functions in the collection {\chi_j} in (1) above
c  funwht - a user-supplied weight function. The calling sequence must be:
c
c           funwht(x,val),
c  
c       where x is the input argument where the function is to be
c       evaluated, and val (output) is the value at the point x.
c
c  ifsvd - an integer parameter telling the subroutine whether it
c       should return to the user the true singular functions, or the QR-
c       functions. Setting ifsvd=1 will cause the subroutine to return
c       the SVD. Setting ifsvd=0 will cause the return of QR-functions.
c       The latter option is sometimes slightly less expensive, and
c       sometimes drastically less expensive.
c  eps - the accuracy to which the Legendre expansion must represent 
c       the user-supplied function (in the L^2 sense) for the subroutine
c       to decide that the representation is accurate
c  lrlams - the length of the arrays rlams and rints, which the
c      subroutine will use to return the singular values of the matrix
c      and the integrals of the singular functions, respectively. This
c      parameter is used by the subroutine to bomb if the number of
c      singular values that are greater than eps turns out to be greater
c      than the length of the arrays rlams.
c  lw - the length of the user-provided array w. Its required length
c      depends on a large number of factors, including how many Legendre
c      polynomials are required to represent the user-supplied functions
c      and how many singular values are greater than eps - in any case
c      it should be large.  If its length is insufficient, ier is set to
c      16, and the execution of the subroutine is terminated (see ier
c      below).
c
c                       Output parameters:
c
c  ier - error return code;
c          ier=0 means a normal return
c          ier=16 means that the amount of space in the user-provided 
c                 array w (given by the parameter lw) is insufficient.
c          ier=32 means that the amount of space in the array rlams 
c                 is insufficient.
c  rlams - If ifsvd=1 (see above), the singular values of the matrix of
c      functions given by (1) above. If ifsvd=0 (see above), the weights
c      in the QR-decomposition of the matrix of functions given by (1)
c      above.
c  w - the first keep elements (see below) of array w contain - among
c      other things - the coefficients of the nested Legendre expansions
c      of the first ncols singular functions (or QR-functions). The
c      expansions stored in this array can be evaluated using the
c      functions svbld_nesteva, svbld_nestev2, and svbld_nestem (see
c      svbld).
c
c        NOTE: The first keep elements (see below) of array w should not
c              be changed between the call to this subroutine and
c              subsequent calls to the subroutines svbld_nesteva,
c              svbld_nestev2, and svbld_nestem (see svbld).
c     
c  ncols - If ifsvd=1 (see above), the number of left singular functions
c      in the SVD of the matrix of functions given by (1) above, whose
c      corresponding singular values are greater than eps (see above).
c      If ifsvd=0 (see above), the number of QR-functions in the
c      QR-decomposition of the matrix of functions given by (1) above,
c      whose corresponding weights are greater than eps (see above). 
c  nn - the number of subintervals in the nested discretization of
c      the interval [a,b].  
c  rints - an array of length ncols containing the integrals of the
c      first ncols singular functions of the operator.
c  lused - the largest piece of the array w used by the subroutine at
c      any time during the execution. Please note that the elements of
c      the array w are not used strictly in order (there may be large
c      intervening blocks of unused elements), so the size of lused may
c      depend on lw (see above).
c  keep - the number of elements in the array w that should be left 
c      untouched between calls to the subroutines svbld_nesteva,
c      svbld_nestev2, and svbld_nestem (see).
c
c                       Work arrays:
c
c  w - treated by the subroutine as both output parameter and a work
c      array. The subroutine utilizes the first lused elements of w (see
c      above) as a work space; after that, it returns in the first keep
c      elements of w (see above) the coefficients of the nested Legendre
c      expansions first ncols singular functions of the operator - among
c      other things.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
        external funsing,funpol,funwht,
     1      svcmb_polfun,svcmb_leftfun,svcmb_whtfun


        k2=k/2
c
        ier=0
c
c        compress the first set of functions
c
        immap=1
        lmmap=20

        irlams1=immap+lmmap
        lrlams1=nsings+2
c
        irints1=irlams1+lrlams1
        lrints1=nsings+2
c
        iw1=irints1+lrints1
        lw1=lw-iw1-2

        call svbld(jer,a,b,k2,funsing,par1,par2,funwht,ifsvd,
     1      nsings,eps,w(irlams1),lrlams1,w(iw1),lw1,ncols1,nn1,
     2      w(irints1),lused,keep1)
        call prinf('after first svbld, jer=',jer,1)
        call prinf('and nn1=',nn1,1)
        call prin2('and rlams1=',w(irlams1),ncols1)

        if(jer .ne. 0) ier=16
        if(ier .ne. 0) return

        lused=iw1+lused
c     
c        ... collect garbage
c
        lrlams1=ncols1+2
        iw12=irlams1+lrlams1
c
        call svcmb_move(w(iw1),w(iw12),keep1+10)
c
        iw1=iw12
c
c        discretize the second set of functions
c
        iab2=iw1+keep1+2
        lab2=lw-iab2-2
        lab2=lab2/2

        iw2=iab2+lab2
        lw2=lw-iw2-2
c
        pinv=1
        ifcheb=0
c
        call manincon(jer,a,b,k2,svcmb_polfun,npols,funpol,par22,
     1      eps,pinv,ifcheb,w(iab2),lab2,nn2,w(iw2),lw2)
        call prinf('after manincon in svcmb, jer=',jer,1)
        call prinf('and nn2=',nn2,1)
ccc        call prin2('and ab2=',w(iab2),nn2*2)

        if(jer .ne. 0) ier=16
        if(ier .ne. 0) return
c
c        ... collect garbage
c
        lab2=nn2*2+2
c
c        recover the first set of discretizations
c
        iab1=iab2+lab2
        lab1=nn1*2+2

        call svbld_decod(w(iw1),k27,kpts17,nn17,keep17,iab17,
     1      ix17,iwhts17,icoefs17)

        call svcmb_move(w(iw1+iab17-1),w(iab1),nn1*2)
ccc        call prin2('ab1=',w(iab1),nn1*2)
c
c        merge the two discretizations
c
        iab3=iab1+lab1
        lab3=(nn1+nn2)*2+100
c
        iww=iab3+lab3
        lww=lw-iww-2
        lwwneeded=(nn1+nn2)*2+100

        if (lww .lt. lwwneeded) ier=16
        if (ier .ne. 0) return
c
        call manin_mrg(w(iab1),nn1,w(iab2),nn2,w(iab3),nn3,w(iww) )
        call prinf('after manin_mrg, nn3=',nn3,1)
ccc        call prin2('and ab3=',w(iab3),nn3*2)
c
c        ... collect garbage
c
        iab=iw1+keep1+2
        call svcmb_move(w(iab3),w(iab),nn3*2)
c
        nn=nn3
        lab=nn*2+2
c
c        figure out how many coefficients are actually used
c
        ninire=2

        iks1=iab+lab
        lks1=nn/ninire+4

        iww=iks1+lks1
        lww=lw-iww-2
        lwwneeded=2*k2**2+6*k2+32+3*nn/ninire+30

        if (lww .lt. lwwneeded) ier=16
        if (ier .ne. 0) return
c
        eps2=2*eps
c
        call manin_coefs_used(w(iab),nn,k2,svcmb_leftfun,ncols1,
     1      w(iw1),w(irlams1),eps2,pinv,ifcheb,w(iks1),kmax1,w(iww))

        call prinf('in svcmb, after manin_coefs_used for funsing,' //
     1      ' ks1=',w(iks1),nn)
        call prinf('and kmax1=',kmax1,1)
c
c        ... and do the same for the second set of functions
c
        iks2=iks1+lks1
        lks2=nn/ninire+4

        iww=iks2+lks2
        lww=lw-iww-2
        lwwneeded=2*k2**2+6*k2+32+3*nn/ninire+30

        if (lww .lt. lwwneeded) ier=16
        if (ier .ne. 0) return
c
        call manin_coefs_used(w(iab),nn,k2,svcmb_polfun,npols,funpol,
     1      par22,eps2,pinv,ifcheb,w(iks2),kmax2,w(iww))

        call prinf('in svcmb, after manin_coefs_used for funpol, ks2=',
     1      w(iks2),nn)
        call prinf('and kmax2=',kmax2,1)
ccc        call prinf('and npols=',npols,1)
c
c        ... and for the weight function
c
        iks3=iks2+lks2
        lks3=nn/ninire+4

        iww=iks3+lks3
        lww=lw-iww-2
        lwwneeded=2*k2**2+6*k2+32+3*nn/ninire+30

        if (lww .lt. lwwneeded) ier=16
        if (ier .ne. 0) return
c
        call manin_coefs_used(w(iab),nn,k2,svcmb_whtfun,1,funwht,
     1      par22,eps2,pinv,ifcheb,w(iks3),kmax3,w(iww))

        call prinf('in svcmb, after manin_coefs_used for funwht, ks3=',
     1      w(iks3),nn)
        call prinf('and kmax3=',kmax3,1)

c
c        find out how many nodes we need on each interval
c
        call svcmb_numpts(nn,w(iks1),w(iks2),w(iks3),kpts)
        call prinf('finally, kpts=',kpts,1)
ccc        kpts=kpts+10
c
c        ... collect garbage and allocate memory
c
        ix=iab+lab
        lx=kpts*nn+2
c
        iwhts=ix+lx
        lwhts=kpts*nn+2

        lwneeded=lmmap+lrlams1+keep1+lab+lx+lwhts+1000

        if(lw .lt. lwneeded) ier=16
        if(ier .ne. 0) return
c
c        construct all the nested Legendre nodes 
c
        call svcmb_nodewhts(w(iab),nn,kpts,funwht,w(ix),w(iwhts))
ccc        call prin2('x=',w(ix),nn*kpts) 
ccc        call prin2('whts=',w(iwhts),nn*kpts) 
c
c        construct the QR decompositions of the matrix of values of the
c        functions to be compressed at the nodes of the adaptive
c        discretization; also the nested Legendre expansions of the
c        first ncols such functions
c

c
c        allocate memory
c
        icoefs=iwhts+lwhts
        lcoefs=lw-icoefs-10
        lcoefs=lcoefs/2
c
        iww=icoefs+lcoefs
        lww=lw-iww-2
c
c
        call svcmb_sfuns(jer,w(ix),w(iwhts),nn,kpts,k,ncols1,
     1      w(iw1),w(irlams1),npols,funpol,eps2,w(icoefs),lcoefs,
     2      ncols,rints,rlams,lrlams,w(iww),lww,lused2,ifsvd)

        if(jer .ne. 0) ier=1
        if(jer .eq. 8) ier=16
        if(jer .eq. 32) ier=32
        if(jer .eq. 64) ier=16
        if(ier .ne. 0) return

        lused2=iww+lused2
c
        if (lused .lt. lused2) lused=lused2
c
        call prinf('at the end of svcmb, k=*',k,1)
        call prinf('and kpts=*',kpts,1)
        call prinf('and ncols=*',ncols,1)
c
        lcoefs=ncols*nn*k+2

c
c        collect garbage
c
        call prinf('before garbage collection, immap=',immap,1)
        call prinf('iab=',iab,1)
        call prinf('ix=',ix,1)
        call prinf('iwhts=',iwhts,1)
        call prinf('icoefs=',icoefs,1)

        iab7=immap+lmmap
        call svcmb_move(w(iab),w(iab7),lab)
        iab=iab7
c
        ix7=iab+lab
        call svcmb_move(w(ix),w(ix7),lx)
        ix=ix7
c
        iwhts7=ix+lx
        call svcmb_move(w(iwhts),w(iwhts7),lwhts)
        iwhts=iwhts7
c
        icoefs7=iwhts+lwhts
        call svcmb_move(w(icoefs),w(icoefs7),lcoefs)
        icoefs=icoefs7
c
        keep=icoefs+lcoefs+200

        call prinf('after garbage collection, immap=',immap,1)
        call prinf('iab=',iab,1)
        call prinf('ix=',ix,1)
        call prinf('iwhts=',iwhts,1)
        call prinf('icoefs=',icoefs,1)
        call prinf('and keep=',keep,1)

c
c        Store at the beginning of array w the map of the array w
c
        call svbld_encod(k,kpts,nn,keep,iab,ix,iwhts,icoefs,w)

        return
        end
c
c
c
c
c
        subroutine svcmb_sfuns(ier,x,whts,nn,kpts,k,ncols1,
     1      coefs1,rlams1,npols,funpol,eps,coefs,lcoefs,ncols,
     2      rints,rlams,lrlams,w,lw,lused,ifsvd)
        implicit real *8 (a-h,o-z)
        dimension w(1)
        external funpol
c
c      This subroutine constructs the singular values and left singular
c      functions of a set of user-specified functions of the form
c
c     \lambda_i * u_i(x) * \chi_j(x),  i=1,...,ncols1,  j=1,...,npols    (1)
c
c      on the interval [a,b]. The functions {u_i} are provided by the
c      user via nested Legendre expansions stored in coefs1 (see below)
c      and the functions {\chi_j} are provided by the user through the
c      subroutine funpol (see below).  This subroutine first forms the
c      matrix of products (1) above, and then constructs its SVD. It
c      returns the first ncols singular functions in the form of nested
c      Legendre expansions; all singular functions with index greater
c      than ncols will have corresponding singular values that are less
c      than eps (user-specified).
c
c                       Input parameters:
c
c  x - a nested Gaussian discretization of the interval [a,b] - more
c      specifically, the points x should be Gaussian nodes on the nn
c      subintervals (see below) of a partition of the interval [a,b],
c      with kpts points (see below) on each subinterval.  This array has
c      length kpts*nn.
c  whts - the weights associated with the discretization x. ALL WEIGHTS
c      MUST BE POSITIVE.
c  nn - the number of subintervals in the nested discretization of
c      the interval [a,b].
c  kpts - the number of Gaussian nodes on each of the nn subintervals in
c      the nested subdivision of the interval [a,b]; must be .le. 300.
c  k - the number of coefficients which will be used in the Legendre
c      expansions of the left singular functions on each of the nn
c      subintervals in the nested subdivision of the interval [a,b];
c      must be .le. 300.
c  ncols1 - the number of functions in the collection {u_i} in (1) above
c  coefs1 - the nested Legendre expansions of the functions 
c      {u_1,u_2,...,u_ncols1} in (1) above, created by a previous call
c      to svbld (see).  This array should be usable as an input to the
c      subroutines svbld_nesteva, svbld_nestev2, and svbld_nestem (see).
c  rlams1 - the vector {\lambda_1,\lambda_2,...,\lambda_ncols1} in (1) above
c
c  npols - the number of functions in the collection {\chi_j} in (1) above
c  funpol - the user-supplied subroutine evaluating the functions 
c      \chi_1,\chi_2,...,\chi_npols in (1) above. The calling sequence
c      of funpol must be:
c
c           funpol(x,i,f),
c  
c      where x is the input argument where the function is to be
c      evaluated, i is the sequence number of function, and f (output)
c      is the value of the i-th function at the point x. Please note
c      that funpol is different from funsing in that it does not have
c      any additional parameters that can be used to pass auxiliary
c      information.
c
c  eps - the accuracy to which the calculations will be performed
c  lcoefs - the length of the array coefs; used by the subroutine to
c      bomb if the length of coefs is insufficient (see ier below).
c  lrlams - the length of the arrays rlams and rints, which the
c      subroutine will use to return the singular values of the matrix
c      and the integrals of the singular functions, respectively. This
c      parameter is used by this subroutine to bomb if the number of
c      singular values that are greater than eps turns out to be greater
c      than the length of the array rlams (see ier below).
c  lw - the length of the work array w (see ier below)
c  ifsvd - an integer parameter telling the subroutine whether it
c      should return to the user the true singular functions, or the QR-
c      functions. Setting ifsvd=1 will cause the subroutine to return the
c      SVD. Setting ifsvd=0 will cause the return of QR-functions.
c
c                       Output parameters:
c
c  ier - error return code. 
c       ier=0 means a normal return
c       ier=8 means that the amount of space provided in array w is
c             insufficient
c       ier=32 means that the amount of space provided in arrays rlams 
c              and rints is insufficient
c       ier=64 means that the amount of space provided in array coefs 
c              is insufficient
c  coefs - nested Legendre expansions of the first ncols of the singular
c      functions (or, if ifsvd=0, of the QR-functions). Its available
c      length is communicated to the subroutine via the parameter lcoefs
c      (see above). Also, note that the coefficients of the nested
c      Legendre expansions occupy the first nn*k*ncols elements of the
c      array coefs.
c  ncols - If ifsvd=1 (see above), the number of left singular functions
c      in the SVD of the matrix of functions given by the subroutine fun,
c      whose corresponding singular values are greater than eps (see
c      above).  If ifsvd=0 (see above), the number of QR-functions in
c      the QR-decomposition of the matrix of functions given by the
c      subroutine fun, whose corresponding weights are greater than eps
c      (see above). 
c  rints - the integrals of the singular functions in coefs, evaluated
c      on the interval [a,b].
c  rlams - the singular values corresponding to the singular functions 
c      in coefs (or, if ifsvd=0, the weights corresponding to the QR-
c      functions).
c  lused - the maximum number of elements of the array w (see below)
c      used by the subroutine at any one time
c
c                       Work arrays:
c
c  w - must be big
c
        ier=0
c
        npts=nn*kpts
        n=nn*k
c
c
        iut=1
        lut=kpts**2+2
c
        iv=iut+lut
        lv=kpts**2+2
c
        iswhts=iv+lv
        lswhts=npts+2

        iww=iswhts+lswhts
        lww=lw-iww-2
        lwwneeded=1000

        if (lww .lt. lwwneeded) ier=8
        if (ier .ne. 0) return

        lused=iww

        call svcmb_sfuns0(ier,x,whts,npts,n,nn,kpts,k,ncols1,
     1      coefs1,rlams1,npols,funpol,eps,coefs,lcoefs,ncols,
     2      rints,rlams,lrlams,w(iut),w(iv),w(iswhts),w(iww),lww,
     3      lused2,ifsvd)

        lused=lused+lused2

        return
        end
c
c
c
c
c
        subroutine svcmb_sfuns0(ier,x,whts,npts,n,nn,kpts,k,ncols1,
     1      coefs1,rlams1,npols,funpol,eps,coefs,lcoefs,ncols,
     2      rints,rlams,lrlams,ut,v,swhts,ww,lww,lused,ifsvd)
        implicit real *8 (a-h,o-z)
        dimension x(1),whts(1),coefs(n,1),ww(npts,1),
     1      par1(1),par2(1),ut(1),v(1),xlege(2000),whtslege(2000),
     2      rints(1),rlams(1),swhts(1)
c
        external svcmb_mat,funpol
c
c      This subroutine constructs the singular values and left singular
c      functions of a set of user-specified functions of the form
c
c     \lambda_i * u_i(x) * \chi_j(x),  i=1,...,ncols1,  j=1,...,npols    (1)
c
c      on the interval [a,b]. The functions {u_i} are provided by the
c      user via nested Legendre expansions stored in coefs1 (see below)
c      and the functions {\chi_j} are provided by the user through the
c      subroutine funpol (see below).  This subroutine first forms the
c      matrix of products (1) above, and then constructs its SVD. It
c      returns the first ncols singular functions in the form of nested
c      Legendre expansions; all singular functions with index greater
c      than ncols will have corresponding singular values that are less
c      than eps (user-specified).
c
c                       Input parameters:
c
c  x - a nested Gaussian discretization of the interval [a,b] - more
c      specifically, the points x should be Gaussian nodes on the nn
c      subintervals (see below) of a partition of the interval [a,b],
c      with kpts points (see below) on each subinterval.  This array has
c      length kpts*nn.
c  whts - the weights associated with the discretization x. ALL WEIGHTS
c      MUST BE POSITIVE.
c  npts - the length of the arrays x and whts; must be equal to nn*kpts
c      (see below).
c  n - the total number of coefficients to be used in the nested 
c      Legendre expansions of the left singular functions; must be equal
c      to nn*k (see below).
c  nn - the number of subintervals in the nested discretization of
c      the interval [a,b].
c  kpts - the number of Gaussian nodes on each of the nn subintervals in
c      the nested subdivision of the interval [a,b]; must be .le. 300.
c  k - the number of coefficients which will be used in the Legendre
c      expansions of the left singular functions on each of the nn
c      subintervals in the nested subdivision of the interval [a,b];
c      must be .le. 300.
c  ncols1 - the number of functions in the collection {u_i} in (1) above
c  coefs1 - the nested Legendre expansions of the functions 
c      {u_1,u_2,...,u_ncols1} in (1) above, created by a previous call
c      to svbld (see).  This array should be usable as an input to the
c      subroutines svbld_nesteva, svbld_nestev2, and svbld_nestem (see).
c  rlams1 - the vector {\lambda_1,\lambda_2,...,\lambda_ncols1} in (1) above
c
c  npols - the number of functions in the collection {\chi_j} in (1) above
c  funpol - the user-supplied subroutine evaluating the functions 
c      \chi_1,\chi_2,...,\chi_npols in (1) above. The calling sequence
c      of funpol must be:
c
c           funpol(x,i,f),
c  
c      where x is the input argument where the function is to be
c      evaluated, i is the sequence number of function, and f (output)
c      is the value of the i-th function at the point x. Please note
c      that funpol is different from funsing in that it does not have
c      any additional parameters that can be used to pass auxiliary
c      information.
c
c  eps - the accuracy to which the calculations will be performed
c  lcoefs - the length of the array coefs; used by the subroutine to
c      bomb if the length of coefs is insufficient (see ier below).
c  lrlams - the length of the arrays rlams and rints, which the
c      subroutine will use to return the singular values of the matrix
c      and the integrals of the singular functions, respectively. This
c      parameter is used by this subroutine to bomb if the number of
c      singular values that are greater than eps turns out to be greater
c      than the length of the array rlams (see ier below).
c  lww - the length of the work array ww (see ier below)
c  ifsvd - an integer parameter telling the subroutine whether it
c      should return to the user the true singular functions, or the QR-
c      functions. Setting ifsvd=1 will cause the subroutine to return the
c      SVD. Setting ifsvd=0 will cause the return of QR-functions.
c
c                       Output parameters:
c
c  ier - error return code. 
c       ier=0 means a normal return
c       ier=8 means that the amount of space provided in array ww is
c             insufficient
c       ier=32 means that the amount of space provided in arrays rlams 
c              and rints is insufficient
c       ier=64 means that the amount of space provided in array coefs 
c              is insufficient
c  coefs - nested Legendre expansions of the first ncols of the singular
c      functions (or, if ifsvd=0, of the QR-functions). Its available
c      length is communicated to the subroutine via the parameter lcoefs
c      (see above). Also, note that the coefficients of the nested
c      Legendre expansions occupy the first nn*k*ncols elements of the
c      array coefs.
c  ncols - If ifsvd=1 (see above), the number of left singular functions
c      in the SVD of the matrix of functions given by the subroutine fun,
c      whose corresponding singular values are greater than eps (see
c      above).  If ifsvd=0 (see above), the number of QR-functions in
c      the QR-decomposition of the matrix of functions given by the
c      subroutine fun, whose corresponding weights are greater than eps
c      (see above). 
c  rints - the integrals of the singular functions in coefs, evaluated
c      on the interval [a,b].
c  rlams - the singular values corresponding to the singular functions 
c      in coefs (or, if ifsvd=0, the weights corresponding to the QR-
c      functions).
c  lused - the maximum number of elements of the array ww (see below)
c      used by the subroutine at any one time
c
c                       Work arrays:
c
c  ut,v - must be at least kpts**2+2 elements long
c  swhts - must be at least npts+2 elements long
c  ww - must be big
c

c
c        construct the square roots of weights
c
        ier=0
c
        do 1100 i=1,npts
        swhts(i)=sqrt(whts(i))         
 1100 continue
ccc        call prin2('swhts=',swhts,npts)
c
c        conduct the Gram-Schmidt procedure on the constructed functions
c
        call svcmb_matinit(npols)
c
        nfuns=ncols1*npols
        call prinf('before mvecsvd, nfuns=*',nfuns,1)
        call prinf('and ncols1=*',ncols1,1)
        call prinf('and npols=*',npols,1)
        call prinf('and npts=*',npts,1)

        call mvecsvd(jer,svcmb_mat,coefs1,rlams1,funpol,x,swhts,npts,
     1      nfuns,ifsvd,eps,ncols,rlams,lrlams,ww,lww,lused)
c
        if(jer .ne. 0) ier=1
        if(jer .eq. 8) ier=8
        if(jer .eq. 32) ier=32
        if(ier .ne. 0) return       

        if(lcoefs .lt. n*ncols+10) ier=64
        if(ier .ne. 0) return       
c
        call prin2('in svcmb_sfuns after mvecsvd, rlams=*',rlams,ncols)
c
c        compensate the vectors in ww for the multiplication by the 
c        square roots of weights; at the same time, evaluate the 
c        integrals of the QR-functions
c
        do 1800 i=1,ncols
c
        rints(i)=0
        do 1600 j=1,npts
c
        ww(j,i)=ww(j,i)/swhts(j)
c
        rints(i)=rints(i)+ww(j,i)*whts(j)
 1600 continue
 1800 continue
c
        call prin2('integrals of ww evaluated in svcmb_sfuns*',
     1      rints,ncols)
c
c        construct Legendre expansions of all QR-functions on all
c        elementary intervals
c
        itype=2
        call legeexps(itype,kpts,xlege,ut,v,whtslege)
        call svcmb_transp(ut,kpts)
c
        do 2400 i=1,ncols
        do 2200 j=1,nn
c
        jj=(j-1)*kpts+1
        kk=(j-1)*k+1

ccc        call svcmb_ma3(ut,ww(jj,i),coefs(kk,i),kpts,k)
        call svcmb_legema3(ut,ww(jj,i),coefs(kk,i),kpts,k)
c
 2200 continue
c
 2400 continue
c
        return
        end
c
c
c
c
c
        subroutine svcmb_transp(a,n)
        implicit real *8 (a-h,o-z)
        dimension a(n,n)
        
        do 1200 j=1,n
        do 1100 i=j+1,n
        temp=a(j,i)
        a(j,i)=a(i,j)
        a(i,j)=temp
 1100 continue
 1200 continue
        
        return
        end
c
c
c
c
c
        subroutine svcmb_legema3(ut,f,y,n,n1)
        implicit real *8 (a-h,o-z)
        dimension ut(n,n),f(1),y(1)
c
c       This subroutine is an accelerated and less readable version of
c       svbld_ma3 for the special case when (the transpose of) the
c       matrix ut (see below) converts the values of a function at
c       Legendre nodes to the coefficients of its Legendre expansion. It
c       is approximately TWICE as fast as the usual matrix vector
c       multiplication - it uses the even-odd symmetry of Legendre
c       polynomials.
c
c                       input parameters:
c
c  ut - the TRANSPOSE of the n*n matrix converting the  values at of a
c      polynomial of order n-1 at n Legendre nodes into the coefficients
c      of its Legendre expansion.
c  f - the values of the function at n Legendre nodes. Is destroyed by 
c      the subroutine.
c  n - the dimensionality of u (see above) and the length of f (see
c      above).
c  n1 - tells the subroutine to only compute the coefficients of the
c      Legendre polynomials of order .le. n1-1.
c
c                       output parameters:
c                       
c  y - the array of length n1 containing the coefficients of the
c      Legendre expansion of f (see above) of order n1-1. If n1 is
c      greater than n, then the coefficients corresponding to
c      polynomials of order greater than n-1 are set to zero.
c

c
c
        n2=n/2
ccc        call prinf('n=',n,1)
ccc        call prinf('n2=',n2,1)
ccc        call prinf('n1=',n1,1)

        do 1100 i=1,n2
        rodd=f(i)-f(n-i+1)
        reven=f(i)+f(n-i+1)
        f(i)=rodd
        f(n-i+1)=reven
 1100 continue
c
        isodd=n-2*n2 
c
        do 2000 i=1,min(n1,n),2
        d=0
        do 1400 j=1,n2+isodd
        d=d+ut(j,i)*f(n-j+1) 
 1400 continue
        y(i)=d
 2000 continue

        do 2400 i=2,min(n1,n),2
        d=0
        do 2200 j=1,n2
        d=d+ut(j,i)*f(j) 
 2200 continue
        y(i)=d
 2400 continue

        do 2600 i=n+1,n1
        y(i)=0
 2600 continue

        return
        end
c
c
c
c
c
        subroutine svcmb_ma3(at,x,y,n,n1)
        implicit real *8 (a-h,o-z)
        dimension at(n,n),x(1),y(1)
c
ccc        call prinf('n=',n,1)
ccc        call prinf('n1=',n1,1)

        do 2000 i=1,min(n1,n)
        d=0
        do 1400 j=1,n
        d=d+at(j,i)*x(j)
 1400 continue
        y(i)=d
ccc        call prin2('y(i)=',y(i),1)
ccc        call prinf('and i=',i,1)
 2000 continue

        do 2100 i=n+1,n1
        y(i)=0
 2100 continue

        return
        end
c
c
c
c
c
        subroutine svcmb_mat(i,j,f,coefs,rlams,funpol,xs,ww)
        implicit real *8 (a-h,o-z)
        dimension xs(1),ww(1),rlams(1)
        save
c

        jsing=(j-1)/npols+1
        jpol=j-(jsing-1)*npols
c
        call funpol(xs(i),jpol,f1)
c
        call svbld_nestev2(ier,coefs,xs(i),jsing,f2)
        f2=f2*rlams(jsing)
c
c
        f=f1*f2
        f=f*ww(i)

        return
c
c
c
c
        entry svcmb_matinit(npols7)
        npols=npols7

        return
        end
c
c
c
c
c
        subroutine svcmb_whtfun(x,i,funwht,par22,val)
        implicit real *8 (a-h,o-z)
            
        call funwht(x,val)

        return
        end
c
c
c
c
c
        subroutine svcmb_numpts(nn,kfuns1,kfuns2,kwht,kpts)
        implicit real *8 (a-h,o-z)
        dimension kfuns1(1),kfuns2(1),kwht(1)
c
c       Suppose that two collection of functions \phi_1,\phi_2,... and
c       \chi_1,\chi_2,... are representable by nested Legendre
c       expansions on a partition with nn subintervals (see nn below),
c       with the first collection representable by kfuns1(i)
c       coefficients on the i-th subinterval, for each i=1,...,nn (see
c       kfuns1 below) and the second collection representable by
c       kfuns2(i) coefficients on the i-th subinterval, for each
c       i=1,...,nn (see kfuns2 below).  Suppose further that a weight
c       function is likewise representable by a nested Legendre
c       expansion on the same partition, with kwht(i) coefficients on
c       the i-th subinterval, for each i=1,...,nn (see kwht below). This
c       subroutine returns a single integer kpts (see below), such that
c       the nested Gaussian quadrature on the partition with kpts nodes
c       on each of the nn subintervals integrates all inner products of
c       the functions \phi_l*\chi_k with respect to the weight function.
c
c                       input parameters:
c                       
c       nn - an integer, the length of kfuns and kwht (see below)
c       kfuns1,kfuns2,kwht - arrays of integers of length nn
c       
c                       output parameters:
c
c       kpts - an integer; the number of Gaussian nodes on each
c              subinterval of the partition
c

ccc        call prinf('in svcmb_numpts, kfuns1=',kfuns1,nn)
ccc        call prinf('and kfuns2=',kfuns2,nn)
ccc        call prinf('and kwht=',kwht,nn)

        done=1

        kpts=0
        do 1200 i=1,nn
c
c        compute the maximum order of the polynomial on the i-th
c        subinterval; divide it by two to get the number of 
c        Gaussian nodes needed.
c
        mordfun1=max(kfuns1(i)-1, 0)
        mordfun2=max(kfuns2(i)-1, 0)
        mordwht=max(kwht(i)-1, 0)

        mord=2*mordfun1 + 2*mordfun2 + mordwht
        mm=(mord+2)/2
ccc        call prinf('mm=',mm,1)
        
        if (kpts .lt. mm) kpts=mm
 1200 continue

        return
        end
c
c
c
c
c
        subroutine svcmb_nodewhts(ab,nn,k,funwht,x,whts)
        implicit real *8 (a-h,o-z)
        dimension ab(2,1),x(1),whts(1),t(2000),w(2000)
        save
c
c       This subroutine constructs a nested k-point Gaussian quadrature
c       on the user supplied partition ab, with the quadrature weights
c       multiplied by the user-supplied weight function (see funwht
c       below).
c
c                          input parameters:
c
c  ab - the array of ends of subintervals in the partition. For each
c     i=1,2,...,nn, ab(1,i) is the left end of the i-th subinterval;
c     ab(2,i) is the right end of the i-th subinterval
c  nn - the number of subintervals on the interval [a,b]; also 1/2 the
c     number of entries in the array ab (see above)
c  k - the number of Gaussian nodes on each subinterval. Must be .le. 2000.
c  funwht - a user-supplied weight function. The calling sequence must be:
c
c          funwht(x,val),
c  
c      where x is the input argument where the function is to be
c      evaluated, and val (output) is the value at the point x.
c
c                          output parameters:
c
c  x - an array of length nn*k; the locations of the nodes
c     of a k-point nested Gaussian quadrature on the partition ab
c  whts - an array of length nn*k; the weights of a k-point nested
c     Gaussian quadrature on the partition ab
c

        data kold/-10/
c
c       construct the nodes and weights of the k-point Gaussian 
c       quadrature on the interval [-1,1]
c
        itype=1
c
        if(k .ne. kold) call legeexps(itype,k,t,u,v,w)
c
        kold=k
c
c       one subinterval after another, construct nodes and weights 
c       of the quadrature on the big interval
c
        do 2000 i=1,nn
        u=(ab(2,i)-ab(1,i))/2
        v=(ab(2,i)+ab(1,i))/2
        ik=(i-1)*k
c
        do 1200 j=1,k
        x(ik+j)=t(j)*u+v
        whts(ik+j)=w(j)*u
 1200 continue
 2000 continue
c
c        . . . adjust weights with funwht
c
        n=nn*k
        do 2200 i=1,n

        call funwht(x(i),val)
        whts(i)=whts(i) *val 
 2200 continue

        return
        end
c
c
c
c
c
        subroutine svcmb_leftfun(x,i,coefs,rlams,val)
        implicit real *8 (a-h,o-z)
        dimension rlams(1)
c
        call svbld_nestev2(ier,coefs,x,i,f)
c
        val=f*rlams(i)

        return
        end
c
c
c
c
c
        subroutine svcmb_move(a,b,n)
        implicit real *8 (a-h,o-z)
        dimension a(1),b(1)

        do 1200 i=1,n
        b(i)=a(i)
 1200 continue

        return
        end
c
c
c
c
c
        subroutine svcmb_polfun(x,i,fun2,par2,f)
        implicit real *8 (a-h,o-z)
c
        call fun2(x,i,f)
c
        return
        end
c
c
c
c
c
        subroutine svcmb_simple(ier,a,b,k,funsing,par1,par2,
     1      nsings,funpol,npols,funwht,ifsvd,eps,rlams,lrlams,w,lw,
     2      ncols,nn,rints,lused,keep)
        implicit real *8 (a-h,o-z)
        dimension rlams(1),w(1),par1(1),par2(1),
     1      rints(1)
c
        external funsing,funpol,funwht,svcmb_fncmb

        ifsvd2=1
        call svbld(ier,a,b,k,funsing,par1,par2,funwht,ifsvd2,
     1      nsings,eps/10,rlams,lrlams,w,lw,ncols,nn,
     2      rints,lused,keep)
        call prinf('after first svbld, ier=',ier,1)
        call prinf('and nn=',nn,1)
        call prin2('and rlams=',rlams,ncols)

c
c        initialize the compound svd routine
c
        call svcmb_fnini(npols,ncols,rlams,nn,k)
c
c        calculate the svd via the compound routine
c
        nfuns=npols*ncols
        iw2=keep+2
        lw2=lw-iw2-10
            
ccc        i=2
ccc        x=0.32d0
ccc        call svcmb_fncmb(x,i,w,funpol,val)
ccc        call prin2('after svcmb_fncmb, val=',val,1)
c
        call svbld(ier,a,b,k,svcmb_fncmb,w,funpol,funwht,ifsvd,
     1      nfuns,eps,rlams,lrlams,w(iw2),lw2,ncols,nn,
     2      rints,lused,keep2)
        call prinf('after second svbld, ier=',ier,1)
        call prinf('and nn=',nn,1)
        call prin2('and rlams=',rlams,ncols)
c
c        copy the coefficients of Legendre expansions of the
c        new singular functions to the beginning of array w
c
        do 2200 i=1,keep2
        w(i)=w(iw2+i-1)
 2200 continue
c
        keep=keep2

        return
        end
c
c
c
c
c
        subroutine svcmb_fncmb(x,i,coefs,fun2,f)
        implicit real *8 (a-h,o-z)
        dimension singvals(10000),singval7(1),coefs(1)
c       
        external fun2
        save
c
c      This subroutine evaluates a composite function number i at the
c      point x. The function is composite because it is a product of two
c      functions: the first one is evaluated by the user-provided
c      subroutine fun2, and the second one is evaluates by the
c      subroutine nestev2, using a nested Legendre expansion of some
c      other functions constructed earlier.
c
        iord=(i-1)/nsings+1        
        ising=i-(iord-1)*nsings
c
        call fun2(x,iord,pol)
c
        call svbld_nestev2(ier,coefs,x,ising,f)
c
        f=f*singvals(ising)*pol
c
        return
c
c
c
c
        entry svcmb_fnini(npols7,nsings7,singval7,nn7,k7)
c
        nn=nn7
        k=k7
        npols=npols7
        nsings=nsings7
c
        do 2200 j=1,nsings
        singvals(j)=singval7(j)
 2200 continue
c
        return
        end
c
c
c
c
c
        subroutine svcmb2(ier,a,b,k,funsing1,par1,par2,nsings1,
     1      funsing2,nsings2,funwht,ifsvd,eps,rlams,lrlams,w,lw,
     2      ncols,nn,rints,lused,keep)
        implicit real *8 (a-h,o-z)
        dimension rlams(1),w(1),par1(1),par2(1),
     1      rints(1)
c
c       This subroutine constructs the singular values and left singular
c       functions of a set of user-specified functions of the form
c
c         \phi_i(x) * \psi_j(x),   i=1,...,nsings1,  j=1,...,nsings2    (1)
c
c       on the interval [a,b], where both the rank of the collection of
c       functions {\phi_1,\phi_2,...,\phi_nsings1} is much smaller than
c       nsings1, and the rank of the collection of functions
c       {\psi_1,\psi_2,...,\psi_nsings2} is much smaller than nsings2.
c       The functions {\phi_i} are provided by the user through the
c       subroutine funsing1 (see below) and the functions {\psi_j} are
c       provided by the user through the subroutine funsing2 (see
c       below).  This subroutine first constructs the SVD of the
c       collection of functions {\phi_i}, then it constructs the SVD of
c       the collection of functions {\psi_j}, then it multiplies the
c       obtained singular vectors together (scaled by the corresponding
c       singular values), and finally it constructs the SVD of the
c       collection of products. When the ranks of the collections
c       {\phi_i} and {\psi_j} are much smaller than nsings1 and nsings2,
c       respectively, this subroutine will be significantly faster than
c       the subroutine svbld (see) applied directly to the collection of
c       functions (1) above.
c
c       The first ncols left singular functions are returned to the user
c       in the form of nested Legendre expansions; all singular
c       functions of index greater than ncols will have corresponding
c       singular values less than eps (specified by the user). The
c       singular value decomposition is computed is the sense of
c       L^2([a,b];w(x)dx), where w(x) is the user-specified weight
c       function provided by the subroutine funwht (see below).  Once
c       this subroutine has been called, any one of the obtained
c       singular functions (together with its derivative) can be
c       evaluated by a call to the subroutines svbld_nesteva,
c       svbld_nestev2, and svbld_nestem (see svbld).
c
c                       Input parameters:
c
c  a,b - the ends of the interval to be subdivided
c  k - the number of Gaussian nodes on each subinterval; must be .le. 300
c  funsing1 - the user-supplied subroutine evaluating the functions
c       \phi_1,\phi_2,...,\phi_{nsings1} in (1) above. The calling
c       sequence of funsing1 must be:
c
c           funsing1(x,i,par1,par2,f),
c  
c       where x is the input argument where the function is to be
c       evaluated, i is the sequence number of function, f (output) is
c       the value of the i-th function at the point x, and par1 and par2
c       are input parameters, carrying whatever information funsing1
c       might need.
c
c  par1,par2 - whatever the user-supplied subroutine funsing1 needs
c  nsings1 - the number of functions in the collection {\phi_i} in (1) above
c  funsing2 - the user-supplied subroutine evaluating the functions 
c       \psi_1,\psi_2,...,\psi_{nsings2} in (1) above. The calling
c       sequence of funsing2 must be:
c
c           funsing2(x,i,f),
c  
c       where x is the input argument where the function is to be
c       evaluated, i is the sequence number of function, and f (output)
c       is the value of the i-th function at the point x. Please note
c       that funsing2 is different from funsing1 in that it does not have
c       any additional parameters that can be used to pass auxiliary
c       information.
c
c  nsings2 - the number of functions in the collection {\psi_j} in (1) above
c  funwht - a user-supplied weight function. The calling sequence must be:
c
c           funwht(x,val),
c  
c       where x is the input argument where the function is to be
c       evaluated, and val (output) is the value at the point x.
c
c  ifsvd - an integer parameter telling the subroutine whether it
c       should return to the user the true singular functions, or the QR-
c       functions. Setting ifsvd=1 will cause the subroutine to return
c       the SVD. Setting ifsvd=0 will cause the return of QR-functions.
c       The latter option is sometimes slightly less expensive, and
c       sometimes drastically less expensive.
c  eps - the accuracy to which the Legendre expansion must represent 
c       the user-supplied function (in the L^2 sense) for the subroutine
c       to decide that the representation is accurate
c  lrlams - the length of the arrays rlams and rints, which the
c      subroutine will use to return the singular values of the matrix
c      and the integrals of the singular functions, respectively. This
c      parameter is used by the subroutine to bomb if the number of
c      singular values that are greater than eps turns out to be greater
c      than the length of the arrays rlams.
c  lw - the length of the user-provided array w. Its required length
c      depends on a large number of factors, including how many Legendre
c      polynomials are required to represent the user-supplied functions
c      and how many singular values are greater than eps - in any case
c      it should be large.  If its length is insufficient, ier is set to
c      16, and the execution of the subroutine is terminated (see ier
c      below).
c
c                       Output parameters:
c
c  ier - error return code;
c          ier=0 means a normal return
c          ier=16 means that the amount of space in the user-provided 
c                 array w (given by the parameter lw) is insufficient.
c          ier=32 means that the amount of space in the array rlams 
c                 is insufficient.
c  rlams - If ifsvd=1 (see above), the singular values of the matrix of
c      functions given by (1) above. If ifsvd=0 (see above), the weights
c      in the QR-decomposition of the matrix of functions given by (1)
c      above.
c  w - the first keep elements (see below) of array w contain - among
c      other things - the coefficients of the nested Legendre expansions
c      of the first ncols singular functions (or QR-functions). The
c      expansions stored in this array can be evaluated using the
c      functions svbld_nesteva, svbld_nestev2, and svbld_nestem (see
c      svbld).
c
c        NOTE: The first keep elements (see below) of array w should not
c              be changed between the call to this subroutine and
c              subsequent calls to the subroutines svbld_nesteva,
c              svbld_nestev2, and svbld_nestem (see svbld).
c     
c  ncols - If ifsvd=1 (see above), the number of left singular functions
c      in the SVD of the matrix of functions given by (1) above, whose
c      corresponding singular values are greater than eps (see above).
c      If ifsvd=0 (see above), the number of QR-functions in the
c      QR-decomposition of the matrix of functions given by (1) above,
c      whose corresponding weights are greater than eps (see above). 
c  nn - the number of subintervals in the nested discretization of
c      the interval [a,b].  
c  rints - an array of length ncols containing the integrals of the
c      first ncols singular functions of the operator.
c  lused - the largest piece of the array w used by the subroutine at
c      any time during the execution. Please note that the elements of
c      the array w are not used strictly in order (there may be large
c      intervening blocks of unused elements), so the size of lused may
c      depend on lw (see above).
c  keep - the number of elements in the array w that should be left 
c      untouched between calls to the subroutines svbld_nesteva,
c      svbld_nestev2, and svbld_nestem (see).
c
c                       Work arrays:
c
c  w - treated by the subroutine as both output parameter and a work
c      array. The subroutine utilizes the first lused elements of w (see
c      above) as a work space; after that, it returns in the first keep
c      elements of w (see above) the coefficients of the nested Legendre
c      expansions first ncols singular functions of the operator - among
c      other things.
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
        external funsing1,funsing2,funwht,
     1      svcmb_polfun,svcmb_leftfun,svcmb_whtfun


        k2=k/2
c
        ier=0
c
c        compress the first set of functions
c
        immap=1
        lmmap=20

        irlams1=immap+lmmap
        lrlams1=nsings1+2
c
        irints1=irlams1+lrlams1
        lrints1=nsings1+2
c
        iw1=irints1+lrints1
        lw1=lw-iw1-2

        call svbld(jer,a,b,k2,funsing1,par1,par2,funwht,ifsvd,
     1      nsings1,eps,w(irlams1),lrlams1,w(iw1),lw1,ncols1,nn1,
     2      w(irints1),lused,keep1)
        call prinf('after first svbld, jer=',jer,1)
        call prinf('and nn1=',nn1,1)
        call prin2('and rlams1=',w(irlams1),ncols1)

        if(jer .ne. 0) ier=16
        if(ier .ne. 0) return

        lused=iw1+lused
c     
c        ... collect garbage
c
        lrlams1=ncols1+2
        iw12=irlams1+lrlams1
c
        call svcmb_move(w(iw1),w(iw12),keep1+10)
c
        iw1=iw12
c
c        compress the second set of functions
c
        irlams2=iw1+keep1
        lrlams2=nsings2+2
c
        irints2=irlams2+lrlams2
        lrints2=nsings2+2
c
        iw2=irints2+lrints2
        lw2=lw-iw2-2

        call svbld(jer,a,b,k2,svcmb_polfun,funsing2,par22,funwht,ifsvd,
     1      nsings2,eps,w(irlams2),lrlams2,w(iw2),lw2,ncols2,nn2,
     2      w(irints2),lused2,keep2)
        call prinf('after second svbld, jer=',jer,1)
        call prinf('and nn2=',nn2,1)
        call prin2('and rlams2=',w(irlams2),ncols2)

        if(jer .ne. 0) ier=16
        if(ier .ne. 0) return

        lused2=iw2+lused2
        if (lused .lt. lused2) lused=lused2
c     
c        ... collect garbage again
c
        lrlams2=ncols2+2
        iw22=irlams2+lrlams2
c
        call svcmb_move(w(iw2),w(iw22),keep2+10)
c
        iw2=iw22
c
c        recover the first set of discretizations
c
        iab1=iw2+keep2
        lab1=nn1*2+2

        call svbld_decod(w(iw1),k27,kpts17,nn17,keep17,iab17,
     1      ix17,iwhts17,icoefs17)

        call svcmb_move(w(iw1+iab17-1),w(iab1),nn1*2)
ccc        call prin2('ab1=',w(iab1),nn1*2)
c
c        ... and the second set of discretizations
c
        iab2=iab1+lab1
        lab2=nn2*2+2

        call svbld_decod(w(iw2),k27,kpts27,nn27,keep27,iab27,
     1      ix27,iwhts27,icoefs27)

        call svcmb_move(w(iw2+iab27-1),w(iab2),nn2*2)
ccc        call prin2('ab2=',w(iab2),nn2*2)
c
c        merge the two discretizations
c
        iab3=iab2+lab2
        lab3=(nn1+nn2)*2+100
c
        iww=iab3+lab3
        lww=lw-iww-2
        lwwneeded=(nn1+nn2)*2+100

        if (lww .lt. lwwneeded) ier=16
        if (ier .ne. 0) return
c
        call manin_mrg(w(iab1),nn1,w(iab2),nn2,w(iab3),nn3,w(iww))
        call prinf('after manin_mrg, nn3=',nn3,1)
ccc        call prin2('and ab3=',w(iab3),nn3*2)
c
c        ... collect garbage
c
        iab=iw2+keep2
        call svcmb_move(w(iab3),w(iab),nn3*2)
c
        nn=nn3
        lab=nn*2+2
c
c        figure out how many coefficients are actually used
c
        ninire=2

        iks1=iab+lab
        lks1=nn/ninire+4

        iww=iks1+lks1
        lww=lw-iww-2
        lwwneeded=2*k2**2+6*k2+32+3*nn/ninire+30

        if (lww .lt. lwwneeded) ier=16
        if (ier .ne. 0) return
c
        pinv=1
        ifcheb=0
        eps2=2*eps
c
        call manin_coefs_used(w(iab),nn,k2,svcmb_leftfun,ncols1,
     1      w(iw1),w(irlams1),eps2,pinv,ifcheb,w(iks1),kmax1,w(iww))

        call prinf('in svcmb2, after manin_coefs_used for ' //
     1      'funsing1, ks1=',w(iks1),nn)
        call prinf('and kmax1=',kmax1,1)
c
c        ... and do the same for the second set of functions
c
        iks2=iks1+lks1
        lks2=nn/ninire+4

        iww=iks2+lks2
        lww=lw-iww-2
        lwwneeded=2*k2**2+6*k2+32+3*nn/ninire+30

        if (lww .lt. lwwneeded) ier=16
        if (ier .ne. 0) return
c
        call manin_coefs_used(w(iab),nn,k2,svcmb_leftfun,ncols2,w(iw2),
     1      w(irlams2),eps2,pinv,ifcheb,w(iks2),kmax2,w(iww))

        call prinf('in svcmb2, after manin_coefs_used for ' //
     1      'funsing2, ks2=',w(iks2),nn)
        call prinf('and kmax2=',kmax2,1)
c
c        ... and for the weight function
c
        iks3=iks2+lks2
        lks3=nn/ninire+4

        iww=iks3+lks3
        lww=lw-iww-2
        lwwneeded=2*k2**2+6*k2+32+3*nn/ninire+30

        if (lww .lt. lwwneeded) ier=16
        if (ier .ne. 0) return
c
        call manin_coefs_used(w(iab),nn,k2,svcmb_whtfun,1,funwht,
     1      par22,eps2,pinv,ifcheb,w(iks3),kmax3,w(iww))

        call prinf('in svcmb2, after manin_coefs_used for ' //
     1      'funwht, ks3=',w(iks3),nn)
        call prinf('and kmax3=',kmax3,1)

c
c        find out how many nodes we need on each interval
c
        call svcmb_numpts(nn,w(iks1),w(iks2),w(iks3),kpts)
        call prinf('finally, kpts=',kpts,1)
ccc        kpts=kpts+10
c
c        ... collect garbage and allocate memory
c
        ix=iab+lab
        lx=kpts*nn+2
c
        iwhts=ix+lx
        lwhts=kpts*nn+2

        lwneeded=lmmap+lrlams1+keep1+lrlams2+keep2+lab+lx+lwhts+1000

        if(lw .lt. lwneeded) ier=16
        if(ier .ne. 0) return
c
c        construct all the nested Legendre nodes 
c
        call svcmb_nodewhts(w(iab),nn,kpts,funwht,w(ix),w(iwhts))
ccc        call prin2('x=',w(ix),nn*kpts) 
ccc        call prin2('whts=',w(iwhts),nn*kpts) 
c
c        construct the QR decompositions of the matrix of values of the
c        functions to be compressed at the nodes of the adaptive
c        discretization; also the nested Legendre expansions of the
c        first ncols such functions
c
ccc        npts=nn*kpts
c
c        allocate memory
c
        icoefs=iwhts+lwhts
        lcoefs=lw-icoefs-10
        lcoefs=lcoefs/2
c
        iww=icoefs+lcoefs
        lww=lw-iww-2
c
c
        call svcmb2_sfuns(jer,w(ix),w(iwhts),nn,kpts,k,
     1      ncols1,w(iw1),w(irlams1),ncols2,w(iw2),w(irlams2),eps2,
     2      w(icoefs),lcoefs,ncols,rints,rlams,lrlams,w(iww),lww,
     3      lused2,ifsvd)

        if(jer .ne. 0) ier=1
        if(jer .eq. 8) ier=16
        if(jer .eq. 32) ier=32
        if(jer .eq. 64) ier=16
        if(ier .ne. 0) return
c
        lused2=iww+lused2
        if (lused .lt. lused2) lused=lused2
c
        call prinf('at the end of svcmb2, k=*',k,1)
        call prinf('and kpts=*',kpts,1)
        call prinf('and ncols=*',ncols,1)
c
        lcoefs=ncols*nn*k+2

c
c        collect garbage
c
        call prinf('before garbage collection, immap=',immap,1)
        call prinf('iab=',iab,1)
        call prinf('ix=',ix,1)
        call prinf('iwhts=',iwhts,1)
        call prinf('icoefs=',icoefs,1)

        iab7=immap+lmmap
        call svcmb_move(w(iab),w(iab7),lab)
        iab=iab7
c
        ix7=iab+lab
        call svcmb_move(w(ix),w(ix7),lx)
        ix=ix7
c
        iwhts7=ix+lx
        call svcmb_move(w(iwhts),w(iwhts7),lwhts)
        iwhts=iwhts7
c
        icoefs7=iwhts+lwhts
        call svcmb_move(w(icoefs),w(icoefs7),lcoefs)
        icoefs=icoefs7
c
        keep=icoefs+lcoefs+200

        call prinf('after garbage collection, immap=',immap,1)
        call prinf('iab=',iab,1)
        call prinf('ix=',ix,1)
        call prinf('iwhts=',iwhts,1)
        call prinf('icoefs=',icoefs,1)
        call prinf('and keep=',keep,1)

c
c        Store at the beginning of array w the map of the array w
c
        call svbld_encod(k,kpts,nn,keep,iab,ix,iwhts,icoefs,w)

        return
        end
c
c
c
c
c
        subroutine svcmb2_sfuns(ier,x,whts,nn,kpts,k,
     1      ncols1,coefs1,rlams1,ncols2,coefs2,rlams2,eps,
     2      coefs,lcoefs,ncols,rints,rlams,lrlams,w,lw,lused,ifsvd)
        implicit real *8 (a-h,o-z)
        dimension w(1)
c
c      This subroutine constructs the singular values and left singular
c      functions of a set of user-specified functions of the form
c
c   \lambda_i * \mu_j * u_i(x) * v_j(x),  i=1,...,ncols1,  j=1,...,ncols2  (1)
c
c      on the interval [a,b]. The functions {u_i} are provided by the
c      user via nested Legendre expansions stored in coefs1 (see below)
c      and the functions {v_j} are provided by the user via nested
c      Legendre expansions stored in coefs2 (see below).  This
c      subroutine first forms the matrix of products (1) above, and then
c      constructs its SVD. It returns the first ncols singular functions
c      in the form of nested Legendre expansions; all singular functions
c      with index greater than ncols will have corresponding singular
c      values that are less than eps (user-specified).
c
c                       Input parameters:
c
c  x - a nested Gaussian discretization of the interval [a,b] - more
c      specifically, the points x should be Gaussian nodes on the nn
c      subintervals (see below) of a partition of the interval [a,b],
c      with kpts points (see below) on each subinterval.  This array has
c      length kpts*nn.
c  whts - the weights associated with the discretization x. ALL WEIGHTS
c      MUST BE POSITIVE.
c  nn - the number of subintervals in the nested discretization of
c      the interval [a,b].
c  kpts - the number of Gaussian nodes on each of the nn subintervals in
c      the nested subdivision of the interval [a,b]; must be .le. 300.
c  k - the number of coefficients which will be used in the Legendre
c      expansions of the left singular functions on each of the nn
c      subintervals in the nested subdivision of the interval [a,b];
c      must be .le. 300.
c  ncols1 - the number of functions in the collection {u_i} in (1) above
c  coefs1 - the nested Legendre expansions of the functions 
c      {u_1,u_2,...,u_ncols1} in (1) above, created by a previous call
c      to svbld (see).  This array should be usable as an input to the
c      subroutines svbld_nesteva, svbld_nestev2, and svbld_nestem (see).
c  rlams1 - the vector {\lambda_1,\lambda_2,...,\lambda_ncols1} in (1) above
c
c  ncols2 - the number of functions in the collection {v_j} in (1) above
c  coefs2 - the nested Legendre expansions of the functions 
c      {v_1,v_2,...,v_ncols2} in (1) above, created by a previous call
c      to svbld (see).  This array should be usable as an input to the
c      subroutines svbld_nesteva, svbld_nestev2, and svbld_nestem (see).
c  rlams2 - the vector {\mu_1,\mu_2,...,\mu_ncols2} in (1) above
c
c  eps - the accuracy to which the calculations will be performed
c  lcoefs - the length of the array coefs; used by the subroutine to
c      bomb if the length of coefs is insufficient (see ier below).
c  lrlams - the length of the arrays rlams and rints, which the
c      subroutine will use to return the singular values of the matrix
c      and the integrals of the singular functions, respectively. This
c      parameter is used by this subroutine to bomb if the number of
c      singular values that are greater than eps turns out to be greater
c      than the length of the array rlams (see ier below).
c  lw - the length of the work array w (see ier below)
c  ifsvd - an integer parameter telling the subroutine whether it
c      should return to the user the true singular functions, or the QR-
c      functions. Setting ifsvd=1 will cause the subroutine to return the
c      SVD. Setting ifsvd=0 will cause the return of QR-functions.
c
c                       Output parameters:
c
c  ier - error return code. 
c       ier=0 means a normal return
c       ier=8 means that the amount of space provided in array w is
c             insufficient
c       ier=32 means that the amount of space provided in arrays rlams 
c              and rints is insufficient
c       ier=64 means that the amount of space provided in array coefs 
c              is insufficient
c  coefs - nested Legendre expansions of the first ncols of the singular
c      functions (or, if ifsvd=0, of the QR-functions). Its available
c      length is communicated to the subroutine via the parameter lcoefs
c      (see above). Also, note that the coefficients of the nested
c      Legendre expansions occupy the first nn*k*ncols elements of the
c      array coefs.
c  ncols - If ifsvd=1 (see above), the number of left singular functions
c      in the SVD of the matrix of functions given by the subroutine fun,
c      whose corresponding singular values are greater than eps (see
c      above).  If ifsvd=0 (see above), the number of QR-functions in
c      the QR-decomposition of the matrix of functions given by the
c      subroutine fun, whose corresponding weights are greater than eps
c      (see above). 
c  rints - the integrals of the singular functions in coefs, evaluated
c      on the interval [a,b].
c  rlams - the singular values corresponding to the singular functions 
c      in coefs (or, if ifsvd=0, the weights corresponding to the QR-
c      functions).
c  lused - the maximum number of elements of the array w (see below)
c      used by the subroutine at any one time
c
c                       Work arrays:
c
c  w - must be big
c
        ier=0
c
        npts=nn*kpts
        n=nn*k
c
c
        iut=1
        lut=kpts**2+2
c
        iv=iut+lut
        lv=kpts**2+2
c
        iswhts=iv+lv
        lswhts=npts+2

        ia1=iswhts+lswhts
        la1=ncols1*npts+2

        ia2=ia1+la1
        la2=ncols2*npts+2

        iww=ia2+la2
        lww=lw-iww-2
        lwwneeded=1000

ccc        call prinf('lww=',lww,1)
ccc        call prinf('lwwneeded=',lwwneeded,1)
ccc        stop
        if (lww .lt. lwwneeded) ier=8
        if (ier .ne. 0) return

        lused=iww

        call svcmb2_sfuns0(ier,x,whts,npts,n,nn,kpts,k,
     1      ncols1,coefs1,rlams1,ncols2,coefs2,rlams2,eps,
     2      coefs,lcoefs,ncols,rints,rlams,lrlams,
     3      w(iut),w(iv),w(iswhts),w(ia1),w(ia2),w(iww),lww,
     4      lused2,ifsvd)

        lused=lused+lused2

        return
        end
c
c
c
c
c
        subroutine svcmb2_sfuns0(ier,x,whts,npts,n,nn,kpts,k,
     1      ncols1,coefs1,rlams1,ncols2,coefs2,rlams2,eps,
     2      coefs,lcoefs,ncols,rints,rlams,lrlams,
     3      ut,v,swhts,a1,a2,ww,lww,lused,ifsvd)
        implicit real *8 (a-h,o-z)
        dimension x(1),whts(1),coefs(n,1),a1(npts,1),a2(npts,1),
     1      ww(npts,1),par1(1),par2(1),ut(1),v(1),xlege(2000),
     2      whtslege(2000),rints(1),rlams(1),swhts(1),
     3      rlams1(1),rlams2(1)
c
        external svcmb_mat2
c
c      This subroutine constructs the singular values and left singular
c      functions of a set of user-specified functions of the form
c
c   \lambda_i * \mu_j * u_i(x) * v_j(x),  i=1,...,ncols1,  j=1,...,ncols2  (1)
c
c      on the interval [a,b]. The functions {u_i} are provided by the
c      user via nested Legendre expansions stored in coefs1 (see below)
c      and the functions {v_j} are provided by the user via nested
c      Legendre expansions stored in coefs2 (see below).  This
c      subroutine first forms the matrix of products (1) above, and then
c      constructs its SVD. It returns the first ncols singular functions
c      in the form of nested Legendre expansions; all singular functions
c      with index greater than ncols will have corresponding singular
c      values that are less than eps (user-specified).
c
c                       Input parameters:
c
c  x - a nested Gaussian discretization of the interval [a,b] - more
c      specifically, the points x should be Gaussian nodes on the nn
c      subintervals (see below) of a partition of the interval [a,b],
c      with kpts points (see below) on each subinterval.  This array has
c      length kpts*nn.
c  whts - the weights associated with the discretization x. ALL WEIGHTS
c      MUST BE POSITIVE.
c  npts - the length of the arrays x and whts; must be equal to nn*kpts
c      (see below).
c  n - the total number of coefficients to be used in the nested 
c      Legendre expansions of the left singular functions; must be equal
c      to nn*k (see below).
c  nn - the number of subintervals in the nested discretization of
c      the interval [a,b].
c  kpts - the number of Gaussian nodes on each of the nn subintervals in
c      the nested subdivision of the interval [a,b]; must be .le. 300.
c  k - the number of coefficients which will be used in the Legendre
c      expansions of the left singular functions on each of the nn
c      subintervals in the nested subdivision of the interval [a,b];
c      must be .le. 300.
c  ncols1 - the number of functions in the collection {u_i} in (1) above
c  coefs1 - the nested Legendre expansions of the functions 
c      {u_1,u_2,...,u_ncols1} in (1) above, created by a previous call
c      to svbld (see).  This array should be usable as an input to the
c      subroutines svbld_nesteva, svbld_nestev2, and svbld_nestem (see).
c  rlams1 - the vector {\lambda_1,\lambda_2,...,\lambda_ncols1} in (1) above
c
c  ncols2 - the number of functions in the collection {v_j} in (1) above
c  coefs2 - the nested Legendre expansions of the functions 
c      {v_1,v_2,...,v_ncols2} in (1) above, created by a previous call
c      to svbld (see).  This array should be usable as an input to the
c      subroutines svbld_nesteva, svbld_nestev2, and svbld_nestem (see).
c  rlams2 - the vector {\mu_1,\mu_2,...,\mu_ncols2} in (1) above
c
c  eps - the accuracy to which the calculations will be performed
c  lcoefs - the length of the array coefs; used by the subroutine to
c      bomb if the length of coefs is insufficient (see ier below).
c  lrlams - the length of the arrays rlams and rints, which the
c      subroutine will use to return the singular values of the matrix
c      and the integrals of the singular functions, respectively. This
c      parameter is used by this subroutine to bomb if the number of
c      singular values that are greater than eps turns out to be greater
c      than the length of the array rlams (see ier below).
c  lww - the length of the work array ww (see ier below)
c  ifsvd - an integer parameter telling the subroutine whether it
c      should return to the user the true singular functions, or the QR-
c      functions. Setting ifsvd=1 will cause the subroutine to return the
c      SVD. Setting ifsvd=0 will cause the return of QR-functions.
c
c                       Output parameters:
c
c  ier - error return code. 
c       ier=0 means a normal return
c       ier=8 means that the amount of space provided in array ww is
c             insufficient
c       ier=32 means that the amount of space provided in arrays rlams 
c              and rints is insufficient
c       ier=64 means that the amount of space provided in array coefs 
c              is insufficient
c  coefs - nested Legendre expansions of the first ncols of the singular
c      functions (or, if ifsvd=0, of the QR-functions). Its available
c      length is communicated to the subroutine via the parameter lcoefs
c      (see above). Also, note that the coefficients of the nested
c      Legendre expansions occupy the first nn*k*ncols elements of the
c      array coefs.
c  ncols - If ifsvd=1 (see above), the number of left singular functions
c      in the SVD of the matrix of functions given by the subroutine fun,
c      whose corresponding singular values are greater than eps (see
c      above).  If ifsvd=0 (see above), the number of QR-functions in
c      the QR-decomposition of the matrix of functions given by the
c      subroutine fun, whose corresponding weights are greater than eps
c      (see above). 
c  rints - the integrals of the singular functions in coefs, evaluated
c      on the interval [a,b].
c  rlams - the singular values corresponding to the singular functions 
c      in coefs (or, if ifsvd=0, the weights corresponding to the QR-
c      functions).
c  lused - the maximum number of elements of the array ww (see below)
c      used by the subroutine at any one time
c
c                       Work arrays:
c
c  ut,v - must be at least kpts**2+2 elements long
c  swhts - must be at least npts+2 elements long
c  a1 - must be at least npts*ncols1+2 elements long
c  a2 - must be at least npts*ncols2+2 elements long
c  ww - must be big
c

c
c        construct the square roots of weights
c
        ier=0
c
        do 1100 i=1,npts
        swhts(i)=sqrt(whts(i))         
 1100 continue
ccc        call prin2('swhts=',swhts,npts)
ccc        call prin2('x=',x,npts)
ccc        stop

c
c        construct the matrix for the first set of functions
c
        call prinf('in svcmb2_sfuns, ncols1=',ncols1,1)
        call prin2('and rlams1=',rlams1,ncols1)

        do 1300 j=1,ncols1

        ddd=rlams1(j)
        do 1200 i=1,npts

        call svbld_nestev2(jer,coefs1,x(i),j,val )
        a1(i,j)=val*ddd
 1200 continue
 1300 continue
c
c        construct the matrix for the second set of functions
c
        call prinf('in svcmb2_sfuns, ncols2=',ncols2,1)
        call prin2('and rlams2=',rlams2,ncols2)

        do 1500 j=1,ncols2

        ddd=rlams2(j)
        do 1400 i=1,npts

        call svbld_nestev2(jer,coefs2,x(i),j,val )
        a2(i,j)=val*ddd
 1400 continue
 1500 continue

ccc        call prin2('a2(:,1)=',a2(1,1),npts)
ccc        call prin2('a1(:,2)=',a1(1,2),npts)

c
c        conduct the Gram-Schmidt procedure on the constructed functions
c
        nfuns=ncols1*ncols2
        call prinf('before mvecsvd, nfuns=*',nfuns,1)
        call prinf('and ncols1=*',ncols1,1)
        call prinf('and ncols2=*',ncols2,1)
        call prinf('and npts=*',npts,1)

        call mvecsvd(jer,svcmb_mat2,a1,a2,ncols1,swhts,npts,npts,
     1      nfuns,ifsvd,eps,ncols,rlams,lrlams,ww,lww,lused)
c
        if(jer .ne. 0) ier=1
        if(jer .eq. 8) ier=8
        if(jer .eq. 32) ier=32
        if(ier .ne. 0) return       

        if(lcoefs .lt. n*ncols+10) ier=64
        if(ier .ne. 0) return       
c
        call prin2('in svcmb2_sfuns after mvecsvd, rlams=*',rlams,ncols)
c
c        compensate the vectors in ww for the multiplication by the 
c        square roots of weights; at the same time, evaluate the 
c        integrals of the QR-functions
c
        do 1800 i=1,ncols
c
        rints(i)=0
        do 1600 j=1,npts
c
        ww(j,i)=ww(j,i)/swhts(j)
c
        rints(i)=rints(i)+ww(j,i)*whts(j)
 1600 continue
 1800 continue
c
        call prin2('integrals of ww evaluated in svcmb2_sfuns*',
     1      rints,ncols)
c
c        construct Legendre expansions of all QR-functions on all
c        elementary intervals
c
        itype=2
        call legeexps(itype,kpts,xlege,ut,v,whtslege)
        call svcmb_transp(ut,kpts)
c
        do 2400 i=1,ncols
        do 2200 j=1,nn
c
        jj=(j-1)*kpts+1
        kk=(j-1)*k+1

ccc        call svcmb_ma3(ut,ww(jj,i),coefs(kk,i),kpts,k)
        call svcmb_legema3(ut,ww(jj,i),coefs(kk,i),kpts,k)
c
 2200 continue
c
 2400 continue
c
        return
        end
c
c
c
c
c
        subroutine svcmb_mat2(i,j,f,a1,a2,ncols1,ww,npts)
        implicit real *8 (a-h,o-z)
        dimension ww(1),a1(npts,1),a2(npts,1)
c

        jsing2=(j-1)/ncols1+1
        jsing1=j-(jsing2-1)*ncols1
c
ccc        f=a2(i,jsing2) * ww(i)
ccc        f=a1(i,jsing1) * ww(i)
        f=a1(i,jsing1) * a2(i,jsing2) * ww(i)

        return
        end
