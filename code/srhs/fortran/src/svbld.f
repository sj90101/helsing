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
c       This file contains a collection of subroutines for the
c       construction of singular value decompositions (or rather, of
c       left singular vectors) of families of functions.  The file
c       contains 6 user-callable subroutines: svbld, svbld_nesteva,
c       svbld_nestev2, svbld_nestem, svbld_decod, and svbld_encod.  The
c       following is a brief description of these subroutines.
c
c   svbld - computes the singular values and the left singular functions
c       of a set of user-specified functions, and returns to the user
c       nested Legendre expansions for all of the singular functions
c       with corresponding singular values larger than eps. Once this
c       subroutine has been called, any one of the obtained singular
c       functions (together with its derivative) can be evaluated by a
c       call to the subroutines svbld_nesteva, svbld_nestev2, and
c       svbld_nestem (see).
c
c   svbld_nesteva - using the output of svbld (see), evaluates one of
c       the singular functions (whose nested Legendre expansion is
c       stored in the input array) at a point x.  It also evaluates the
c       derivative of the singular function.
c
c   svbld_nestev2 - identical to nesteva, with the exception that it does 
c       not evaluate the derivative of the singular function.
c
c   svbld_nestem - uses the output of svbld (see) to evaluate all of
c       the singular functions at once, at a point x.
c
c
c       The following subroutines are ALMOST not user callable; they
c       are provided for the adventurous user.
c
c   svbld_decod - this is the decoder subroutine: for a curious user, 
c       it will retrieve from the array w (produced by svbld) various
c       types of information.
c
c   svbld_encod - this is the encoder subroutine: it will record in the
c       beginning of an array w various types of information supplied by
c       the user. It allows the user to manually construct an array
c       which can be used as an input to the subroutines svbld_nesteva,
c       svbld_nestev2, and svbld_nestem (see).
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c
c
        subroutine svbld(ier,a,b,k,fun,par1,par2,funwht,ifsvd,
     1      nfuns,eps,rlams,lrlams,w,lw,ncols,nn,
     2      rints,lused,keep)
        implicit real *8 (a-h,o-z)
        dimension rlams(1),w(1),par1(1),par2(1),rints(1)
c
        save
c
        external fun,funwht,svbldwhtfun
c
c       This subroutine constructs the singular values and left singular
c       functions of a set of user-specified functions on the interval
c       [a,b], and returns to the user nested Legendre expansions for
c       the first ncols singular functions; all singular functions of
c       index greater than ncols will have corresponding singular values
c       less than eps (specified by the user). The singular value
c       decomposition is computed is the sense of L^2([a,b];w(x)dx),
c       where w(x) is the user-specified weight function provided by the
c       subroutine funwht (see below).  Once this subroutine has been
c       called, any one of the obtained singular functions (together
c       with its derivative) can be evaluated by a call to the
c       subroutines svbld_nesteva, svbld_nestev2, and svbld_nestem
c       (see).
c
c                       Input parameters:
c
c  a,b - the ends of the interval to be subdivided
c  k - the number of Gaussian nodes on each subinterval; must be .le. 300.
c  fun - the user-supplied function to be integrated
c      The calling sequence of fun must be:
c
c          fun(x,i,par1,par2,f),
c  
c      where x is the input argument where the function is to be
c      evaluated, i the sequence number of function, f (output) is the
c      value of the i-th function at the point x, and par1 and par2 are
c      input parameters, carrying whatever information fun might need.
c
c  par1,par2 - whatever the user-supplied subroutine fun needs
c  funwht - a user-supplied weight function. The calling sequence must be:
c
c          funwht(x,val),
c  
c      where x is the input argument where the function is to be
c      evaluated, and val (output) is the value at the point x.
c
c  ifsvd - an integer parameter telling the subroutine whether it
c       should return to the user the true singular functions, or the QR-
c       functions. Setting ifsvd=1 will cause the subroutine to return
c       the SVD. Setting ifsvd=0 will cause the return of QR-functions.
c       The latter option is sometimes slightly less expensive, and
c       sometimes drastically less expensive.
c  nfuns - the number of functions to be compressed
c  eps - the accuracy to which the Legendre expansion must represent 
c      the user-supplied function (in the L^2 sense) for the subroutine
c      to decide that the representation is accurate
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
c      functions given by the subroutine fun. If ifsvd=0 (see above),
c      the weights in the QR-decomposition of the matrix of functions
c      given by the subroutine fun.
c  w - the first keep elements (see below) of array w contain - among
c      other things - the coefficients of the nested Legendre expansions
c      of the first ncols singular functions (or QR-functions).
c
c        NOTE: The first keep elements (see below) of array w should not
c              be changed between the call to this subroutine and
c              subsequent calls to the subroutines svbld_nesteva,
c              svbld_nestev2, svbld_nestem (see).
c     
c  ncols - If ifsvd=1 (see above), the number of left singular functions
c      in the SVD of the matrix of functions given by the subroutine fun,
c      whose corresponding singular values are greater than eps (see
c      above).  If ifsvd=0 (see above), the number of QR-functions in
c      the QR-decomposition of the matrix of functions given by the
c      subroutine fun, whose corresponding weights are greater than eps
c      (see above). 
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
c      svbld_nestev2, svbld_nestem (see).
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
        ier=0
c
c        run manincon on all of the user-supplied functions
c
c
        iww=1
        lww=2*k**2+45*k+280
        lww=lww+lw/2+10
c
        iab=iww+lww
        lab=lw-iab-2

        pinv=1
        ifcheb=0

        call manincon(jer,a,b,k,fun,nfuns,par1,par2,
     1      eps,pinv,ifcheb,w(iab),lab,nn,w(iww),lww)
c
        call prinf('in svbld, after manincon for fun, nn=*',nn,1)
c
        if(jer .ne. 0) ier=16
        if(ier .ne. 0) return

c
c        run manincon on just the weight function
c
        labused=nn*2+2
        iab2=iab+labused
        lab2=lw-iab2-2

        call manincon(jer,a,b,k,svbldwhtfun,1,funwht,par22,
     1      eps,pinv,ifcheb,w(iab2),lab2,nn2,w(iww),lww)
        
        call prinf('in svbld, after manincon for funwht, nn2=*',
     1      nn2,1)

ccc        call prin2('and ab=*',w(iab2),nn2*2)
c
        if(jer .ne. 0) ier=16
        if(ier .ne. 0) return

c
c        merge the partitions
c
        lab2used=nn2*2+2
        iab3=iab2+lab2used
        lab3=lw-iab3-2

        if(lab3 .lt. (nn+nn2)*2+10) ier=16
        if(ier .ne. 0) return

        if(lww .lt. (nn+nn2)*2+10) ier=16
        if(ier .ne. 0) return

        call manin_mrg(w(iab),nn,w(iab2),nn2,w(iab3),nn3,w(iww))

        call prinf('after manin_mrg, nn3=*',nn3,1)

c
c        perform garbage collection
c
        immap=1
        lmmap=20

        iab=immap+lmmap
        call svbld_move(w(iab3),w(iab),nn3*2)
c
        nn=nn3
        lab=nn*2+2
c
c        find out how many coefficients are actually used
c
        ninire=2

        iks1=iab+lab
        lks1=nn/ninire+4

        iks2=iks1+lks1
        lks2=nn/ninire+4

        iww=iks2+lks2
        lww=lw-iww-2

        lwwneeded=2*k**2+6*k+32 + 3*nn/ninire+30 
        if(lww .lt. lwwneeded) ier=16
        if(ier .ne. 0) return
c
        eps2=2*eps
c
c
        call manin_coefs_used(w(iab),nn,k,fun,nfuns,par1,par2,eps2,
     1      pinv,ifcheb,w(iks1),kmax1,w(iww))

        call prinf('in svbld, after manin_coefs_used for fun, ks1=',
     1      w(iks1),nn)
        call prinf('and kmax1=',kmax1,1)
c
c
        call manin_coefs_used(w(iab),nn,k,svbldwhtfun,1,funwht,
     1      par22,eps2,pinv,ifcheb,w(iks2),kmax2,w(iww))

        call prinf('in svbld, after manin_coefs_used for funwht, ks2=',
     1      w(iks2),nn)
        call prinf('and kmax2=',kmax2,1)
c
c
        call svbld_numpts(nn,w(iks1),w(iks2),kpts)
        call prinf('finally, kpts=',kpts,1)
ccc        kpts=kpts+100
c
c        perform garbage collection again
c 
        ix=iab+lab
        lx=kpts*nn+2
c
        iwhts=ix+lx
        lwhts=kpts*nn+2

        lwneeded=lmmap+lab+lx+lwhts+1000

        if(lw .lt. lwneeded) ier=16
        if(ier .ne. 0) return

c
c        construct all the nested Legendre nodes 
c
        call svbld_nodewhts(w(iab),nn,kpts,funwht,w(ix),w(iwhts))
c
c
c        construct the QR decompositions of the matrix of values of the
c        functions to be compressed at the nodes of the adaptive
c        discretization; also the nested Legendre expansions of the
c        first ncols such functions
c
        npts=nn*kpts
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
        call svbld_sfuns(jer,w(ix),w(iwhts),nn,kpts,k,nfuns,
     1      fun,par1,par2,eps2,w(icoefs),lcoefs,ncols,rints,rlams,
     2      lrlams,w(iww),lww,lused,ifsvd)

ccc        call prin2('after svbld_sfuns whts=*',w(iwhts),npts)

        if(jer .ne. 0) ier=1
        if(jer .eq. 8) ier=16
        if(jer .eq. 32) ier=32
        if(jer .eq. 64) ier=16
        if(ier .ne. 0) return

        lused=iww+lused

        call prinf('at the end of svbld, k=*',k,1)
        call prinf('and kpts=*',kpts,1)
        call prinf('and ncols=*',ncols,1)
c
        lcoefs=ncols*nn*k+2
        keep=icoefs+lcoefs+200

c
c        Store at the beginning of array w the map of the array w
c
        call svbld_encod(k,kpts,nn,keep,iab,ix,iwhts,icoefs,w)
c
        return
        end
c
c
c
c
c
        subroutine svbld_numpts(nn,kfuns,kwht,kpts)
        implicit real *8 (a-h,o-z)
        dimension kfuns(1),kwht(1)
c
c       Suppose that a collection of functions is representable by
c       nested Legendre expansions on a partition with nn subintervals
c       (see nn below), with kfuns(i) coefficients on the i-th
c       subinterval, for each i=1,...,nn (see kfuns below). Suppose
c       further that a weight function is likewise representable by a
c       nested Legendre expansion on the same partition, with kwht(i)
c       coefficients on the i-th subinterval, for each i=1,...,nn (see
c       kwht below). This subroutine returns a single integer kpts (see
c       below), such that the nested Gaussian quadrature on the
c       partition with kpts nodes on each of the nn subintervals
c       integrates all inner products of the functions with respect to
c       the weight function.
c
c                       input parameters:
c                       
c       nn - an integer, the length of kfuns and kwht (see below)
c       kfuns,kwht - arrays of integers of length nn
c       
c                       output parameters:
c
c       kpts - an integer; the number of Gaussian nodes on each
c              subinterval of the partition
c

ccc        call prinf('kfuns=',kfuns,nn)
ccc        call prinf('kwht=',kwht,nn)

        done=1

        kpts=0
        do 1200 i=1,nn
c
c        compute the maximum order of the polynomial on the i-th
c        subinterval; divide it by two to get the number of 
c        Gaussian nodes needed.
c
        mordfun=max(kfuns(i)-1, 0)
        mordwht=max(kwht(i)-1, 0)

        mord=2*mordfun + mordwht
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
        subroutine svbld_nodewhts(ab,nn,k,funwht,x,whts)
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
        subroutine svbldwhtfun(x,i,funwht,par22,val)
        implicit real *8 (a-h,o-z)
            
        call funwht(x,val)

        return
        end
c
c
c
c
c
        subroutine svbld_decod(w,k,kpts,nn,keep,iab,ix,iwhts,icoefs)
        implicit real *8 (a-h,o-z)
        dimension w(1)
c
c       This is the decoder subroutine: for a curious user, it will
c       retrieve from the array w (produced by svbld) various types of
c       information.
c
c                            Input parameters:
c
c  w - the large array produced by svbld
c 
c                            Output parameters:
c
c  k - the number of Legendre expansion coefficients used to represent
c      the left singular function on each subinterval on the partition
c      of [a,b].
c  kpts - the number of Gaussian nodes used on each subinterval in the
c      nested discretization of the interval [a,b] (see ix and iwhts
c      below).  Note that the number of nodes is sufficient to evaluate
c      (to within error eps) the inner product of any two left singular
c      functions w.r.t. the weight function whtfun (see whtfun in
c      svbld).
c  nn - the number of subintervals in the partition of the interval [a,b]
c  keep - the number of elements of the array w that should be left
c      unchanged between calls to svbld_nesteva, svbld_nestev2, and
c      svbld_nestem (see).
c  iab - the index in w of the (2,nn) matrix ab of ends of subintervals
c      created.  For each i=1,2,...,nn, ab(1,i) is the left end of the
c      i-th subinterval; ab(2,i) is the right end of the i-th subinterval. 
c  ix - the index in w of the array x containing the discretization of the
c      interval [a,b], consisting of nn subintervals with kpts Gaussian
c      nodes on each.
c  iwhts - the index in w of the array whts of weights associated with
c      the discretization x.
c  icoefs - the index in w of the (nn*k,ncols) matrix coefs of left
c      singular functions, in the form of nested k-point Legendre
c      expansions.
c
c
        iab=w(1)
        ix=w(2)
        iwhts=w(3)
        icoefs=w(4)
        nn=w(5)
        k=w(6)
        kpts=w(7)
        keep=w(8)
c
        return
        end        
c
c
c
c
c
        subroutine svbld_encod(k,kpts,nn,keep,iab,ix,iwhts,icoefs,w)
        implicit real *8 (a-h,o-z)
        dimension w(1)
c
c       This is the encoder subroutine: it will record in the beginning
c       of the array w various types of information supplied by the
c       user.
c 
c                            Input parameters:
c
c  k - the number of Legendre expansion coefficients used to represent
c      the left singular function on each subinterval on the partition
c      of [a,b].
c  kpts - the number of Gaussian nodes used on each subinterval in the
c      nested discretization of the interval [a,b] (see ix and iwhts
c      below).  Note that the number of nodes is sufficient to evaluate
c      (to within error eps) the inner product of any two left singular
c      functions w.r.t. the weight function whtfun (see whtfun in
c      svbld).
c  nn - the number of subintervals in the partition of the interval [a,b]
c  keep - the number of elements of the array w that should be left
c      unchanged between calls to svbld_nesteva, svbld_nestev2, and
c      svbld_nestem (see).
c  iab - the index in w of the (2,nn) matrix ab of ends of subintervals
c      created.  For each i=1,2,...,nn, ab(1,i) is the left end of the
c      i-th subinterval; ab(2,i) is the right end of the i-th subinterval. 
c  ix - the index in w of the array x containing the discretization of the
c      interval [a,b], consisting of nn subintervals with kpts Gaussian
c      nodes on each.
c  iwhts - the index in w of the array whts of weights associated with
c      the discretization x.
c  icoefs - the index in w of the (nn*k,ncols) matrix coefs of left
c      singular functions, in the form of nested k-point Legendre
c      expansions.
c
c                            Output parameters:
c
c  w - The array into which the information is recorded. The data is
c      written to the first 20 elements of w, and the rest of the array
c      is left untouched. Thus, any other data stored in w must start at
c      an index greater than 20.
c

        w(1)=iab+0.1
        w(2)=ix+0.1
        w(3)=iwhts+0.1
        w(4)=icoefs+0.1
        w(5)=nn+0.1
        w(6)=k+0.1
        w(7)=kpts+0.1
        w(8)=keep+0.1
c
        return
        end        
c
c
c
c
c
        subroutine svbld_sfuns(ier,x,whts,nn,kpts,k,nfuns,
     1      fun,par1,par2,eps,coefs,lcoefs,ncols,rints,rlams,
     2      lrlams,w,lw,lused,ifsvd)
        implicit real *8 (a-h,o-z)
        dimension w(1)
c
c      This subroutine constructs the singular values and left singular
c      functions of a set of user-specified functions on the interval
c      [a,b]. It returns the first ncols singular functions in the form
c      of nested Legendre expansions; all singular functions with index
c      greater than ncols will have corresponding singular values that
c      are less than eps (user-specified).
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
c  nfuns - the number of functions to be SVD'ed
c  fun - the subroutine evaluating the functions to be SVD'ed. 
c      The calling sequence of fun must be:
c
c           fun(x,i,par1,par2,f),
c  
c      where x is the input argument where the function is to be
c      evaluated, i is the sequence number of function, f (output) is the
c      value of the i-th function at the point x, and par1 and par2 are
c      input parameters, carrying whatever information fun might need.
c
c  par1,par2 - whatever the user-supplied subroutine fun needs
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

        npts=nn*kpts
        n=nn*k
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

        lused=iww

        call svbld_sfuns0(ier,x,whts,npts,n,nn,kpts,k,nfuns,
     1      fun,par1,par2,eps,coefs,lcoefs,ncols,rints,rlams,
     2      lrlams,w(iut),w(iv),w(iswhts),w(iww),lww,lused2,ifsvd)

        lused=lused+lused2

        return
        end
c
c
c
c
c
        subroutine svbld_sfuns0(ier,x,whts,npts,n,nn,kpts,k,nfuns,
     1      fun,par1,par2,eps,coefs,lcoefs,ncols,rints,rlams,
     2      lrlams,ut,v,swhts,ww,lww,lused,ifsvd)
        implicit real *8 (a-h,o-z)
        dimension x(1),whts(1),coefs(n,1),ww(npts,1),
     1      par1(1),par2(1),ut(1),v(1),xlege(2000),whtslege(2000),
     2      rints(1),rlams(1),swhts(1)
c
        external svbldmat
c
c      This subroutine constructs the singular values and left singular
c      functions of a set of user-specified functions on the interval
c      [a,b]. It returns the first ncols singular functions in the form
c      of nested Legendre expansions; all singular functions with index
c      greater than ncols will have corresponding singular values that
c      are less than eps (user-specified).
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
c  nfuns - the number of functions to be SVD'ed
c  fun - the subroutine evaluating the functions to be SVD'ed. 
c      The calling sequence of fun must be:
c
c           fun(x,i,par1,par2,f),
c  
c      where x is the input argument where the function is to be
c      evaluated, i is the sequence number of function, f (output) is the
c      value of the i-th function at the point x, and par1 and par2 are
c      input parameters, carrying whatever information fun might need.
c
c  par1,par2 - whatever the user-supplied subroutine fun needs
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
c        . . . constuct the square roots of weights
c
        ier=0
c
        do 1100 i=1,npts
        swhts(i)=sqrt(whts(i))         
 1100 continue
c
c        conduct the Gram-Schmidt procedure on the constructed functions
c
ccc        call prinf('before mvecsvd, nfuns=*',nfuns,1)

        call mvecsvd(jer,svbldmat,fun,par1,par2,x,swhts,npts,
     1      nfuns,ifsvd,eps,ncols,rlams,lrlams,ww,lww,lused)
c
        if(jer .ne. 0) ier=jer
        if(ier .ne. 0) return       

        if(lcoefs .lt. n*ncols+10) ier=64
        if(ier .ne. 0) return       
c
        call prin2('in svbld_sfuns after mvecsvd, rlams=*',rlams,ncols)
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
        call prin2('integrals of ww evaluated in svbld_sfuns*',
     1      rints,ncols)
c
c        construct Legendre expansions of all QR-functions on all
c        elementary intervals
c
        itype=2
        call legeexps(itype,kpts,xlege,ut,v,whtslege)
        call svbld_transp(ut,kpts)
c
        do 2400 i=1,ncols
        do 2200 j=1,nn
c
        jj=(j-1)*kpts+1
        kk=(j-1)*k+1
ccc        call svbld_ma3(ut,ww(jj,i),coefs(kk,i),kpts,k)
        call svbld_legema3(ut,ww(jj,i),coefs(kk,i),kpts,k)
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
        subroutine svbld_nestem(ier,coefs,nfuns,x,vals)
        implicit real *8 (a-h,o-z)
        dimension pols(300),coefs(1)
        real *8 vals(1)
        save
c
c      this subroutine evaluates at the point x \in [a,b] the nfuns
c      functions specified by their nested Legendre expansions, whose
c      coefficients are supplied in the input array coefs. Normally, the
c      latter has been produced by a prior call to the subroutine svbld
c      (see).
c
c                    Input parameters:
c
c  coefs - the nested Legendre expansions of the singular functions
c      to be evaluated
c  nfuns - the number of functions whose expansions are stored in 
c      the array coefs; also the number of functions whose values 
c      will be returned in array vals
c  x - the point where the functions are to be evaluated; must be 
c      on the interval [a,b]
c  
c                    Output parameters:
c
c  ier - error return code. 
c           ier=0 means successful execution
c           ier=8 means that the point x is outside the interval [a,b] 
c  vals - values of the nfuns functions evaluated at the point x 
c

        ier=0
c
c       decode the beginning of the array coefs
c
        k=coefs(6)
        nn=coefs(5)
        iab=coefs(1)
        icoefs=coefs(4)
c
c       . . . find the subinterval in which the point x lives
c
        call manin_findinte(jer,x,coefs(iab),nn,intnum)

        if (jer .ne. 0) ier=1
        if (jer .eq. 8) ier=8
        if (ier .ne. 0) return
c
c       the point x lives in the interval number intnum.
c       evaluate the expansion at this point
c
        iii=iab+intnum*2-1
        u=2/(coefs(iii)-coefs(iii-1))
        v=1-coefs(iii)*u
c
        t=u*x+v
c
        jj=(intnum-1)*k+1
c
c        evaluate all Legendre polynomials of t
c
        call legepls2(t,k,pols)
c
c       evaluate all expansions
c
        do 1200 i=1,nfuns
c
        vals(i)=0
 1200 continue
c
        jj0=(intnum-1)*k
c
        call svbld_nestmatv(coefs(icoefs),k,nn,nfuns,pols,vals,jj0)

        return
        end
c
c
c
c
c
        subroutine svbld_nestmatv(coefs,k,nn,nfuns,pols,vals,jj0)
        implicit real *8 (a-h,o-z)
        dimension pols(1)
        real *8 coefs(nn*k,nfuns),vals(1)
c
        do 1600 j=1,k
c
        jj=jj0+j 
c
        do 1400 i=1,nfuns
c
        vals(i)=vals(i)+coefs(jj,i)*pols(j)
 1400 continue
 1600 continue
c
        return
        end 
c
c
c
c
c
        subroutine svbld_nesteva(ier,coefs,x,i,val,der)
        implicit real *8 (a-h,o-z)
        dimension coefs(1),pjcoefs1(310),pjcoefs2(310)
        save
        data ifcalled/0/
c
c      this subroutine evaluates at the point x \in [a,b] the i-th left
c      singular function and its derivative. The coefficients of its
c      nested Legendre expansion are provided to this subroutine as part
c      of the input array coefs.  Normally, the latter has been produced
c      by a prior call to the subroutine svbld (see).
c
c                    Input parameters:
c
c  coefs - the nested Legendre expansions of the singular functions
c      to be evaluated
c  i - the index of the function to be evaluated
c  x - the point where the functions are to be evaluated; must be 
c      on the interval [a,b]
c  
c                    Output parameters:
c
c  ier - error return code. 
c           ier=0 means successful execution
c           ier=8 means that the point x is outside the interval [a,b] 
c  val - value of the i-th function evaluated at the point x 
c  der - derivative of the i-th function evaluated at the point x 
c

        ier=0
c
c       decode the beginning of the array coefs
c
        k=coefs(6)
        nn=coefs(5)
        iab=coefs(1)
        icoefs=coefs(4)
c
c       . . . find the subinterval in which the point x lives
c
        call manin_findinte(jer,x,coefs(iab),nn,intnum)

        if (jer .ne. 0) ier=1
        if (jer .eq. 8) ier=8
        if (ier .ne. 0) return
c
c       the point x lives in the interval number intnum.
c       evaluate the expansion at this point
c
        iii=iab+intnum*2-1
        u=2/(coefs(iii)-coefs(iii-1))
        v=1-coefs(iii)*u
c
        t=u*x+v
c
        jj=(intnum-1)*k+1
        ninit=300
        if(ifcalled .eq. 1) ninit=0
        ifcalled=1
c
        iijj=(i-1)*nn*k+jj +icoefs -1
c        
        call legeFDE2(t,VAL,der,coefs(iijj),k-1,
     1    pjcoefs1,pjcoefs2,ninit)
c
        der=der*u
c
        return
        end
c
c
c
c
c
        subroutine svbld_nestev2(ier,coefs,x,i,val)
        implicit real *8 (a-h,o-z)
        dimension coefs(1),pjcoefs1(310),pjcoefs2(310)
        save
        data ifcalled/0/
c
c      this subroutine evaluates at the point x \in [a,b] the i-th left
c      singular function. The coefficients of its nested Legendre
c      expansion are provided to this subroutine as part of the input
c      array coefs.  Normally, the latter has been produced by a prior
c      call to the subroutine svbld (see).
c
c                    Input parameters:
c
c  coefs - the nested Legendre expansions of the singular functions
c      to be evaluated
c  i - the index of the function to be evaluated
c  x - the point where the functions are to be evaluated; must be 
c      on the interval [a,b]
c  
c                    Output parameters:
c
c  ier - error return code. 
c           ier=0 means successful execution
c           ier=8 means that the point x is outside the interval [a,b] 
c  val - value of the i-th function evaluated at the point x 
c

        ier=0
c
c       decode the beginning of the array coefs
c
        k=coefs(6)
        nn=coefs(5)
        iab=coefs(1)
        icoefs=coefs(4)
c
c       . . . find the subinterval in which the point x lives
c
        call manin_findinte(jer,x,coefs(iab),nn,intnum)

        if (jer .ne. 0) ier=1
        if (jer .eq. 8) ier=8
        if (ier .ne. 0) return
c
c       the point x lives in the interval number intnum.
c       evaluate the expansion at this point
c
        iii=iab+intnum*2-1
        u=2/(coefs(iii)-coefs(iii-1))
        v=1-coefs(iii)*u
c
        t=u*x+v
c
        jj=(intnum-1)*k+1
c
        ninit=300
        if(ifcalled .eq. 1) ninit=0
        ifcalled=1
c
        iijj=(i-1)*nn*k+jj +icoefs -1
        call legeexe2(t,VAL,coefs(iijj),k-1,
     1      pjcoefs1,pjcoefs2,ninit)
c
        return
        end
c
c
c
c
c
        subroutine svbldmat(i,j,f,fun,par1,par2,xs,ww)
        implicit real *8 (a-h,o-z)
        dimension xs(1),ww(1)
c
        call fun(xs(i),j,par1,par2,f)
c
        f=f*ww(i)
        return
        end
c
c
c
c
c
        subroutine svbld_move(x,y,n)
        implicit real *8 (a-h,o-z)
        dimension x(1),y(1)
c
        do 1200 i=1,n
        y(i)=x(i)
 1200 continue
        return
        end
c
c
c
c
c
        subroutine svbld_transp(a,n)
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
        subroutine svbld_legema3(ut,f,y,n,n1)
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
        subroutine svbld_ma3(at,x,y,n,n1)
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
        subroutine svbld_matv(a,x,y,n)
        implicit real *8 (a-h,o-z)
        dimension a(n,n),x(1),y(1)
c
        do 2000 i=1,n
        d=0
        do 1400 j=1,n
        d=d+a(i,j)*x(j)
 1400 continue
        y(i)=d
 2000 continue
        return
        end
