c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c        this is the end of the debugging code and the beginning 
c        of the code proper
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c 
c         This file contains 4 user-callable subroutines: manincon,
c         manin_mrg, manin_coefs_used, and manin_findinte. The following
c         is a brief description of these subroutines.
c
c   manincon - Constructs a partition of the interval [a,b] such that
c         each of the user-supplied functions is approximated to
c         precision eps, in the L^p sense, by a nested k-term Legendre
c         expansion on that partition.  Equivalently, constructs a
c         partition of the interval [a,b] such that on each subinterval,
c         each of the user-supplied functions is representable by a
c         k-term Legendre expansion to precision eps/(d^(1/p)), where d
c         is the length of the subinterval.
c
c   manin_mrg - Merges two partitions of the interval [a,b].
c
c   manin_coefs_used - Takes a user-supplied collection of functions on
c         an interval [a,b] and a partition of [a,b], and returns, for
c         each subinterval of the partition, the largest number of
c         Legendre expansion coefficients that are bigger than
c         eps/(d^(1/p)), where d is the length of the subinterval.
c 
c   manin_findinte - Finds the subinterval in the user-supplied
c         partition where the point x resides.
c
c 
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c 
c
c
        subroutine manincon(ier,a,b,k,fun,nfuns,par1,par2,
     1    eps,pinv,ifcheb,ab,lab,nn,w,lenw)
        implicit real *8 (a-h,o-z)
        dimension par1(1),ab(2,1),w(1),par2(1)
c
c      This subroutine constructs a partition of the interval [a,b] such
c      that each function in the user-provided collection (see fun
c      below) is approximated to precision eps by a nested k-term
c      Legendre expansion on that partition, in the L^p sense.
c      Equivalently, constructs a partition of the interval [a,b] such
c      that, on each subinterval, each of the user-provided functions is
c      approximated to precision eps/(d^(1/p)) by a k-term expansion in
c      Legendre polynomials, where d is the length of the subinterval.
c
c      NOTE THAT IN ALMOST ALL CASES OF INTEREST, P SHOULD BE EQUAL TO
c      EITHER 1 OR INFINITY.
c
c                       input parameters:
c
c  a,b - the ends of the interval to be subdivided
c  k - the number of term in the Legendre expansion on each subinterval
c  fun - the user-supplied functions to be represented
c      The calling sequence of fun must be:
c
c      fun(x,i,par1,par2,f),
c  
c      where x is the input argument where the function is to be
c      evaluated, i the sequence number of function, f (output) is the
c      value of the i-th function at the point x, and par1 and par2 are
c      input parameters, carrying whatever information fun might need.
c
c  nfuns - the number of functions defined by fun
c  par1,par2 - whatever the user-supplied subroutine fun needs
c  eps - the accuracy to which the nested Legendre expansion must
c      represent the user-supplied functions (in the L^p sense)
c  pinv - a real number 1/p, determining the L^p space in which the
c      functions will be approximated.  
c
c      IN MOST CASES, THIS PARAMETER SHOULD BE SET EITHER TO 1
c      (CORRESPONDING TO L^1) OR 0 (CORRESPONDING TO L^\INFTY).
c
c  ifcheb - a flag determining whether or not Chebyshev polynomials are
c       used to determine the partition, instead of Legendre polynomials.
c         ifcheb .le. 0 means that Legendre polynomials are used
c         ifcheb .ge. 1 means that Chebyshev polynomials are used
c  lab - the length of the user-provided array ab (see below)
c  w - the work array to be used by the subroutine. It must be at least
c      2*k**2+45*k+280 + 20 000 real *8 locations long.
c  lenw - the length of the array w
c
c                       output parameters:
c
c  ier - error return code. 
c         ier=0 means successful execution
c         ier=4 means that the space allocated in the array w is
c             insufficient
c         ier=8 means that the space allocated in the array ab is
c             insufficient
c  ab - the array of ends of subintervals created. For each i=1,2,...,nn,
c     ab(1,i) is the left end of the i-th subinterval; ab(2,i) is
c     the right end of the i-th subinterval
c  nn - the number of subintervals created on the interval [a,b];
c     also 1/2 the number of entries in the array ab (see above)
c

c
c        one after another, construct the subdivisions 
c        of the interval [a,b] corresponding to the 
c        user-specified functions to be integrated, and merge 
c        all these intervals
c
c        . . . initialize the merging process
c
        call prinf('entered manincon, lenw=*',lenw,1)
        call prin2('and pinv=',pinv,1)
cc        stop

        ier=0
        ipar1=1
        ifinit=1
c
        iw=1
        lw=2*k**2+45*k+280
c
        iab1=iw+lw
        lab1=lenw-iab1-2
c
c
         call manin1con(jer,a,b,k,fun,ipar1,par1,par2,eps,
     1      pinv,ifcheb,w(iab1),lab1,nn1,labused,w(iw),ifinit)

ccc        call prin2('after manin1con, ab=*',w(iab1),nn1*2)
        call prinf('in manincon, i=*',1,1)
ccc        call prinf('and nn1=*',nn1,1)

c
        if(jer .ne. 0) then
            ier=4
            return
        endif
c
c
        if (nfuns .gt. 1) goto 1200

        if(lab .lt. nn1*2+10) then
            ier=8
            return
        endif

        call manin_arrmove(w(iab1),ab,nn1*2)
ccc        call prinf('labused=*',labused,1)
ccc        call prinf('nn=*',nn1,1)
        nn=nn1
        return

 1200 continue

c
c        . . . merge
c
        ii=0
        do 2000 i=2,nfuns
c
ccc        call prinf('in manincon, i=*',i,1)
        ii=ii+1
        if (ii .eq. 10) then
            call prinf('in manincon, i=*',i,1)
            ii=0
        end if
c
        ipar1=i
        ifinit=0
c
        iab2=iab1+nn1*2+2
        lab2=lenw-iab2-2
c
c
         call manin1con(jer,a,b,k,fun,ipar1,par1,par2,eps,
     1      pinv,ifcheb,w(iab2),lab2,nn2,labused,w(iw),ifinit)

ccc        call prinf('before merge, nn2=*',nn2,1)
c
        if(jer .ne. 0) then
            ier=4
            return
        endif

c
        iab3=iab2+nn2*2+2           
        lab3=(nn1+nn2)*2+4
c
        iww=iab3+lab3         
        lleft=lenw-iww-2
ccc        call prinf('in manincon, lleft=*',lleft,1)
        if(lleft .gt. (nn1+nn2)*2+4) goto 1600
        ier=4
        return
 1600 continue
c
        call  manin_mrg(w(iab1),nn1,w(iab2),nn2,
     1      w(iab3),nn3,w(iww))
c
        call manin_arrmove(w(iab3),w(iab1),nn3*2)
        nn1=nn3
c
 2000 continue
c
        if(lab .lt. nn3*2+10) then
            ier=8
            return
        endif

        call manin_arrmove(w(iab3),ab,nn3*2)
        nn=nn3
c
        return
        end
c
c
c
c
c
        subroutine manin_mrg(ab1,nn1,ab2,nn2,ab3,nn3,w)
        implicit real *8 (a-h,o-z)
        dimension w(1),ab1(1),ab2(1),ab3(1)
c
c      This subroutine merges the user-provided partitions to get one
c      single partition that is as dense as either of the original ones.
c
c                        input parameters:
c
c  ab1 - the array of ends of subintervals in the first partition. For each
c     i=1,2,...,nn1, ab1(1,i) is the left end of the i-th subinterval;
c     ab1(2,i) is the right end of the i-th subinterval
c  nn1 - the number of subintervals in the first partition; also 1/2 the
c     number of entries in the array ab1 (see above)
c  ab2 - the array of ends of subintervals in the second partition
c  nn2 - the number of subintervals in the second partition
c
c                        work arrays:
c
c  w - must be at least (nn1+nn2)*2+2 real *8 elements long
c
c                        output parameters:
c
c  ab3 - the array of ends of subintervals in the merged partition
c  nn3 - the number of subintervals in the merged partition
c

c
c        . . . merge the arrays ab1,ab2 (both left and right ends) 
c              into one long array with non-decreasing elements
c
        call manin_twomrg(ab1,nn1*2,ab2,nn2*2,w)
c
c        now, scan the obtained merged array and discard repeating 
c        elements 
c
        nnn=nn1*2+nn2*2
        ii=1
        ab3(ii)=w(1)
        do 1400 i=2,nnn
        if(w(i) .eq. w(i-1)) goto 1400
        ii=ii+1
        ab3(ii)=w(i)
 1400 continue
c
c       now, duplicate all interior elements in array ab3
c
        w(1)=ab3(1)
        iii=1
        do 1600 i=2,ii-1
        iii=iii+1
        w(iii)=ab3(i)
        iii=iii+1
        w(iii)=ab3(i)
 1600 continue
        w(iii+1)=ab3(ii)
        iii=iii+1
c
c       copy the final array to where it belongs
c
        nn3=iii/2
        do 1800 i=1,iii
        ab3(i)=w(i)
 1800 continue
        return
        end
c
c
c
c
c
        subroutine manin_twomrg(a,na,b,nb,c)
        implicit real *8 (a-h,o-z)
        real *8  a(1),b(1),c(1)
c
c       merge the sorted arrays ia, ib obtaining the sorted array ic
c
        ia=1
        ib=1
        ic=1
c
        do 1600 i=1,na+nb
        ic=i
c
        if(a(ia) .gt. b(ib) ) goto 1200
        c(i)=a(ia)
        ia=ia+1
        goto 1400
c
 1200 continue
        c(i)=b(ib)
        ib=ib+1
 1400 continue
c
        if(ib .gt. nb) goto 1800
        if(ia .gt. na) goto 2200
 1600 continue
c
 1800 continue
c
c       we have run out of elemnets in b. finish off the array a
c
        do 2000 i=1,na-ia+1
        c(ic+i)=a(ia+i-1)
 2000 continue
        return
c
 2200 continue
c
c       we have run out of elements in a. finish off the array b
c
        do 2400 i=1,nb-ib+1
        c(ic+i)=b(ib+i-1)
 2400 continue
        return
        end
c
c
c
c
c
         subroutine manin1con(ier,a,b,k,fun,ipar1,par1,
     1    par2,eps,pinv,ifcheb,ab,lab,nn,labused,w,ifinit)
        implicit real *8 (a-h,o-z)
        dimension w(1),par1(1),par2(1),ab(2,1)
c
c      This subroutine constructs a partition of the interval [a,b] such
c      that, on each subinterval, the user-provided function given by
c      the subroutine fun (see description below) is approximated to
c      precision eps/(d^(1/p)) by a k-term expansion in Legendre
c      polynomials, where d is the length of the subinterval.
c
c
c                          input parameters:
c
c  a,b - the ends of the interval to be subdivided
c  k - the number of term in the Legendre expansion on each subinterval
c  fun - the user-supplied function to be represented
c      The calling sequence of fun must be:
c
c      fun(x,i,par1,par2,f),
c  
c      where x is the input argument where the function is to be
c      evaluated, i the sequence number of function, f (output) is the
c      value of the i-th function at the point x, and par1 and par2 are
c      input parameters, carrying whatever information fun might need.
c
c  ipar1 - the sequence number of the function to be evaluated
c  par1,par2 - whatever the user-supplied subroutine fun needs
c  eps - the accuracy to which the nested Legendre expansion must represent 
c     the user-supplied function (in the L^p sense)
c  pinv - a real number 1/p, determining the L^p space in which the
c     functions will be approximated
c  ifcheb - a flag determining whether or not Chebyshev polynomials are
c       used to determine the partition, instead of Legendre polynomials.
c         ifcheb .le. 0 means that Legendre polynomials are used
c         ifcheb .ge. 1 means that Chebyshev polynomials are used
c  lab - the length of the user-provided array ab (see below)
c  w - the work array to be used by the subroutine. It must be at least
c     2*k**2+45*k+280 real *8 locations long.
c  ifinit - the index telling the subroutine whether it should construct
c     the parameter w (see above), or view it as an input parameter.
c     In the latter case, this  must have been created by a prior call 
c     to this subroutine with the same parameter k.
c     ifinit=1 means that the parameter w will be created. 
c     ifinit=0 means that the parameter w will be viewed 
c     as an input parameter.
c
c                     output parameters:
c
c  ier - error return code. 
c         ier=0 means successful execution
c         ier=4 means that the space allocated in the array ab is
c             insufficient
c  ab - the array of ends of subintervals created. For each i=1,2,...,nn,
c     ab(1,i) is the left end of the i-th subinterval; ab(2,i) is
c     the right end of the i-th subinterval
c  nn - the number of subintervals created on the interval [a,b];
c     also 1/2 the number of entries in the array ab (see above)
c  labused - the total amount of space used by the subroutine in the
c     array ab; note that normally, it  is somewhat greater than 
c     the expected nn*2; The difference is not large, but should
c     be taken into account when allocating memory.
c  w - the array containing the data used by the subroutine, 
c     It is only an output parameter if the user has set the 
c     parameter ifinit (see above) to 1. Otherwise, it is an input 
c     parameter, and must have been created  by a prior call to 
c     this subroutine. Note that it should not be altered between 
c     consecutive calls to this subroutine; the piece used by this
c     subroutine is 2*k**2+45*k+280 real *8 locations long.
c

c
c       . . . allocate memory for the subroutine manin1con0
c
        ier=0
c
        it=1
        lt=(k+10)+2
c
        ix=it+lt
        lx=(k+10)+2
c
        if=ix+lx
        lf=(k+10)+2
c
        icoefs=if+lf
        lcoefs=(k+10)+2
c
        iwhts=icoefs+lcoefs
        lwhts=(k+10)+2
c
        iut=iwhts+lwhts
        lut=(k+10)**2 +10
c
        iv=iut+lut
        lv=(k+10)**2 +10
c
c       recursively subdivide the interval [a,b] into subintervals
c       such that on each of them, the k-point Gaussian rule 
c       will obtain the accuracy epc
c
         call manin1con0(ier,a,b,k,fun,ipar1,par1,par2,eps,pinv,
     1    ifcheb,ab,lab,nn,labused,w(it),w(iut),w(iv),w(iwhts),w(ix),
     2    w(if),w(icoefs),ifinit)

        return
        end  
c
c
c
c
c
         subroutine manin1con0(ier,a,b,k,fun,ipar1,par1,par2,
     1    eps,pinv,ifcheb,ab,lab,nn,labused,t,ut,v,whts,x,f,
     2    coefs,ifinit7)
        implicit real *8 (a-h,o-z)
        dimension t(1),ut(k+10,k+10),v(k+10,k+10),whts(1),x(1),
     1      f(1),coefs(1),par1(1),par2(1),ab(2,1)
        equivalence (rea,intint)
c
c      This subroutine constructs a partition of the interval [a,b] such
c      that, on each subinterval, the user-provided function given by
c      the subroutine fun (see description below) is approximated to
c      precision eps/(d^(1/p)) by a k-term expansion in Legendre
c      polynomials, where d is the length of the subinterval.
c
c
c                          input parameters:
c
c  a,b - the ends of the interval to be subdivided
c  k - the number of term in the Legendre expansion on each subinterval
c  fun - the user-supplied function to be represented
c      The calling sequence of fun must be:
c
c      fun(x,i,par1,par2,f),
c  
c      where x is the input argument where the function is to be
c      evaluated, i the sequence number of function, f (output) is the
c      value of the i-th function at the point x, and par1 and par2 are
c      input parameters, carrying whatever information fun might need.
c
c  ipar1 - the sequence number of the function to be evaluated
c  par1,par2 - whatever the user-supplied subroutine fun needs
c  eps - the accuracy to which the nested Legendre expansion must represent 
c     the user-supplied function (in the L^p sense)
c  pinv - a real number 1/p, determining the L^p space in which the
c     functions will be approximated
c  ifcheb - a flag determining whether or not Chebyshev polynomials are
c       used to determine the partition, instead of Legendre polynomials.
c         ifcheb .le. 0 means that Legendre polynomials are used
c         ifcheb .ge. 1 means that Chebyshev polynomials are used
c  lab - the length of the user-provided array ab (see below)
c  t - the k+10 Gaussian nodes on the interval [-1,1]. This is only an 
c     input parameter is ifinit7 (see below) has been set to 0;
c     otherwise, it is an output parameter.
c  ut - the TRANSPOSE of the (k+10) * (k+10) matrix converting the
c     values of a polynomial of order k+9 at k+10 legendre nodes into
c     the coefficients of its legendre expansion. This is only an input
c     parameter is ifinit7 (see below) has been set to 0; otherwise, it
c     is an output parameter.
c  v - the (k+10) * (k+10) matrix converting the coefficients
c     of an (k+10)-term legendre expansion into its values at k+10
c     legendre nodes (note that v is the inverse of u). This is only an
c     input parameter is ifinit7 (see below) has been set to 0;
c     otherwise, it is an output parameter.
c  whts - the Gaussian quadrature weights (k+10 of them).  This is only 
c     an input parameter is ifinit7 (see below) has been set to 0; 
c     otherwise, its an output parameter.
c  ifinit7 - the index telling the subroutine whether it should construct
c     the parameters t,ut,v,whts  (see above), or view them as input
c     parameters.  In the latter case, they must have been created by a
c     prior call to this subroutine with the same parameter k.
c     ifinit7=1 means that the parameters t,ut,v,whts will be created. 
c     ifinit7=0 means that the parameters t,ut,v,whts will be viewed 
c     as input parameters.
c
c                     output parameters:
c
c  ier - error return code. 
c         ier=0 means successful execution
c         ier=4 means that the space allocated in the array ab is
c             insufficient
c  ab - the array of ends of subintervals created. For each i=1,2,...,nn,
c     ab(1,i) is the left end of the i-th subinterval; ab(2,i) is
c     the right end of the i-th subinterval
c  nn - the number of subintervals created on the interval [a,b];
c     also 1/2 the number of entries in the array ab (see above)
c  labused - the total amount of space used by the subroutine in the
c     array ab; note that normally, it  is somewhat greater than 
c     the expected nn*2; The difference is not large, but should
c     be taken into account when allocating memory.
c  t,ut,v,whts - are only output is the parameter ifinit7 (see above)
c     has been set by the user to 1.
c  x - the Gaussian nodes on the interval [a,b]
c  f - the values of the user-specified function fun at
c     the nodes x
c  coefs - the coefficients of the Legendre expansion of the 
c     function fun on the interval [a,b]
c

c
c       . . . start the recursive subdivision process
c
        ab(1,1)=a
        ab(2,1)=b
        nn=0
        ifinit=ifinit7
        istore=1
        ier=0
c
c       recursively subdivide the intervals till none need 
c       to be subdivided
c
        labused=0
        do 2000 i=1,1 000 000
c
        nn=nn+1
c
c       check if any more intervals need to be subdivided
c
        if(nn .gt. istore) goto 2200        
c
c       check if this interval needs to be subdivided
c
        call manin_ifsplit(isplit,ab(1,nn),ab(2,nn),k,fun,ipar1,par1,
     1    par2,eps,pinv,ifcheb,t,ut,v,whts,x,f,coefs,ifinit)
c
        ifinit=0
c
        if(isplit .eq. 0) goto 2000
c
c       this interval needs to be subdivided. act accordingly
c
        if(labused .lt. istore*2+4) labused=istore*2+4
        if(istore*2 +4 .lt. lab) goto 1800
        ier=4
        return
 1800 continue
c
        istore=istore+1
        ab(1,istore)=ab(1,nn)
        ab(2,istore)=(ab(1,nn)+ab(2,nn))/2
c
        istore=istore+1
        ab(1,istore)=ab(2,istore-1)
        ab(2,istore)=ab(2,nn)
c
        intint=9654236
        ab(1,nn)=rea
        ab(2,nn)=1.0d35
 2000 continue
 2200 continue
c
        nn=nn-1
c
c       scan the intervals we have created, discarding those that have kids
c
        ii=0
        do 2400 i=1,nn
        rea=ab(1,i)
c       
        if( (ab(2,i) .gt. 1.0d34 ) .and. 
     1      (intint .eq. 9654236) ) goto 2400
        ii=ii+1
        ab(1,ii)=ab(1,i)
        ab(2,ii)=ab(2,i)
 2400 continue
        nn=ii
c
c        bubble-sort the array ab
c
        call maninbubble(ab,nn)

        return
        end  

c
c
c
c
c
        subroutine maninbubble(ab,nn)
        implicit real *8 (a-h,o-z)
        dimension ab(2,1)
c
c       sort the array ab with respect to the first coordinate
c
        do 2000 i=1,nn
        do 1200 j=1,i-1
        if(ab(1,i) .ge. ab(1,j) ) goto 1200
        d=ab(1,i)
        ab(1,i)=ab(1,j)
        ab(1,j)=d
c
        d=ab(2,i)
        ab(2,i)=ab(2,j)
        ab(2,j)=d
 1200 continue
 2000 continue
        return
        end
c
c
c
c
c
        subroutine manin_ifsplit(isplit,a,b,k,fun,ipar1,par1,
     1    par2,eps,pinv,ifcheb,t,ut,v,whts,x,f,coefs,ifinit)
        implicit real *8 (a-h,o-z)
        dimension t(1),ut(k+10,k+10),v(k+10,k+10),whts(1),x(1),
     1      f(1),coefs(1),par1(1),par2(1)
c
c      this subroutine determines whether a k-term Legendre expansion
c      of the user-supplied function f on the interval [a,b] represents
c      it with accuracy eps/(d^(1/p)), where d=b-a.
c
c                          input parameters:
c
c  a,b - the ends of the interval on which the approximation is checked
c  k - the order of the approximation for which the accuracy is checked
c  fun - the user-supplied function for which the accuracy is checked
c     The calling sequence of fun must be:
c
c     fun(x,i,par1,par2,f),
c 
c     where x is the input argument where the function is to be
c     evaluated, f (output) is the value of the i-th function at x, and
c     par1,par2 are both input parameters, carrying whatever information
c     fun might need.
c
c  ipar1 - the index i used by the subroutine fun
c  par1,par2 - whatever the user-supplied subroutine fun needs
c  eps - the accuracy to which the Legendre expansion must represent 
c     the user-supplied function for this subroutine to decide that 
c     the representation is accurate
c  pinv - a real number 1/p, determining the L^p space in which the
c     functions will be approximated
c  ifcheb - a flag determining whether or not Chebyshev polynomials are
c     used to determine the partition, instead of Legendre polynomials.
c         ifcheb .le. 0 means that Legendre polynomials are used
c         ifcheb .ge. 1 means that Chebyshev polynomials are used
c  t - the k+10 Gaussian nodes on the interval [-1,1]. This is only an 
c     input parameter is ifinit (see below) has been set to 0;
c     otherwise, it is an output parameter.
c  ut - the TRANSPOSE of the (k+10) * (k+10) matrix converting the
c     values of a polynomial of order k+9 at k+10 legendre nodes into
c     the coefficients of its legendre expansion. This is only an input
c     parameter is ifinit (see below) has been set to 0; otherwise, it
c     is an output parameter.
c  v - the (k+10) * (k+10) matrix converting the coefficients
c     of an (k+10)-term legendre expansion into its values at k+10
c     legendre nodes (note that v is the inverse of u). This is only an
c     input parameter is ifinit (see below) has been set to 0;
c     otherwise, it is an output parameter.
c  whts - the Gaussian quadrature weights (k+10 of them).  This is only 
c     an input parameter is ifinit (see below) has been set to 0; 
c     otherwise, its an output parameter.
c  ifinit - the index telling the subroutine whether it should construct
c     the parameters t,ut,v,whts (by calling the subroutine legeexps),
c     or view them as input parameters. In the latter case, these 
c     must have been created by a prior call to this subroutine (or to 
c     subroutine legeexps, for an adventurous and creative user).
c     ifinit=1 means that the parameters t,ut,v,whts will be created. 
c     ifinit=0 means that the parameters t,ut,v,whts will be viewed 
c     as input parameters. 
c
c                     output parameters:
c
c  isplit - the variable indicating whether or not the interval should
c     be subdivided further.
c     isplit=0 indicates that the k-term Legendre expansion is accurate
c         to precision eps, and the interval does not need to be subdivied.
c     isplit=4 indictates that the interval should be subdivided further.
c  t,ut,v,whts - are only output if the parameter ifinit (see above)
c     has been set by the user to 1.
c  x - the Gaussian nodes on the interval [a,b]
c  f - the values of the user-specified function funget at
c     the nodes x
c  coefs - the coefficients of the Legendre expansion of the 
c     function f on the interval [a,b]
c

c
c       . . . if need be, construct the gaussian nodes on the 
c             interval [-1,1], and the matrix converting the values
c             of the function at these nodes into coefficients of 
c             its legendre expansion
c
        d=b-a

        eps2=eps/d**pinv
ccc        call prin2('in manin_ifsplit, eps/d**pinv=',eps2,1)
c
        if(ifinit .eq. 0) goto 1200
c      
        itype=2

        if(ifcheb .lt. 1) then
ccc            call prinf('creating legendre nodes!!!',0,0)
            call legeexps(itype,k+10,t,ut,v,whts)
        else
ccc            call prinf('creating practical chebyshev nodes!!!',0,0)
            call chebexps_pract(itype,k+10,t,ut,v,whts)
        endif

        call manin_transp(ut,k+10)
c
 1200 continue
c
c        discretize the interval and evaluate the
c        user-supplied function at its nodes
c     
        alpha=(b-a)/2
        beta=(b+a)/2
c
        do 1400 i=1,k+10
        x(i)=alpha*t(i)+beta       
        call fun(x(i),ipar1,par1,par2,f(i) )
 1400 continue
ccc        call prin2('in ifsplit, x=*',x,k+10)
ccc        call prin2('and f=*',f,k+10)
c
c        construct the legendre expansion of the function on
c        the interval
c
ccc        call manin_ma2(ut,f,coefs,k+10,k+1,k+10)
        call manin_legema2(ut,f,coefs,k+10,k+1,k+10)

ccc        call prin2('in manin_ifsplit, coefs=',coefs,k+10)
ccc        call prinf('and ipar1=',ipar1,1)
c

c
c        scan the coefficients and see if the last 10
c        of them are small
c
        isplit=0
c
c
        do 1800 i=1,10
        d=abs(coefs(k+i))

        if(d .gt. eps2) then
            isplit=4
            goto 2200
        endif
c
 1800 continue
c
 2200 continue
c
ccc        call prinf('in manin_ifsplit, isplit=',isplit,1)
c
        return
        end
c 
c 
c 
c 
c  
        subroutine manin_coefs_used(ab,nn,k,fun,nfuns,par1,par2,
     1      eps,pinv,ifcheb,ks,kmax,w)
        implicit real *8 (a-h,o-z)
        dimension w(1)
c
c      This subroutine takes a user-supplied collection of functions
c      (see fun below) and a partition (see ab below) as inputs. For
c      each subinterval in the partition, it constructs the Legendre
c      expansion of each function in the collection, and returns the
c      maximum number of Legendre expansion coefficients bigger than
c      eps/(d^(1/p)), where d is the length of the subinterval, with the
c      maximum taken over all of the functions in the collection.
c
c      NOTE THAT IN ALMOST ALL CASES OF INTEREST, P SHOULD BE EQUAL TO
c      EITHER 1 OR INFINITY.
c
c                       input parameters:
c
c  ab - the array of ends of subintervals in the partition. For 
c      each i=1,2,...,nn, ab(1,i) is the left end of the i-th
c      subinterval; ab(2,i) is the right end of the i-th subinterval
c  nn - the number of subintervals on the interval [a,b]; also 1/2 the
c      number of entries in the array ab (see above)
c  k - the number of Legendre expansion coefficients to check on each
c      subinterval
c  fun - the user-supplied function to check on the partition ab.
c      The calling sequence of fun must be:
c
c      fun(x,i,par1,par2,f),
c  
c      where x is the input argument where the function is to be
c      evaluated, i the sequence number of function, f (output) is the
c      value of the i-th function at the point x, and par1 and par2 are
c      input parameters, carrying whatever information fun might need.
c
c  nfuns - the number of functions defined by fun
c  par1,par2 - whatever the user-supplied subroutine fun needs
c  eps - the accuracy determining when a coefficient is said to be zero;
c      on a subinterval of length d, an expansion coefficient is
c      considered to be zero if it is smaller than eps/(d^(1/p)).
c  pinv - a real number 1/p
c  ifcheb - a flag determining whether or not Chebyshev polynomial
c      expansion coefficients are counted, instead of Legendre
c      polynomial expansion coefficients.
c         ifcheb .le. 0 means that Legendre polynomials are used
c         ifcheb .ge. 1 means that Chebyshev polynomials are used
c  w - the work array to be used by the subroutine. It must be at least
c      2*k**2+6*k+32 + 3*nn/2+30 real *8 locations long.
c
c                       output parameters:
c
c  ks - an array of integers of length nn, where ks(i) is the maximum
c      number of coefficients bigger than eps/(d^(1/p)) in the Legendre
c      expansions of any of the user-supplied functions on the i-th
c      subinterval, where d is the length of the subinterval.  At most k
c      coefficients are checked on each subinterval (see above).
c  kmax - the largest element in the array ks; provided for the user's
c      convenience.
c

c
c        . . . allocate memory and prepare for merging
c
        ipar1=1
        ninire=2

        iww=1
        lww=2*k**2+6*k+32

        iks1=iww+lww
        lks1=nn/ninire+10

        iks2=iks1+lks1
        lks2=nn/ninire+10

        iks3=iks2+lks2
        lks3=nn/ninire+10

        ipar1=1
        ifinit=1

        call manin_1coefs_used(ab,nn,k,fun,ipar1,par1,par2,eps,
     1      pinv,ifcheb,w(iks1),w(iww),ifinit)
        
        call prinf('in manin_coefs_used, i=*',1,1)
ccc        call prinf('and ks1=',w(iks1),nn)
c
c        . . . merge
c
        ii=0
        do 2000 i=2,nfuns
c
ccc        call prinf('in manin_coefs_used, i=*',i,1)
        ii=ii+1
        if (ii .eq. 10) then
            call prinf('in manin_coefs_used, i=*',i,1)
            ii=0
        end if

        ipar1=i
        ifinit=0

        call manin_1coefs_used(ab,nn,k,fun,ipar1,par1,par2,eps,
     1      pinv,ifcheb,w(iks2),w(iww),ifinit)

ccc        call prinf('before merge, ks2=',w(iks2),nn)

        call manin_coefs_used_mrg(nn,w(iks1),w(iks2),w(iks3))
        call manin_iarrmove(w(iks3),w(iks1),nn)

 2000 continue

        call manin_iarrmove(w(iks1),ks,nn)
        call manin_imaxelt(ks,nn,kmax)

        return
        end
c
c
c
c
c
        subroutine manin_imaxelt(ia,n,imax)
        implicit real *8 (a-h,o-z)
        dimension ia(1)

        imax=ia(1)
        do 1200 i=2,n
        if (imax .lt. ia(i)) imax=ia(i)
 1200 continue

        return
        end
c
c
c
c
c
        subroutine manin_coefs_used_mrg(nn,ks1,ks2,ks3)
        implicit real *8 (a-h,o-z)
        dimension ks1(1),ks2(1),ks3(1)

        do 1200 i=1,nn
        ks3(i)=max(ks1(i),ks2(i))
 1200 continue

        return
        end
c
c
c
c
c
        subroutine manin_1coefs_used(ab,nn,k,fun,ipar1,par1,par2,eps,
     1      pinv,ifcheb,ks,w,ifinit)
        implicit real *8 (a-h,o-z)
        dimension w(1)
        external fun
c
c                       input parameters:
c
c  ab - the array of ends of subintervals in the partition. For 
c      each i=1,2,...,nn, ab(1,i) is the left end of the i-th
c      subinterval; ab(2,i) is the right end of the i-th subinterval
c  nn - the number of subintervals on the interval [a,b]; also 1/2 the
c      number of entries in the array ab (see above)
c  k - the number of Legendre expansion coefficients to check on each
c      subinterval
c  fun - the user-supplied function to check on the partition ab.
c      The calling sequence of fun must be:
c
c      fun(x,i,par1,par2,f),
c  
c      where x is the input argument where the function is to be
c      evaluated, i the sequence number of function, f (output) is the
c      value of the i-th function at the point x, and par1 and par2 are
c      input parameters, carrying whatever information fun might need.
c
c  ipar1 - the sequence number of the function defined by fun
c  par1,par2 - whatever the user-supplied subroutine fun needs
c  eps - the accuracy determining when a coefficient is said to be zero;
c      on a subinterval of length d, an expansion coefficient is
c      considered to be zero if it is smaller than eps/(d^(1/p)).
c  pinv - a real number 1/p
c  ifcheb - a flag determining whether or not Chebyshev polynomial
c      expansion coefficients are counted, instead of Legendre
c      polynomial expansion coefficients.
c         ifcheb .le. 0 means that Legendre polynomials are used
c         ifcheb .ge. 1 means that Chebyshev polynomials are used
c  w - the work array to be used by the subroutine. It must be at least
c      2*k**2+6*k+32 real *8 locations long.
c  ifinit - the index telling the subroutine whether it should construct
c     the parameter w (see above), or view it as an input parameter.
c     In the latter case, this  must have been created by a prior call 
c     to this subroutine with the same parameter k.
c     ifinit=1 means that the parameter w will be created. 
c     ifinit=0 means that the parameter w will be viewed 
c     as an input parameter.
c
c                       output parameters:
c
c  ks - an array of integers of length nn, where ks(i) is the maximum
c      number of coefficients bigger than eps/(d^(1/p)) in the Legendre
c      expansions of any of the user-supplied functions on the i-th
c      subinterval, where d is the length of the subinterval.  At most k
c      coefficients are checked on each subinterval (see above).
c  w - the array containing the data used by the subroutine, 
c      It is only an output parameter if the user has set the 
c      parameter ifinit (see above) to 1. Otherwise, it is an input 
c      parameter, and must have been created  by a prior call to 
c      this subroutine. Note that it should not be altered between 
c      consecutive calls to this subroutine; the piece used by this
c      subroutine is 2*k**2+6*k+32 real *8 locations long.
c

c
c       . . . allocate memory for the subroutine manin_1coefs_used0
c
        ier=0
c
        it=1
        lt=k+2
c
        ix=it+lt
        lx=k+2
c
        if=ix+lx
        lf=k+2
c
        if2=if+lf
        lf2=k+2
c
        icoefs=if2+lf2
        lcoefs=k+2
c
        iwhts=icoefs+lcoefs
        lwhts=k+2
c
        iut=iwhts+lwhts
        lut=k**2 +10
c
        iv=iut+lut
        lv=k**2 +10

        call manin_1coefs_used0(ab,nn,k,fun,ipar1,par1,par2,
     1      eps,pinv,ifcheb,ks,w(it),w(iut),w(iv),w(iwhts),w(ix),
     2      w(if),w(if2),w(icoefs),ifinit)

        return
        end
c
c
c
c
c
        subroutine manin_1coefs_used0(ab,nn,k,fun,ipar1,par1,par2,
     1      eps,pinv,ifcheb,ks,t,ut,v,whts,x,f,f2,coefs,ifinit)
        implicit real *8 (a-h,o-z)
        dimension x(1),t(1),f(1),f2(1),coefs(1),ks(1),ab(2,1)


        if(ifinit .eq. 0) goto 1200
c      
        itype=2

        if(ifcheb .lt. 1) then
ccc            call prinf('creating legendre nodes!!!',0,0)
            call legeexps(itype,k,t,ut,v,whts)
        else
ccc            call prinf('creating practical chebyshev nodes!!!',0,0)
            call chebexps_pract(itype,k,t,ut,v,whts)
        endif

        call manin_transp(ut,k)
c
 1200 continue

        do 2200 mm=1,nn
        
        a=ab(1,mm)
        b=ab(2,mm)

        d=b-a
        eps2=eps/d**pinv
c
c        discretize the interval and evaluate the
c        user-supplied function at its nodes
c     
        alpha=(b-a)/2
        beta=(b+a)/2
c
        do 1400 i=1,k
        x(i)=alpha*t(i)+beta       
        call fun(x(i),ipar1,par1,par2,f(i) )
 1400 continue

c
c        construct the legendre expansion of the function on
c        the interval
c
ccc        call manin_debug_arr(coefs,k)


        k0=max(1,k-9)
        kf=k
ccc        call prinf('k0=',k0,1)
ccc        call prinf('kf=',kf,1)

        call manin_arrmove(f,f2,k)
        call manin_legema2(ut,f2,coefs,k,k0,kf)

ccc        call prin2('in manin_1coefs_used, coefs=*',coefs,k)
ccc        call prin2('and eps2=*',eps2,1)
c
c        scan the coefficients and see how many of them are
c        small
c
        do 1800 i=k,1,-1

        if(i .lt. k0) then
            k0=max(1,i-9)
            kf=i

            call manin_arrmove(f,f2,k)
            call manin_legema2(ut,f2,coefs,k,k0,kf)

ccc            call prinf('running manin_legema2 for k0=',k0,1)
ccc            call prinf('and kf=',kf,1)
ccc            call prin2('now, coefs=*',coefs,k)
        endif

        ddd=abs(coefs(i))

        if(ddd .gt. eps2) then
            ks(mm)=i
            goto 2200
        endif
c
 1800 continue
        ks(mm)=0
c
 2200 continue
c

        return
        end
c
c
c
c
c
        subroutine manin_findinte(ier,x,ab,nn,intnum)
        implicit real *8 (a-h,o-z)
        dimension ab(2,nn)
c
c       This subroutine finds the subinterval in the partition ab where
c       the point x resides.
c
c                       input parameters:
c
c  x - the point for which the enclosing interval will be found
c  ab - the array of ends of subintervals in the partition of the
c       interval [a,b]. For each i=1,2,...,nn, ab(1,i) is the left end
c       of the i-th subinterval; ab(2,i) is the right end of the i-th
c       subinterval
c  nn - the number of subintervals in the interval [a,b]; also 1/2 the
c       number of entries in the array ab (see above)
c
c                       output parameters:
c
c  ier - error return code. 
c         ier=0 means successful execution
c         ier=8 means that the point x is not in the interval [a,b]
c  intnum - the index of the subinterval where the point x resides.
c       Specifically, ab(intnum,1) .le. x .le. ab(intnum,2).
c
        save
        data intold/-10/,ithresh/10/

c
c        check if the point is in interval at all
c
        if( (x .lt. ab(1,1)) .or. (x .gt. ab(2,nn)) ) then
            ier=8
            return
        endif

c
c        check if the point is on the same subinterval as the preceding one
c
        ier=0
        if(intold .lt. 0 .or. intold .gt. nn) goto 2000
c
ccc        call prinf('in manin_findinte, intold=',intold,1)
        intnum=intold
        if( (x .ge. ab(1,intnum) ) .and. (x .le. ab(2,intnum) ) ) return
c
c        check if it's in the next subinterval or the previous subinterval
c
        if (intold .eq. nn) goto 1700
c
        intnum=intold+1
        if( (x .ge. ab(1,intnum) ) .and. (x .le. ab(2,intnum) ) ) then
ccc            call prinf('x is in the next interval...',0,0)
            intold=intnum
            return
        endif
 1700 continue
c
c
        if (intold .eq. 1) goto 1800
c
        intnum=intold-1
        if( (x .ge. ab(1,intnum) ) .and. (x .le. ab(2,intnum) ) ) then
ccc            call prinf('x is in the previous interval...',0,0)
            intold=intnum
            return
        endif
 1800 continue

 2000 continue
c
c      the point is not on the same subinterval or the adjacent
c      subintervals. If nn is less than ithresh, use direct scan to find
c      the proper interval
c
ccc        call prinf('x is not near the old interval...',0,0)
        if(nn .gt. ithresh) goto 3000
ccc        goto 3000
c
ccc        call prinf('using direct search...',0,0)
c
        if(x .lt. ab(1,1)) then
            ier=8
            return
        endif
c
        do 2200 j=1,nn
c
        intnum=j
c
        if(ab(2,j) .ge. x) goto 2400
 2200 continue
c
        ier=8
        return
 2400 continue
c
        intold=intnum
        return
c
 3000 continue
c
c      The point is not on the same subinterval or the adjacent
c      subintervals, and nn is greater than ithresh; use bisection to
c      find the proper interval
c
ccc        call prinf('using bisection...',0,0)

        i1=1
        i2=nn
c
        do 3400 i=1,1 000 000
ccc        call prinf('i=',i,1)
ccc        call prinf('and i1=',i1,1)
ccc        call prinf('and i2=',i2,1)
c
        if(i2 .eq. i1) goto 3600
        i3=(i1+i2)/2

        if(x .le. ab(2,i3)) then
            i2=i3
        else
            i1=i3+1
        endif
c
 3400 continue
        
        ier=1
        return
c
 3600 continue

        intnum=i1
        intold=intnum
c       
        return
        end
c
c
c
c
c
        subroutine manin_debug_arr(a,n)
        implicit real *8 (a-h,o-z)
        dimension a(1)

        do 1200 i=1,n
        a(i)=-7
 1200 continue
        
        return
        end
c
c
c
c
c
        subroutine manin_iarrmove(ix,iy,n)
        implicit real *8 (a-h,o-z)
        dimension ix(1),iy(1)
c
        do 1200 i=1,n
        iy(i)=ix(i)
 1200 continue
        return
        end
c
c
c
c
c
        subroutine manin_arrmove(x,y,n)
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
        subroutine manin_transp(a,n)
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
        subroutine manin_legema2(ut,f,y,n,n0,nf)
        implicit real *8 (a-h,o-z)
        dimension ut(n,n),f(1),y(1)
c
c       This subroutine is an accelerated and less readable version of
c       manin_ma2 for the special case when (the transpose of) the
c       matrix ut (see below) converts the values of a function at
c       Legendre nodes to the coefficients of its Legendre expansion. It
c       is approximately TWICE as fast as the usual matrix vector
c       multiplication - it uses the even-odd symmetry of Legendre
c       polynomials.
c
c       Note that this same subroutine also works for the case when ut
c       (see below) is the matrix converting the values of a polynomial
c       at n practical chebyshev nodes (see f) into the coefficients of
c       its chebyshev expansion (see y).
c
c                       input parameters:
c
c  ut - the TRANSPOSE of the n*n matrix converting the  values at of a
c      polynomial of order n-1 at n Legendre nodes into the coefficients
c      of its Legendre expansion.
c  f - the values of the function at n Legendre nodes. Destroyed by
c      this subroutine.
c  n - the dimensionality of u (see above) and the length of f (see
c      above).
c  n0,nf - tells the subroutine to only compute the coefficients of the
c      Legendre polynomials of order .ge. n0-1 and .le. nf-1
c
c                       output parameters:
c                       
c  y - the array containing the coefficients of the Legendre expansion
c      of f (see above). Note that only entries n0,...,nf are meaningful
c      - the other entries are not computed.
c

        n0o=n0
        n0e=n0+1

        if(2*(n0/2) .eq. n0) then
            n0o=n0+1
            n0e=n0
        endif
c
c
        n2=n/2
ccc        call prinf('n=',n,1)
ccc        call prinf('n2=',n2,1)

        do 1100 i=1,n2
        rodd=f(i)-f(n-i+1)
        reven=f(i)+f(n-i+1)
        f(i)=rodd
        f(n-i+1)=reven
 1100 continue
c
        isodd=n-2*n2 
c
        do 2000 i=n0o,nf,2
        d=0
        do 1400 j=1,n2+isodd
        d=d+ut(j,i)*f(n-j+1) 
 1400 continue
        y(i)=d
 2000 continue

        do 2400 i=n0e,nf,2
        d=0
        do 2200 j=1,n2
        d=d+ut(j,i)*f(j) 
 2200 continue
        y(i)=d
 2400 continue

        return
        end
c
c
c
c
c
        subroutine manin_ma2(at,x,y,n,n0,nf)
        implicit real *8 (a-h,o-z)
        dimension at(n,n),x(1),y(1)
c
        do 2000 i=n0,nf
        d=0
        do 1400 j=1,n
        d=d+at(j,i)*x(j)
 1400 continue
        y(i)=d
 2000 continue
        return
        end
c
c
c
c
c
        subroutine manin_mat(a,x,y,n)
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
