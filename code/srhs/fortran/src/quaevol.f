

c
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c       This is the end of the debugging code and the beginning of the
c       quadrature code proper
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c       This file contains four user-callable subroutines: quaevol1,
c       quaevol2, quaevol3, and quaevol4. The following is a brief
c       description of these subroutines.
c
c   quaevol1 - Construct Generalized Gaussian quadratures for a user
c       -specified collection of functions.
c
c   quaevol2 - Construct Generalized Gaussian quadratures for the 
c       products of two user-specified collections of functions, where
c       the rank of one of the two collections is much smaller than its
c       number of functions.
c
c   quaevol3 - Construct Generalized Gaussian quadratures for the
c       products of two user-specified collections of functions, where
c       the ranks of BOTH collections are much smaller than their
c       respective numbers of functions.
c
c   quaevol4 - Construct Generalized Gaussian quadratures for the left
c       singular functions created by preceding call to one of the
c       subroutines quaevol1, quaevol2, and quaevol3 (see).
c
c
c       The following subroutines are ALMOST not user callable; they
c       are provided for the adventurous user.
c
c   quaeretr - Load the singular value decomposition from a file
c       created by a previous call to quaevol1, quaevol2, or quaevol3
c       (see the parameter iwrite). 
c
c   quaesave - Save a singular value decomposition to a file in a form
c       which can be read by a subsequent call to quaevol4 (see the
c       parameter iread).
c
c   quaevolve - Construct Generalized Gaussian quadratures for a
c       collection of left singular vectors produced by a previous call
c       to svbld or svcmb (see).
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c
        subroutine quaevol3(ier,a,b,k,funuser1,par1,par2,nfuns1,
     1      funuser2,nfuns2,funwht,funwhtder,epssvd,epsquadr,iw,
     2      iwrite,ifnewton,ifquad,ifsvd,nfintegr,ncols,
     3      npts,roots,weights,w,lw,lused)
        implicit real *8 (a-h,o-z)
        dimension w(1)
c
        external funuser1,funuser2,funwht,funwhtder
c
c       Construct a Generalized Gaussian quadrature with respect to the
c       weight function funwht (see below) for a set of user-specified
c       functions of the form
c
c          \phi_i(x) * \psi_j(x),    i=1,...,nfuns1,  j=1,...,nfuns2    (1)
c
c       on the interval [a,b], where both the rank of the collection of
c       functions {\phi_1,\phi_2,...,\phi_nfuns1} is much smaller than
c       nfuns1, and the rank of the collection of functions
c       {\psi_1,\psi_2,...,\psi_nfuns2} is much smaller than nfuns2.
c       The functions {\phi_i} are provided by the user through the
c       subroutine funuser1 (see below) and the functions {\psi_j} are
c       provided by the user through the subroutine funuser2 (see
c       below).  This subroutine first constructs the SVD of the
c       collection of functions {\phi_i}, then it constructs the SVD of
c       the collection of functions {\psi_j}, then it multiplies the
c       obtained singular vectors together (scaled by the corresponding
c       singular values), and finally it constructs the SVD of the
c       collection of products. Once the SVD of the collection of
c       functions (1) has been computed in this way, the subroutine
c       constructs (or rather, attempts to construct) a Generalized
c       Gaussian quadrature for the singular vectors. The subroutine
c       starts by building a Chebychev-type quadrature (i.e. an n-point
c       quadrature for n functions), which is trivial, and attempts to
c       reduce the number of nodes, one node at a time. If the
c       subroutine failed to obtain a Generalized Gaussian quadrature,
c       it still has (usually) achieved something; in practice, the
c       subroutine tends either to get a Gaussian quadrature or, if it
c       fails, to get within one or two nodes from a Gaussian
c       quadrature.
c
c       When the ranks of the collections {\phi_i} and {\psi_j} are much
c       smaller than nfuns1 and nfuns2, respectively, this subroutine
c       will be significantly faster than the subroutines quaevol1 and
c       quaevol2 (see).
c
c                       Input parameters:
c
c  a,b - the ends of the interval on which the functions are to be 
c       integrated
c  k - the number of Gaussian nodes used on each subinterval in the
c       nested Legendre expansions of the functions to be integrated.
c       Must be .le. 300.
c  funuser1 - the user-supplied subroutine evaluating the functions
c       \phi_1,\phi_2,...,\phi_{nfuns1} in (1) above. The calling
c       sequence of funuser1 must be:
c
c           funuser1(x,i,par1,par2,f),
c  
c       where x is the input argument where the function is to be
c       evaluated, i is the sequence number of function, f (output) is
c       the value of the i-th function at the point x, and par1 and par2
c       are input parameters, carrying whatever information funuser
c       might need.
c
c  par1,par2 - whatever the user-supplied subroutine funuser1 needs
c  nfuns1 - the number of functions in the collection {\phi_i} in (1) above
c  funuser2 - the user-supplied subroutine evaluating the functions 
c       \psi_1,\psi_2,...,\psi_{nfuns2} in (1) above. The calling
c       sequence of funuser2 must be:
c
c           funuser2(x,i,f),
c  
c       where x is the input argument where the function is to be
c       evaluated, i is the sequence number of function, and f (output)
c       is the value of the i-th function at the point x. Please note
c       that funuser2 is different from funuser1 in that it does not
c       have any additional parameters that can be used to pass
c       auxiliary information.
c
c  nfuns2 - the number of functions in the collection {\psi_j} in (1) above
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output). Please note that the weight function
c       must be non-negative for all x \in [a,b].
c
c  funwhtder - the derivative of the weight function funwht (see above).
c       The calling sequence of funwhtder must be:
c
c           funwhtder(x,whtder),
c
c       where x is the argument (input) and whtder is the value of the
c       derivative of the weight function (output).
c
c  epssvd - the accuracy to which the SVD is performed in the
c       construction of the left singular functions for which the
c       quadratures are to be designed
c  epsquadr - the accuracy to which the subroutine will construct the
c       quadratures. More precisely, the accuracy to which the
c       subroutine will construct quadratures for the left singular
c       functions obtained from the SVD of the input functions (see
c       funuser above). Since the quadratures are constructed for the
c       left singular functions, epssvd (see above) should be much
c       smaller than epsquadr; the bigger the ratio epsquadr/epssvd, the
c       more stably the algorithm will perform. A ratio of
c       epsquadr/epssvd=1000 is usually sufficient.
c  iw - the Fortran unit number on which the obtained quadratures will be 
c       stored
c  iwrite - the Fortran unit number on which the subroutine will store 
c       the singular value decomposition of the functions to be
c       integrated (in addition to several other types of information).
c       The file can then be opened using quaevol4 (see), which will
c       construct quadrature formulae for the left singular vectors
c       stored in the file.  This parameter can be useful if, for
c       example, the user wishes to construct quadratures for several
c       different values of epsquadr (see above) without recomputing the
c       SVD each time, or if he wishes to compute the SVD in extended
c       precision and compute the quadratures in double precision.  If
c       this parameter is .le. 0, the SVD will not be saved.
c  ifnewton - the parameter telling the subroutine whether to search for
c       the Gaussian quadrature, or to construct the SVD and a primitive
c       quadrature using Gram-Schmidt, and exit.  Setting ifnewton .le. 0
c       will suppress the search for the Gaussian quadrature.
c  ifquad - the parameter telling the subroutine whether or not to save
c       the quadratures in extended precision in the Fortran unit iw
c       (see above).  Setting ifquad .le. 0 will cause the quadratures
c       to be saved in double precision, and setting ifquad .gt. 0 will
c       cause them to be saved in in extended precision. Note that this
c       parameter only affects the format of the output and not the
c       accuracy of any of the calculations.
c  ifsvd - an integer parameter telling the subroutine whether it
c       should compute quadratures for the true singular functions, or
c       the QR-functions. Setting ifsvd=1 will cause the subroutine to
c       construct quadratures for the singular functions obtained from
c       the SVD of the input functions (see funuser above).  Setting
c       ifsvd=0 will cause the subroutine to construct quadratures for
c       the QR-functions.  The latter option is sometimes slightly less
c       expensive, and sometimes drastically less expensive.
c  nfintegr - the number of left singular functions to integrate. This
c       serves as both an input parameter and an output parameter. If
c       this parameter is .le. 0, then the number of functions which
c       will be integrated is determined automatically, and is returned
c       in nfintegr (see below). If this parameter is .gt. 0, then it
c       determines the number of functions which will be integrated. If
c       nfintegr is set to be greater than the total number of left
c       singular functions, an error code will be returned (see ier
c       below).  In most cases, this parameter should be set to (for
c       example) -1; it should be set .gt. 0 only in those rare cases
c       when the user knows beforehand exactly how many functions should
c       be integrated.
c  w - the user-supplied work array
c  lw - the length of the user-supplied work array w, in real *8
c       elements.  Should be large. If its length is insufficient, ier
c       is set to 64, and the execution of the subroutine is terminated
c       (see ier below).
C       
c                       Output parameters:
c
c  ier - error return code. 
c       ier=0 means that the subroutine found quadratures for all
c             numbers of nodes down to nfintegr/2 if nfintegr is even,
c             or (nfintegr+1)/2 if nfintegr is odd.  See below for the
c             definition of nfintegr.
c       ier=2 means that the subroutine failed to get the smallest
c             possible number of nodes (which is equal to nfintegr/2 if
c             nfintegr is even, and (nfintegr+1)/2 if nfintegr is odd).
c             Otherwise, the execution was successful.
c       ier=32 means that the number nfintegr is larger than the total
c              number of left singular functions (see the description of
c              the parameter nfintegr above).  This is a fatal error.
c       ier=64 means that the amount of memory supplied in the work
c              array w is insufficient (see the parameter lw above).
c              This is a fatal error.
c
c  nfintegr - the number of obtained singular values that are greater 
c       than epsquadr; this is the number of singular functions that are
c       going to be integrated by the quadratures constructed by this
c       subroutine
c  ncols - the number of left singular functions in the SVD of the
c       collection of functions given by the subroutine funuser (see
c       above) whose corresponding singular values are greater than
c       epssvd (see above).
c  npts - the number of points in the final quadrature
c  roots - the final quadrature nodes
c  weights - the final quadrature weights
c  lused - the largest piece of the array w used by the subroutine at
c       any time during the execution. Please note that the elements of
c       the array w are not used strictly in order (there may be large
c       intervening blocks of unused elements), so the size of lused may
c       depend on lw (see above).
c

c
        ier=0
c
c        allocate memory
c
        irlams=1
        lrlams=nfuns1*nfuns2+2
c
        irints=irlams+lrlams
        lrints=nfuns1*nfuns2+2
c
        icoefs=irints+lrints
        lcoefs=lw-icoefs-10
c
c        construct the basis functions
c
        call prinf_long('before svcmb2, lcoefs=*',lcoefs,1)
c
        call svcmb2(jer,a,b,k,funuser1,par1,par2,
     1      nfuns1,funuser2,nfuns2,funwht,ifsvd,epssvd,
     2      w(irlams),lrlams,w(icoefs),lcoefs,
     2      ncols,nn,w(irints),lused0,keep)
c
        call prinf_long('in quaevol3 after svcmb2, lused0=*',lused0,1)
c
        lused=lused0+icoefs
ccc        call prinf('and lused=*',lused,1)
ccc        call prinf('and keep=*',keep,1)
        call prinf('and jer=*',jer,1)

        if (jer .ne. 0) ier=1
        if (jer .eq. 16) ier=64
        if (ier .ne. 0) return
c
        call prinf('and nn=*',nn,1)
        call prinf('and k=*',k,1)
        call prinf('and ncols=*',ncols,1)
c
c        ... perform garbage collection
c
        lrlams=ncols+2 

        irints2=irlams+lrlams
        call quaemove(w(irints),w(irints2),ncols)
c
        irints=irints2
        lrints=ncols+2
c
        icoefs2=irints+lrints
        call quaemove(w(icoefs),w(icoefs2),keep)
c
        icoefs=icoefs2
        lcoefs=keep
c
        iww=icoefs+lcoefs
        lww=lw-iww-2

        call prinf_long('before quaevolve, lww=*',lww,1)
c
c        store on the Fortran unit iwrite all of the
c        data generated up to this point
c
        if(iwrite .le. 0) goto 3200
c
        call quaesave(iwrite,a,b,w(icoefs),keep,ncols,
     1      nn,w(irlams),w(irints))

 3200 continue
c
c        construct the quadratures
c
        call quaevolve(jer,a,b,w(icoefs),ncols,w(irlams),w(irints),
     1      funwht,funwhtder,epsquadr,iw,ifnewton,ifquad,
     2      nfintegr,npts,roots,weights,w(iww),lww)

        if (jer .ne. 0) ier=1
        if (jer .eq. 2) ier=2
        if (jer .eq. 32) ier=32
        if (jer .eq. 64) ier=64
        if (ier .ne. 0) return
c
        return
        end
c
c
c
c
c
        subroutine quaevol2(ier,a,b,k,funuser,par1,par2,nfuns,
     1      funpol,npols,funwht,funwhtder,epssvd,epsquadr,iw,
     2      iwrite,ifnewton,ifquad,ifsvd,nfintegr,ncols,
     3      npts,roots,weights,w,lw,lused)
        implicit real *8 (a-h,o-z)
        dimension w(1)
c
        external funuser,funpol,funwht,funwhtder
c
c       Construct a Generalized Gaussian quadrature with respect to the
c       weight function funwht (see below) for a set of user-specified
c       functions of the form
c
c          \phi_i(x) * \chi_j(x),    i=1,...,nfuns,  j=1,...,npols    (1)
c
c       on the interval [a,b], where the rank of the collection of
c       functions {\phi_1,\phi_2,...,\phi_nfuns} is much smaller than
c       nfuns. The functions {\phi_i} are provided by the user through
c       the subroutine funuser (see below) and the functions {\chi_j}
c       are provided by the user through the subroutine funpol (see
c       below). The subroutine first constructs the SVD of the
c       collection of functions {\phi_i}, then it multiplies the
c       obtained singular vectors (scaled by the corresponding singular
c       values) by the functions {\chi_j}, and finally it constructs the
c       SVD of the collection of products. Once the SVD of the
c       collection of functions (1) has been computed in this way, the
c       subroutine constructs (or rather, attempts to construct) a
c       Generalized Gaussian quadrature for the singular vectors. The
c       subroutine starts by building a Chebychev-type quadrature (i.e.
c       an n-point quadrature for n functions), which is trivial, and
c       attempts to reduce the number of nodes, one node at a time. If
c       the subroutine failed to obtain a Generalized Gaussian
c       quadrature, it still has (usually) achieved something; in
c       practice, the subroutine tends either to get a Gaussian
c       quadrature or, if it fails, to get within one or two nodes from
c       a Gaussian quadrature.
c
c       When the rank of the collection {\phi_i} is much smaller than
c       nfuns, this subroutine will be significantly faster than the
c       subroutine quaevol1 (see) applied directly to the collection of
c       functions (1) above.
c
c                       Input parameters:
c
c  a,b - the ends of the interval on which the functions are to be 
c       integrated
c  k - the number of Gaussian nodes used on each subinterval in the
c       nested Legendre expansions of the functions to be integrated.
c       Must be .le. 300.
c  funuser - the user-supplied subroutine evaluating the functions
c       \phi_1,\phi_2,...,\phi_{nfuns} in (1) above. The calling
c       sequence of funuser must be:
c
c           funuser(x,i,par1,par2,f),
c  
c       where x is the input argument where the function is to be
c       evaluated, i is the sequence number of function, f (output) is
c       the value of the i-th function at the point x, and par1 and par2
c       are input parameters, carrying whatever information funuser
c       might need.
c
c  par1,par2 - whatever the user-supplied subroutine funuser needs
c  nfuns - the number of functions in the collection {\phi_i} in (1) above
c  funpol - the user-supplied subroutine evaluating the functions 
c       \chi_1,\chi_2,...,\chi_{npols} in (1) above. The calling
c       sequence of funpol must be:
c
c           funpol(x,i,f),
c  
c       where x is the input argument where the function is to be
c       evaluated, i is the sequence number of function, and f (output)
c       is the value of the i-th function at the point x. Please note
c       that funpol is different from funuser in that it does not have
c       any additional parameters that can be used to pass auxiliary
c       information.
c
c  npols - the number of functions in the collection {\chi_j} in (1) above
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output). Please note that the weight function
c       must be non-negative for all x \in [a,b].
c
c  funwhtder - the derivative of the weight function funwht (see above).
c       The calling sequence of funwhtder must be:
c
c           funwhtder(x,whtder),
c
c       where x is the argument (input) and whtder is the value of the
c       derivative of the weight function (output).
c
c  epssvd - the accuracy to which the SVD is performed in the
c       construction of the left singular functions for which the
c       quadratures are to be designed
c  epsquadr - the accuracy to which the subroutine will construct the
c       quadratures. More precisely, the accuracy to which the
c       subroutine will construct quadratures for the left singular
c       functions obtained from the SVD of the input functions (see
c       funuser above). Since the quadratures are constructed for the
c       left singular functions, epssvd (see above) should be much
c       smaller than epsquadr; the bigger the ratio epsquadr/epssvd, the
c       more stably the algorithm will perform. A ratio of
c       epsquadr/epssvd=1000 is usually sufficient.
c  iw - the Fortran unit number on which the obtained quadratures will be 
c       stored
c  iwrite - the Fortran unit number on which the subroutine will store 
c       the singular value decomposition of the functions to be
c       integrated (in addition to several other types of information).
c       The file can then be opened using quaevol4 (see), which will
c       construct quadrature formulae for the left singular vectors
c       stored in the file.  This parameter can be useful if, for
c       example, the user wishes to construct quadratures for several
c       different values of epsquadr (see above) without recomputing the
c       SVD each time, or if he wishes to compute the SVD in extended
c       precision and compute the quadratures in double precision.  If
c       this parameter is .le. 0, the SVD will not be saved.
c  ifnewton - the parameter telling the subroutine whether to search for
c       the Gaussian quadrature, or to construct the SVD and a primitive
c       quadrature using Gram-Schmidt, and exit.  Setting ifnewton .le. 0
c       will suppress the search for the Gaussian quadrature.
c  ifquad - the parameter telling the subroutine whether or not to save
c       the quadratures in extended precision in the Fortran unit iw
c       (see above).  Setting ifquad .le. 0 will cause the quadratures
c       to be saved in double precision, and setting ifquad .gt. 0 will
c       cause them to be saved in in extended precision. Note that this
c       parameter only affects the format of the output and not the
c       accuracy of any of the calculations.
c  ifsvd - an integer parameter telling the subroutine whether it
c       should compute quadratures for the true singular functions, or
c       the QR-functions. Setting ifsvd=1 will cause the subroutine to
c       construct quadratures for the singular functions obtained from
c       the SVD of the input functions (see funuser above).  Setting
c       ifsvd=0 will cause the subroutine to construct quadratures for
c       the QR-functions.  The latter option is sometimes slightly less
c       expensive, and sometimes drastically less expensive.
c  nfintegr - the number of left singular functions to integrate. This
c       serves as both an input parameter and an output parameter. If
c       this parameter is .le. 0, then the number of functions which
c       will be integrated is determined automatically, and is returned
c       in nfintegr (see below). If this parameter is .gt. 0, then it
c       determines the number of functions which will be integrated. If
c       nfintegr is set to be greater than the total number of left
c       singular functions, an error code will be returned (see ier
c       below).  In most cases, this parameter should be set to (for
c       example) -1; it should be set .gt. 0 only in those rare cases
c       when the user knows beforehand exactly how many functions should
c       be integrated.
c  w - the user-supplied work array
c  lw - the length of the user-supplied work array w, in real *8
c       elements.  Should be large. If its length is insufficient, ier
c       is set to 64, and the execution of the subroutine is terminated
c       (see ier below).
C       
c                       Output parameters:
c
c  ier - error return code. 
c       ier=0 means that the subroutine found quadratures for all
c             numbers of nodes down to nfintegr/2 if nfintegr is even,
c             or (nfintegr+1)/2 if nfintegr is odd.  See below for the
c             definition of nfintegr.
c       ier=2 means that the subroutine failed to get the smallest
c             possible number of nodes (which is equal to nfintegr/2 if
c             nfintegr is even, and (nfintegr+1)/2 if nfintegr is odd).
c             Otherwise, the execution was successful.
c       ier=32 means that the number nfintegr is larger than the total
c              number of left singular functions (see the description of
c              the parameter nfintegr above).  This is a fatal error.
c       ier=64 means that the amount of memory supplied in the work
c              array w is insufficient (see the parameter lw above).
c              This is a fatal error.
c
c  nfintegr - the number of obtained singular values that are greater 
c       than epsquadr; this is the number of singular functions that are
c       going to be integrated by the quadratures constructed by this
c       subroutine
c  ncols - the number of left singular functions in the SVD of the
c       collection of functions given by the subroutine funuser (see
c       above) whose corresponding singular values are greater than
c       epssvd (see above).
c  npts - the number of points in the final quadrature
c  roots - the final quadrature nodes
c  weights - the final quadrature weights
c  lused - the largest piece of the array w used by the subroutine at
c       any time during the execution. Please note that the elements of
c       the array w are not used strictly in order (there may be large
c       intervening blocks of unused elements), so the size of lused may
c       depend on lw (see above).
c

c
        ier=0
c
c        allocate memory
c
        irlams=1
        lrlams=nfuns*npols+2
c
        irints=irlams+lrlams
        lrints=nfuns*npols+2
c
        icoefs=irints+lrints
        lcoefs=lw-icoefs-10
c
c        construct the basis functions
c
        call prinf_long('before svcmb, lcoefs=*',lcoefs,1)
c
        call svcmb(jer,a,b,k,funuser,par1,par2,
     1      nfuns,funpol,npols,funwht,ifsvd,epssvd,
     2      w(irlams),lrlams,w(icoefs),lcoefs,
     2      ncols,nn,w(irints),lused0,keep)
c
        call prinf_long('in quaevol2 after svcmb, lused0=*',lused0,1)
c
        lused=lused0+icoefs
ccc        call prinf('and lused=*',lused,1)
ccc        call prinf('and keep=*',keep,1)
        call prinf('and jer=*',jer,1)

        if (jer .ne. 0) ier=1
        if (jer .eq. 16) ier=64
        if (ier .ne. 0) return
c
        call prinf('and nn=*',nn,1)
        call prinf('and k=*',k,1)
        call prinf('and ncols=*',ncols,1)
c
c        ... perform garbage collection
c
        lrlams=ncols+2 

        irints2=irlams+lrlams
        call quaemove(w(irints),w(irints2),ncols)
c
        irints=irints2
        lrints=ncols+2
c
        icoefs2=irints+lrints
        call quaemove(w(icoefs),w(icoefs2),keep)
c
        icoefs=icoefs2
        lcoefs=keep
c
        iww=icoefs+lcoefs
        lww=lw-iww-2

        call prinf_long('before quaevolve, lww=*',lww,1)
c
c        store on the Fortran unit iwrite all of the
c        data generated up to this point
c
        if(iwrite .le. 0) goto 3200
c
        call quaesave(iwrite,a,b,w(icoefs),keep,ncols,
     1      nn,w(irlams),w(irints))

 3200 continue
c
c        construct the quadratures
c
        call quaevolve(jer,a,b,w(icoefs),ncols,w(irlams),w(irints),
     1      funwht,funwhtder,epsquadr,iw,ifnewton,ifquad,
     2      nfintegr,npts,roots,weights,w(iww),lww)

        if (jer .ne. 0) ier=1
        if (jer .eq. 2) ier=2
        if (jer .eq. 32) ier=32
        if (jer .eq. 64) ier=64
        if (ier .ne. 0) return
c
        return
        end
c
c
c
c
c
        subroutine quaevol4(ier,iread,funwht,funwhtder,
     1      epsquadr,iw,ifnewton,ifquad,nfintegr,ncols,
     2      npts,roots,weights,w,lw,lused)
        implicit real *8 (a-h,o-z)
        dimension w(1)
c
        external funwht,funwhtder
c
c       This subroutine constructs the Generalized Gaussian quadrature
c       corresponding to the left singular functions constructed via a
c       preceding call to one of the subroutines quaevol1, quaevol2, and
c       quaevol3 (see). It begins by reading the left singular functions
c       produced by one of these subroutines (see iread below), and then
c       constructs (or rather, attempts to construct) a Generalized
c       Gaussian quadrature.
c
c       The principal idea behind this subroutine is the fact that if
c       extended precision calculations are used to find the left
c       singular functions, then the corresponding quadratures can be
c       found using double precision calculations, with virtually no
c       loss of precision.  Thus, one of subroutines quaevol1, quaevol2,
c       and quaevol3 (see) can first be called in extended precision to
c       store the relevant data on disk, and then a subsequent call to
c       this subroutine in double precision will perform Newton, etc. to
c       find the corresponding Generalized Gaussian quadratures.  There
c       are several other reasons besides to use this subroutine, for
c       example: to create quadrature formulae for different accuracies,
c       to resolve failures of Newton (a small reduction in epsquadr
c       will change the course of Newtons, and usually eliminate
c       accidental failures), etc.
c
c                       Input parameters:
c
c  iread - the Fortran unit number from the data is to be read
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output).
c
c  funwhtder - the derivative of the weight function funwht (see above).
c       The calling sequence of funwhtder must be:
c
c           funwhtder(x,whtder),
c
c       where x is the argument (input) and whtder is the value of the
c       derivative of the weight function (output).
c
c  epsquadr - the accuracy to which the subroutine will construct the
c       quadratures. More precisely, the accuracy to which the
c       subroutine will construct quadratures for the left singular
c       functions obtained from the SVD stored in the unit iread (see
c       above).  Since the quadratures are constructed for the left
c       singular functions, epssvd (the accuracy to which the SVD was
c       computed) should be much smaller than epsquadr; the bigger the
c       ratio epsquadr/epssvd, the more stably the algorithm will
c       perform. A ratio of epsquadr/epssvd=1000 is usually sufficient.
c  iw - the Fortran unit number on which the obtained quadratures will be 
c       stored
c  ifnewton - the parameter telling the subroutine whether to search for
c       the Gaussian quadrature, or to construct a primitive quadrature
c       using Gram-Schmidt, and exit.  Setting ifnewton .le. 0 will
c       suppress the search for the Gaussian quadrature.
c  ifquad - the parameter telling the subroutine whether or not to save
c       the quadratures in extended precision in the Fortran unit iw
c       (see above).  Setting ifquad .le. 0 will cause the quadratures
c       to be saved in double precision, and setting ifquad .gt. 0 will
c       cause them to be saved in in extended precision. Note that this
c       parameter only affects the format of the output and not the
c       accuracy of any of the calculations.
c  nfintegr - the number of left singular functions to integrate. This
c       serves as both an input parameter and an output parameter. If
c       this parameter is .le. 0, then the number of functions which
c       will be integrated is determined automatically, and is returned
c       in nfintegr (see below). If this parameter is .gt. 0, then it
c       determines the number of functions which will be integrated. If
c       nfintegr is set to be greater than the total number of left
c       singular functions, an error code will be returned (see ier
c       below).  In most cases, this parameter should be set to (for
c       example) -1; it should be set .gt. 0 only in those rare cases
c       when the user knows beforehand exactly how many functions should
c       be integrated.
c  w - the user-supplied work array
c  lw - the length of the user-supplied work array w, in real *8
c       elements.  Should be large. If its length is insufficient, ier
c       is set to 64, and the execution of the subroutine is terminated
c       (see ier below).
C       
c                       Output parameters:
c
c  ier - error return code. 
c       ier=0 means that the subroutine found quadratures for all
c             numbers of nodes down to nfintegr/2 if nfintegr is even,
c             or (nfintegr+1)/2 if nfintegr is odd.  See below for the
c             definition of nfintegr.
c       ier=2 means that the subroutine failed to get the smallest
c             possible number of nodes (which is equal to nfintegr/2 if
c             nfintegr is even, and (nfintegr+1)/2 if nfintegr is odd).
c             Otherwise, the execution was successful.
c       ier=32 means that the number nfintegr is larger than the total
c              number of left singular functions (see the description of
c              the parameter nfintegr above).  This is a fatal error.
c       ier=64 means that the amount of memory supplied in the work
c              array w is insufficient (see the parameter lw above).
c              This is a fatal error.
c
c  nfintegr - the number of singular values that are greater than
c       epsquadr; this is the number of singular functions that are
c       going to be integrated by the quadratures constructed by this
c       subroutine
c  ncols - the number of left singular functions stored in the file
c       iread (see above)
c  npts - the number of points in the final quadrature
c  roots - the final quadrature nodes
c  weights - the final quadrature weights
c  lused - the largest piece of the array w used by the subroutine at
c       any time during the execution. This number is a rough estimate
c       and should not be taken too seriously.
c

c     
c        retrieve from disk all of the data to be used for the
c        construction of the quadratures
c
        call quaeretr(jer,iread,w,lw,lused,a,b,icoefs,keep,
     1      ncols,nn,irlams,irints)

        if (jer .ne. 0) ier=1
        if (jer .eq. 8) ier=64
        if (ier .ne. 0) return

        iww=lused+4
        lww=lw-iww-10
c
c        construct the quadratures
c
        call quaevolve(jer,a,b,w(icoefs),ncols,w(irlams),w(irints),
     1      funwht,funwhtder,epsquadr,iw,ifnewton,ifquad,
     2      nfintegr,npts,roots,weights,w(iww),lww)

        if (jer .ne. 0) ier=1
        if (jer .eq. 2) ier=2
        if (jer .eq. 32) ier=32
        if (jer .eq. 64) ier=64
        if (ier .ne. 0) return
c
        return
        end
c
c
c
c
c
        subroutine quaevol1(ier,a,b,k,funuser,par1,par2,nfuns,
     1      funwht,funwhtder,epssvd,epsquadr,iw,
     2      iwrite,ifnewton,ifquad,ifsvd,nfintegr,ncols,
     3      npts,roots,weights,w,lw,lused)
        implicit real *8 (a-h,o-z)
        dimension w(1)
c
        external funuser,funwht,funwhtder
c
c       Construct a Generalized Gaussian quadrature for the
c       user-specified collection of functions (see funuser below) with
c       respect to the weight function funwht (see funwht below).  The
c       subroutine starts by computing an SVD of the specified set of
c       functions, and constructs (or rather, attempts to construct) a
c       Generalized Gaussian quadrature for the obtained singular
c       vectors. First, the subroutine builds a Chebychev-type
c       quadrature (i.e. an n-point quadrature for n functions), which
c       is trivial, and then attempts to reduce the number of nodes, one
c       node at a time. If the subroutine failed to obtain a Generalized
c       Gaussian quadrature, it still has (usually) achieved something;
c       in practice, the subroutine tends either to get a Gaussian
c       quadrature or, if it fails, to get within one or two nodes from
c       a Gaussian quadrature.
c
c                       Input parameters:
c
c  a,b - the ends of the interval on which the functions are to be 
c       integrated
c  k - the number of Gaussian nodes used on each subinterval in the
c       nested Legendre expansions of the functions to be integrated.
c       Must be .le. 300.
c  funuser - the user-supplied functions to be integrated.  The calling
c       sequence of funuser must be:
c
c          funuser(x,i,par1,par2,f),
c  
c       where x is the input argument where the function is to be
c       evaluated, i the sequence number of function, f (output) is the
c       value of the i-th function at the point x, and par1 and par2 are
c       input parameters, carrying whatever information funuser might need.
c
c  par1,par2 - whatever the user-supplied subroutine funuser needs
c  nfuns - the number of functions to be integrated
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output). Please note that the weight function
c       must be non-negative for all x \in [a,b].
c
c  funwhtder - the derivative of the weight function funwht (see above).
c       The calling sequence of funwhtder must be:
c
c           funwhtder(x,whtder),
c
c       where x is the argument (input) and whtder is the value of the
c       derivative of the weight function (output).
c
c  epssvd - the accuracy to which the SVD is performed in the
c       construction of the left singular functions for which the
c       quadratures are to be designed
c  epsquadr - the accuracy to which the subroutine will construct the
c       quadratures. More precisely, the accuracy to which the
c       subroutine will construct quadratures for the left singular
c       functions obtained from the SVD of the input functions (see
c       funuser above). Since the quadratures are constructed for the
c       left singular functions, epssvd (see above) should be much
c       smaller than epsquadr; the bigger the ratio epsquadr/epssvd, the
c       more stably the algorithm will perform. A ratio of
c       epsquadr/epssvd=1000 is usually sufficient.
c  iw - the Fortran unit number on which the obtained quadratures will be 
c       stored
c  iwrite - the Fortran unit number on which the subroutine will store 
c       the singular value decomposition of the functions to be
c       integrated (in addition to several other types of information).
c       The file can then be opened using quaevol4 (see), which will
c       construct quadrature formulae for the left singular vectors
c       stored in the file.  This parameter can be useful if, for
c       example, the user wishes to construct quadratures for several
c       different values of epsquadr (see above) without recomputing the
c       SVD each time, or if he wishes to compute the SVD in extended
c       precision and compute the quadratures in double precision.  If
c       this parameter is .le. 0, the SVD will not be saved.
c  ifnewton - the parameter telling the subroutine whether to search for
c       the Gaussian quadrature, or to construct the SVD and a primitive
c       quadrature using Gram-Schmidt, and exit.  Setting ifnewton .le. 0
c       will suppress the search for the Gaussian quadrature.
c  ifquad - the parameter telling the subroutine whether or not to save
c       the quadratures in extended precision in the Fortran unit iw
c       (see above).  Setting ifquad .le. 0 will cause the quadratures
c       to be saved in double precision, and setting ifquad .gt. 0 will
c       cause them to be saved in in extended precision. Note that this
c       parameter only affects the format of the output and not the
c       accuracy of any of the calculations.
c  ifsvd - an integer parameter telling the subroutine whether it
c       should compute quadratures for the true singular functions, or
c       the QR-functions. Setting ifsvd=1 will cause the subroutine to
c       construct quadratures for the singular functions obtained from
c       the SVD of the input functions (see funuser above).  Setting
c       ifsvd=0 will cause the subroutine to construct quadratures for
c       the QR-functions.  The latter option is sometimes slightly less
c       expensive, and sometimes drastically less expensive.
c  nfintegr - the number of left singular functions to integrate. This
c       serves as both an input parameter and an output parameter. If
c       this parameter is .le. 0, then the number of functions which
c       will be integrated is determined automatically, and is returned
c       in nfintegr (see below). If this parameter is .gt. 0, then it
c       determines the number of functions which will be integrated. If
c       nfintegr is set to be greater than the total number of left
c       singular functions, an error code will be returned (see ier
c       below).  In most cases, this parameter should be set to (for
c       example) -1; it should be set .gt. 0 only in those rare cases
c       when the user knows beforehand exactly how many functions should
c       be integrated.
c  w - the user-supplied work array
c  lw - the length of the user-supplied work array w, in real *8
c       elements.  Should be large. If its length is insufficient, ier
c       is set to 64, and the execution of the subroutine is terminated
c       (see ier below).
C       
c                       Output parameters:
c
c  ier - error return code. 
c       ier=0 means that the subroutine found quadratures for all
c             numbers of nodes down to nfintegr/2 if nfintegr is even,
c             or (nfintegr+1)/2 if nfintegr is odd.  See below for the
c             definition of nfintegr.
c       ier=2 means that the subroutine failed to get the smallest
c             possible number of nodes (which is equal to nfintegr/2 if
c             nfintegr is even, and (nfintegr+1)/2 if nfintegr is odd).
c             Otherwise, the execution was successful.
c       ier=32 means that the number nfintegr is larger than the total
c              number of left singular functions (see the description of
c              the parameter nfintegr above).  This is a fatal error.
c       ier=64 means that the amount of memory supplied in the work
c              array w is insufficient (see the parameter lw above).
c              This is a fatal error.
c
c  nfintegr - the number of obtained singular values that are greater 
c       than epsquadr; this is the number of singular functions that are
c       going to be integrated by the quadratures constructed by this
c       subroutine
c  ncols - the number of left singular functions in the SVD of the
c       collection of functions given by the subroutine funuser (see
c       above) whose corresponding singular values are greater than
c       epssvd (see above).
c  npts - the number of points in the final quadrature
c  roots - the final quadrature nodes
c  weights - the final quadrature weights
c  lused - the largest piece of the array w used by the subroutine at
c       any time during the execution. Please note that the elements of
c       the array w are not used strictly in order (there may be large
c       intervening blocks of unused elements), so the size of lused may
c       depend on lw (see above).
c

c
        ier=0
c
c        allocate memory
c
        irlams=1
        lrlams=nfuns+2
c
        irints=irlams+lrlams
        lrints=nfuns+2
c
        icoefs=irints+lrints
        lcoefs=lw-icoefs-10
c
c        construct the basis functions
c
        call prinf_long('before svbld, lcoefs=*',lcoefs,1)
c
        call svbld(jer,a,b,k,funuser,par1,par2,funwht,ifsvd,
     1      nfuns,epssvd,w(irlams),lrlams,w(icoefs),lcoefs,
     2      ncols,nn,w(irints),lused0,keep)
c
        call prinf_long('in quaevol1 after svbld, lused0=*',lused0,1)
c
        lused=lused0+icoefs
ccc        call prinf('and lused=*',lused,1)
ccc        call prinf('and keep=*',keep,1)
        call prinf('and jer=*',jer,1)

        if (jer .ne. 0) ier=1
        if (jer .eq. 16) ier=64
        if (ier .ne. 0) return
c
        call prinf('and nn=*',nn,1)
        call prinf('and k=*',k,1)
        call prinf('and ncols=*',ncols,1)
c
c        ... perform garbage collection
c
        lrlams=ncols+2 

        irints2=irlams+lrlams
        call quaemove(w(irints),w(irints2),ncols)
c
        irints=irints2
        lrints=ncols+2
c
        icoefs2=irints+lrints
        call quaemove(w(icoefs),w(icoefs2),keep)
c
        icoefs=icoefs2
        lcoefs=keep
c
        iww=icoefs+lcoefs
        lww=lw-iww-2

        call prinf_long('before quaevolve, lww=*',lww,1)
c
c        store on the Fortran unit iwrite all of the
c        data generated up to this point
c
        if(iwrite .le. 0) goto 3200
c
        call quaesave(iwrite,a,b,w(icoefs),keep,ncols,
     1      nn,w(irlams),w(irints))

 3200 continue
c
c        construct the quadratures
c
        call quaevolve(jer,a,b,w(icoefs),ncols,w(irlams),w(irints),
     1      funwht,funwhtder,epsquadr,iw,ifnewton,ifquad,
     2      nfintegr,npts,roots,weights,w(iww),lww)

        if (jer .ne. 0) ier=1
        if (jer .eq. 2) ier=2
        if (jer .eq. 32) ier=32
        if (jer .eq. 64) ier=64
        if (ier .ne. 0) return
c
        return
        end
c
c
c
c
c
        subroutine quaeretr(ier,ir,w,lw,lused,a,b,icoefs,keep,
     1      ncols,nn,irlams,irints)
        implicit real *8 (a-h,o-z)
        dimension w(1)       
c
c       Load various types of data from the file ir. See also quaesave.
c
c                       input parameters:
c
c  ir - the file that the data will be read from
c  w - the long array into which the data will be written
c  lw - the length of w. Should be large. If its length is insufficient,
c       ier is set to 8, and the execution of the subroutine is
c       terminated (see ier below).
c
c                       output parameters:
c
c  ier - error return code.
c       ier=0 means a normal return
c       ier=8 means that the array w is not long enough
c  lused - the number of elements of the array w (see above) that the
c       data loaded from the file occupies
c  a,b - the left and right endpoints of the interval [a,b]
c  icoefs - the index in the array w (see above) of the large array
c       produced by svbld or svcmb (see) containing nested Legendre
c       expansions for the left singular functions, among other things
c  keep - the number of meaningful elements in the array coefs
c  ncols - the number of left singular functions stored in coefs
c  nn - the number of subintervals in the nested discretization of the
c       interval [a,b] used to represent the left singular functions
c  irlams - the index in the array w (see above) of the ncols singular
c       values
c  irints - the index in the array w (see above) of the ncols integrals
c       of the left singular functions
c           

        ier=0
c
c        read various parameters of the problem
c
 1400 format(1x,d38.32)
        read(ir,1400) a
        read(ir,1400) b
c
 1500 format(3(1x,i6))
        read(ir,1500) keep,ncols,nn
c
c        bomb if w is not long enough
c
        lwneeded=keep+2*ncols+100
        if (lwneeded .gt. lw) ier=8
        if (ier .ne. 0) return
c
c        read the arrays
c
        icoefs=1
        lcoefs=keep+10

        irlams=icoefs+lcoefs
        lrlams=ncols+2

        irints=irlams+lrlams
        lrints=ncols+2

        lused=irints+lrints+10

        call qua_arrread(ir,w(icoefs),keep)
        call qua_arrread(ir,w(irlams),ncols)
        call qua_arrread(ir,w(irints),ncols)
c
        return
        end
c
c
c
c
c
        subroutine quaesave(iw,a,b,coefs,keep,ncols,
     1      nn,rlams,rints)
        implicit real *8 (a-h,o-z)
        dimension w(1)       
c
c       Save various types of data to the file iw. See also quaeretr.
c
c                       input parameters:
c
c  iw - the file that the data will be written to
c  a,b - the left and right endpoints of the interval [a,b]
c  coefs - the large array produced by svbld or svcmb (see) containing
c       nested Legendre expansions for the left singular functions,
c       among other things
c  keep - the number of meaningful elements in the array coefs
c  ncols - the number of left singular functions stored in coefs
c  nn - the number of subintervals in the nested discretization of
c       the interval [a,b]
c  rlams - the ncols singular values
c  rints - the ncols integrals of the left singular functions
c

c
c        store various parameters of the problem
c
 1400 format(1x,d38.32)
        write(iw,1400) a
        write(iw,1400) b
c
 1500 format(3(1x,i6))
        write(iw,1500) keep,ncols,nn
c
c        store the arrays
c
        call qua_arrwrite(iw,coefs,keep)
        call qua_arrwrite(iw,rlams,ncols)
        call qua_arrwrite(iw,rints,ncols)
c
        return
        end
c
c
c
c
c
        subroutine qua_arrwrite(iw,arr,n)
        implicit real *8 (a-h,o-z)
        dimension arr(n)
c
 1200 format(6x,d38.32)
        write(iw,1200) (arr(i),i=1,n)
c
        return
        end
c
c
c
c
c
        subroutine qua_arrread(ir,arr,n)
        implicit real *8 (a-h,o-z)
        dimension arr(n)
c
 1200 format(6x,d38.32)
        read(ir,1200) (arr(i),i=1,n)
c
        return
        end
c
c
c
c
c
        subroutine quaevolve(ier,a,b,coefs,ncols,rlams,rints,
     1      funwht,funwhtder,eps,iw,ifnewton,ifquad,nfintegr,
     2      npts,roots,weights,w,lw)
c
        implicit real *8 (a-h,o-z)
        dimension coefs(1),rlams(1),rints(1),roots(1),weights(1),w(1)
c
c       Construct a Generalized Gaussian quadrature for all of the ncols
c       user-specified left singular functions (see coefs below) that
c       have corresponding singular values (see rlams below) larger than
c       eps (see below).  The subroutine first builds a Chebychev-type
c       quadrature (i.e. an n-point quadrature for n functions), which
c       is trivial, and then attempts to reduce the number of nodes, one
c       node at a time.  Each time a node is eliminated, the subroutine
c       uses Newton's method to evolve the nodes and weights so that
c       they integrate all of the desired functions.  If Newton fails
c       (or if something else goes wrong), the algorithm will still
c       produce a correct, albeit sub-optimal, quadrature.
c
c                       Input parameters:
c
c  a,b - the ends of the interval on which the functions are to be 
c       integrated
c  coefs - the large array produced by svbld or svcmb (see) containing
c       nested Legendre expansions for the left singular functions,
c       among other things. This array should be usable as input to the
c       subroutines svbld_nesteva, svbld_nestev2, and svbld_nestem
c       (see svbld).
c  ncols - the number of left singular functions in coefs (see above)
c  rlams - the array of ncols singular values corresponding to the
c       singular functions in coefs (see above)
c  rints - the integrals of the left singular functions in coefs (see above)
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output). Please note that the weight function
c       must be non-negative for all x \in [a,b].
c
c  funwhtder - the derivative of the weight function funwht (see above).
c       The calling sequence of funwhtder must be:
c
c           funwhtder(x,whtder),
c
c       where x is the argument (input) and whtder is the value of the
c       derivative of the weight function (output).
c
c  eps - the accuracy to which the subroutine will construct the
c       quadratures. 
c  iw - the Fortran unit number on which the obtained quadratures will be 
c       stored
c  ifnewton - the parameter telling the subroutine whether to search for
c       the Gaussian quadrature, or to construct the SVD and a primitive
c       quadrature using Gram-Schmidt, and exit.  Setting ifnewton .le. 0
c       will suppress the search for the Gaussian quadrature.
c  ifquad - the parameter telling the subroutine whether or not to save
c       the quadratures in extended precision in the Fortran unit iw
c       (see above).  Setting ifquad .le. 0 will cause the quadratures
c       to be saved in double precision, and setting ifquad .gt. 0 will
c       cause them to be saved in in extended precision. Note that this
c       parameter only affects the format of the output and not the
c       accuracy of any of the calculations.
c  nfintegr - the number of left singular functions to integrate. This
c       serves as both an input parameter and an output parameter. If
c       this parameter is .le. 0, then the number of functions which
c       will be integrated is determined automatically, and is returned
c       in nfintegr (see below). If this parameter is .gt. 0, then it
c       determines the number of functions which will be integrated. If
c       nfintegr is set to be greater than the total number of left
c       singular functions, an error code will be returned (see ier
c       below).  In most cases, this parameter should be set to (for
c       example) -1; it should be set .gt. 0 only in those rare cases
c       when the user knows beforehand exactly how many functions should
c       be integrated.
c  w - the user-supplied work array
c  lw - the length of the user-supplied work array w, in real *8
c       elements.  Should be large. If its length is insufficient, ier
c       is set to 64, and the execution of the subroutine is terminated
c       (see ier below).
C       
c                       Output parameters:
c
c  ier - error return code. 
c       ier=0 means that the subroutine found quadratures for all
c             numbers of nodes down to nfintegr/2 if nfintegr is even,
c             or (nfintegr+1)/2 if nfintegr is odd.  See below for the
c             definition of nfintegr.
c       ier=2 means that the subroutine failed to get the smallest
c             possible number of nodes (which is equal to nfintegr/2 if
c             nfintegr is even, and (nfintegr+1)/2 if nfintegr is odd).
c             Otherwise, the execution was successful.
c       ier=32 means that the number nfintegr is larger than the total
c              number of left singular functions (see the description of
c              the parameter nfintegr above).  This is a fatal error.
c       ier=64 means that the amount of memory supplied in the work
c              array w is insufficient (see the parameter lw above).
c              This is a fatal error.
c
c  nfintegr - the number of obtained singular values that are greater 
c       than epsquadr; this is the number of singular functions that are
c       going to be integrated by the quadratures constructed by this
c       subroutine
c  npts - the number of points in the final quadrature
c  roots - the final quadrature nodes
c  weights - the final quadrature weights
c
c  
        external funwht,funwhtder
c
        ier=0
c
c        determine the number of functions for which the quadrature 
c        is to be constructed
c
        nfintegr0=0
        do 2200 i=1,ncols
c
        if(rlams(i) .lt. eps) goto 2400
        nfintegr0=i
 2200 continue
 2400 continue
c
        if(nfintegr .le. 0) nfintegr=nfintegr0

        if(nfintegr .gt. ncols) then
            ier=32
            return
        endif

        if (nfintegr .eq. 0) then
            npts=0
            return
        endif
c
c
c        find the initial (nfintegr-point) quadrature using the pivoted
c        Gram-Schmidt procedure
c
        call prinf('before quaeiniq, nfintegr=*',nfintegr,1)
        call prin2('and rlams(nfintegr)=',rlams(nfintegr),1)
c        
        call quaeiniq(jer,nfintegr,coefs,rlams,rints,
     1      funwht,eps,roots,weights,w,lw)

        if (jer .ne. 0) ier=1
        if (jer .eq. 8) ier=64
        if (ier .ne. 0) return
c
        npts=nfintegr
c
        call prin2('after quaeiniq, roots=*',roots,npts)
        call prin2('and weights=*',weights,npts)
c
        call prini_flush()
c
c        . . . write the header on the disk
c
        call quaeheader(iw,ncols,rlams)
        call fileflush(iw)
c
c
 3000 format(10x,'Following is the ',i3,' - point quadrature ',
     1     /, 9x,' obtained via primitive pivoted Gram-Schmidt',
     2     /,10x)
        write(iw,3000) npts
c
c        . . . store the initial quadrature in the file
c
        call quaestor(iw,ifquad,roots,weights,npts)
        call fileflush(iw)

        if (npts .eq. 1) goto 4100
        if (ifnewton .le. 0) goto 4100
c
c        . . . find Gaussian nodes
c

 3200 format(10x,'All of the following quadratures have been ',
     1    'obtained by ',/,10x,'consecutive elimination of nodes of ',
     2    'preceding quadratures')
        write(iw,3200) 
c
        call prinf('before quaepnts, npts=*',npts,1)
c
        call quaepnts(jer,nfintegr,rints,roots,weights,npts,
     1      coefs,eps,funwht,funwhtder,a,b,iw,ifquad,npts2,w,lw)

        npts=npts2

        if (jer .ne. 0) ier=1
        if (jer .eq. 2) ier=2
        if (jer .eq. 8) ier=64
        if (ier .ne. 0) return

 4100 continue
        
        return
        end
c
c
c
c
c
        subroutine quaepnts(ier,nfuns,rints,xs,ws,npts,
     1      coefs,epsout,funwht,funwhtder,a,b,iw,ifquad,n,w,lw)
        implicit real *8 (a-h,o-z)
        dimension w(1)
c
c       Starting with an npts-node quadrature formula integrating nfuns
c       functions, this subroutine successively attempts to omit one
c       node after another, and deform the remaining nodes and weights
c       into quadrature formulae integrating exactly the same nfuns
c       functions. The process is terminated when it fails.
c
c                      Input parameters:
c
c  nfuns - the number of functions that the input quadrature formula
c       integrates (and, hopefully, that the output formula will also
c       integrate)
c  rints - the exact integrals of the nfuns functions to be integrated
c  xs,ws - the nodes and weights of the npts-point input quadrature 
c       formula. These arrays function both as input parameters
c       and as outputs (see below).
c  npts - the number of nodes in the input quadrature formula
c  coefs - the large array produced by svbld or svcmb (see) and used by
c       this subroutine to evaluate the functions to be integrated. This
c       array should be usable as input to the subroutines
c       svbld_nesteva, svbld_nestev2, and svbld_nestem (see svbld).
c  epsout - the value of discrepancy (in the l^2 sense) between the
c       vector of exact integrals (given by the parameter rints above)
c       and the vector of integrals as approximated by the quadrature
c       formula, at which the subroutine will declare that the Newton
c       iteration has converged.  It should be somewhat loose, as the
c       subroutine will make several extra steps of Newton after this
c       accuracy has been achieved.
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output). Please note that the weight function
c       must be non-negative for all x \in [a,b].
c
c  funwhtder - the derivative of the weight function funwht (see above).
c       The calling sequence of funwhtder must be:
c
c           funwhtder(x,whtder),
c
c       where x is the argument (input) and whtder is the value of the
c       derivative of the weight function (output).
c
c  a,b - the left and right endpoints, respectively, of the interval on
c       which the functions are integrated
c  iw - the Fortran unit number on which the obtained quadratures will
c       be stored
c  ifquad - the parameter telling the subroutine whether or not to save
c       the quadratures in extended precision in the Fortran unit iw
c       (see above).  Setting ifquad .le. 0 will cause the quadratures
c       to be saved in double precision, and setting ifquad .gt. 0 will
c       cause them to be saved in in extended precision. Note that this
c       parameter only affects the format of the output and not the
c       accuracy of any of the calculations.
c  w - the user-supplied work array. Must be big.
c  lw - the length of the user-supplied work array w, in real *8
c       elements (see below)
c
c                      Output parameters:
c
c  ier - error return code;
c       ier=0 means that the subroutine found quadratures for all
c             numbers of nodes down to nfuns/2 if nfuns is even,
c             or (nfuns+1)/2 if nfuns is odd.
c       ier=2 means that the subroutine failed to get the smallest
c             possible number of nodes (which is equal to nfuns/2 if
c             nfuns is even, and (nfuns+1)/2 if nfuns is odd).
c             Otherwise, the execution was successful.
c       ier=8 means that the amount of memory supplied in the work
c             array w is insufficient (see the parameter lw above).
c             This is a fatal error.
c
c  n - the number of nodes in the final quadrature
c  xs,ws - the final nodes and weights
c

        ixs2=1
        lxs2=npts+2

        iws2=ixs2+lxs2
        lws2=npts+2

        isignifs=iws2+lws2
        lsignifs=npts+2

        iww=isignifs+lsignifs
        lww=lw-iww-2

        call quaepnts0(ier,nfuns,rints,xs,ws,npts,
     1      coefs,epsout,funwht,funwhtder,a,b,iw,ifquad,n,
     2      w(ixs2),w(iws2),w(isignifs),w(iww),lww)

        return
        end
c
c
c
c
c
        subroutine quaepnts0(ier,nfuns,rints,xs,ws,npts,
     1      coefs,epsout,funwht,funwhtder,a,b,iw,ifquad,n,
     2      xs2,ws2,signifs,w,lw)
        implicit real *8 (a-h,o-z)
        dimension xs(1),ws(1),xs2(1),ws2(1),rints(1),w(1),
     1      signifs(1)

        external funwht,funwhtder
c
c       Starting with an npts-node quadrature formula integrating nfuns
c       functions, this subroutine successively attempts to omit one
c       node after another, and deform the remaining nodes and weights
c       into quadrature formulae integrating exactly the same nfuns
c       functions. The process is terminated when it fails.
c
c                      Input parameters:
c
c  nfuns - the number of functions that the input quadrature formula
c       integrates (and, hopefully, that the output formula will also
c       integrate)
c  rints - the exact integrals of the nfuns functions to be integrated
c  xs,ws - the nodes and weights of the npts-point input quadrature 
c       formula. These arrays function both as input parameters
c       and as outputs (see below).
c  npts - the number of nodes in the input quadrature formula
c  coefs - the large array produced by svbld or svcmb (see) and used by
c       this subroutine to evaluate the functions to be integrated. This
c       array should be usable as input to the subroutines
c       svbld_nesteva, svbld_nestev2, and svbld_nestem (see svbld).
c  epsout - the value of discrepancy (in the l^2 sense) between the
c       vector of exact integrals (given by the parameter rints above)
c       and the vector of integrals as approximated by the quadrature
c       formula, at which the subroutine will declare that the Newton
c       iteration has converged.  It should be somewhat loose, as the
c       subroutine will make several extra steps of Newton after this
c       accuracy has been achieved.
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output). Please note that the weight function
c       must be non-negative for all x \in [a,b].
c
c  funwhtder - the derivative of the weight function funwht (see above).
c       The calling sequence of funwhtder must be:
c
c           funwhtder(x,whtder),
c
c       where x is the argument (input) and whtder is the value of the
c       derivative of the weight function (output).
c
c  a,b - the left and right endpoints, respectively, of the interval on
c       which the functions are integrated
c  iw - the Fortran unit number on which the obtained quadratures will
c       be stored
c  ifquad - the parameter telling the subroutine whether or not to save
c       the quadratures in extended precision in the Fortran unit iw
c       (see above).  Setting ifquad .le. 0 will cause the quadratures
c       to be saved in double precision, and setting ifquad .gt. 0 will
c       cause them to be saved in in extended precision. Note that this
c       parameter only affects the format of the output and not the
c       accuracy of any of the calculations.
c  lw - the length of the user-supplied work array w, in real *8
c       elements (see below)
c
c                      Output parameters:
c
c  ier - error return code;
c       ier=0 means that the subroutine found quadratures for all
c             numbers of nodes down to nfuns/2 if nfuns is even,
c             or (nfuns+1)/2 if nfuns is odd.
c       ier=2 means that the subroutine failed to get the smallest
c             possible number of nodes (which is equal to nfuns/2 if
c             nfuns is even, and (nfuns+1)/2 if nfuns is odd).
c             Otherwise, the execution was successful.
c       ier=8 means that the amount of memory supplied in the work
c             array w is insufficient (see the parameter lw above).
c             This is a fatal error.
c
c  n - the number of nodes in the final quadrature
c  xs,ws - the final nodes and weights
c
c                      Work arrays:
c
c  w - the user-supplied work array. Must be big.
c  xs2,ws2,signifs - must each be at least npts real *8 elements long
c

        ier=0
c
        n=npts
        imin=1
c
c       conduct the main loop
c
        do 2800 i=1,100000
c
        call prinf('in quaenpts, imin=*',imin,1)
c
c        construct the new sequence of elements that we will try
c        throwing out
c

        if( imin .eq. 1 ) then
c
        call quaeneqns(jer,xs,ws,n,coefs,nfuns,rints,funwht,funwhtder,
     1      w,lw,signifs)

ccc        call prin2('before quabubb3, signifs=*',signifs,n)
        call quabubb3(signifs,xs,ws,n)

        call prin2('after quaeneqns, signifs=*',signifs,n)
        call prin2('and xs=*',xs,n)
        call prin2('and ws=*',ws,n)
c
        endif
c
c
c
        call quaepnt1(jer,xs,ws,n,nfuns,rints,imin,
     1      coefs,epsout,a,b,funwht,funwhtder,xs2,ws2,w,lw)
c
        if (jer .eq. 0) goto 1350
        if (jer .eq. 4) goto 1300

        if (jer .ne. 0) ier=1
        if (jer .eq. 8) ier=8
        if (ier .ne. 0) return
 1300 continue

        imin=imin+1
c
c
        if( imin .gt. n ) then
            call prinf('bombing from quaepnts with imin=*',imin,1)

            call prinf('and n=*',n,1)
c
            call quaebubb(xs,ws,n)
c
            call prin2('for this n, xs=*',xs,n)
            call prin2('for this n, ws=*',ws,n)
c
            ier=2
            return
        endif
c
        goto 2800
c 
 1350 continue
c
c        the search has been successful. Store the results on disk,
c        and go to the next (smaller) n
c
        n=n-1
c
        call quaemove(xs2,xs,n)
        call quaemove(ws2,ws,n)
c
        call quaestor(iw,ifquad,xs2,ws2,n)

        call fileflush(iw)
        call prini_flush()

c
c     in this run, nfuns is odd: do not try for the last quadrature
c
        if( (n .eq. nfuns/2+1) .and. (mod(nfuns,2).eq.1) ) then 
           goto 3200
        endif

        if(n .eq. nfuns/2) goto 3200
c
        imin=1
c
c
 2800 continue
c
 3200 continue
c
        call prinf('at the end of quaepnts, n=*',n,1)
c
        call prin2('for this n, xs=*',xs,n)
        call prin2('for this n, ws=*',ws,n)

        call prini_flush()
c
        ier=0
c
        return
        end
c
c
c
c
c
        subroutine quaepnt1(ier,xs,ws,n,nfuns,rints,imin,
     1      coefs,epsout,a,b,funwht,funwhtder,xs2,ws2,w,lw)
        implicit real *8 (a-h,o-z)
        dimension xs(1),ws(1),w(1),rints(1),xs2(1),ws2(1)
c
c       Starting with an n-node quadrature formula integrating exactly
c       nfuns functions, this subroutine omits the node number imin
c       (input) and, starting with the resulting n-1 points, attempts to
c       construct an n-1-node quadrature formula integrating the same
c       nfuns functions exactly.
c       
c                      Input parameters:
c
c  xs,ws - the nodes and weights of the n-point input quadrature formula
c  n - the number of nodes in the input formula
c  nfuns - the number of functions that the output quadrature formula
c       should integrate exactly
c  rints - the integrals of the nfuns functions to be integrated
c  imin - the sequence number of the node to be omitted. If imin .lt. 1
c       or imin .gt. n, then no node is omitted.
c  coefs - the large array produced by the soubroutine svbld (or svcmb),
c       used by this subroutine to evaluate the functions to be
c       integrated
c  epsout - the value of discrepancy at which the subroutine will
c       declare that the Newton iteration has converged.  It should be
c       somewhat loose (the subroutine will make several extra steps of
c       Newton after this accuracy has been achieved).
c  a,b - the ends of the interval on which the functions are to be 
c       integrated
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output). Please note that the weight function
c       must be non-negative for all x \in [a,b].
c
c  funwhtder - the derivative of the weight function funwht (see above).
c       The calling sequence of funwhtder must be:
c
c           funwhtder(x,whtder),
c
c       where x is the argument (input) and whtder is the value of the
c       derivative of the weight function (output).
c
c  w - the work array. Must be sufficiently large.
c  lw - the length of the work array w.
c  
c                      Output parameters:
c
c  ier - error return code;
c       ier=0 means a normal return
c       ier=4 means that the Newton iteration failed to converge
c       ier=8 means that the amount of memory supplied in the work
c             array w is insufficient (see the parameter lw above).
c             This is a fatal error.
c  xs2, ws2 - the nodes and weights of the n-1-node quadrature formula
c

c
c       . . . copy the nodes and weights, omitting the one 
c             selected at this step
c
        ier=0
c
        j=0
        do 1400 i=1,n
c
        if(i .eq. imin) goto 1400
c
        j=j+1
        xs2(j)=xs(i)
        ws2(j)=ws(i)
 1400 continue
c
c        find the n-1-point quadrature
c
        npts=n
        if ((imin .ge. 1) .and. (imin .le. n)) npts=n-1
c
        ifout=0
c
        if(2*npts .lt. nfuns) then 
            call prinf('exiting on npts=*',npts,1)
            call prinf('and nfuns=*',nfuns,1)
            return
        endif

c
        do 2400 i=1,120

        call prinf('i=*',i,1)
c
        call prin2('before quaenewt, xs2=*',xs2,npts)
        call prin2('and ws2=*',ws2,npts)
c
        call quaenewt(jer,xs2,ws2,npts,nfuns,rints,coefs,
     1      a,b,ifout,funwht,funwhtder,dnew,dold,kcontr,w,lw)
c
        call prinf('after quaenewt, jer=*',jer,1)

        if (jer .ne. 0) ier=1
        if (jer .eq. 4) ier=4
        if (jer .eq. 8) ier=8
        if (ier .ne. 0) return

ccc        call prin2('and ws2=*',ws2,npts)
        call prinf('and kcontr=*',kcontr,1)
        call prinf('and imin=*',imin,1)
c
c        once the Newton iteration has converged, do a few more steps
c
        if(ifout .ge. 4) goto 2600
        if(ifout .ge. 1) ifout=ifout+1
        if( (dnew .lt. epsout**2) .and. (ifout .eq. 0) ) ifout=1
c
c        periodically check if we are converging fast enough
c
cccc        if( (i .eq. 30) .and. (dold/dnew .lt. 1.01) ) goto 2500
        if( (i .eq. 60) .and. (dold/dnew .lt. 1.01) ) goto 2500
        if( (i .eq. 90) .and. (dold/dnew .lt. 1.01) ) goto 2500
 2400 continue
c 
 2500 continue

        ier=4
        return
c
 2600 continue
c
        call quaebubb(xs2,ws2,npts)
c
        call prin2('exiting quaepnt1, with xs2=*',xs2,npts)
        call prin2('and ws2=*',ws2,npts)
c
        return
        end        
c
c
c
c
c
        subroutine quaenewt(ier,xs,ws,npts,nfuns,rints,coefs,
     1      a,b,ifout,funwht,funwhtder,dnew,dold,kcontr,w,lw)
        implicit real *8 (a-h,o-z)
        dimension w(1)
c
c       This subroutine conducts a single Newton iteration for the
c       determination of the npts-point quadrature for nfuns 
c       functions.
c
c                          Input parameters:
c
c  xs - the nodes in the initial quadrature
c  ws - the weights in the initial quadrature
c  npts - the number of nodes in the inital quadrature (and in the
c       quadrature being sought)
c  nfuns - the number of functions we want to integrate
c  rints - the integrals of the functions for which we are designing
c       the quadratures
c  coefs - the large array produced by a prior call to the subroutines
c       svbld or svcmb (see), used by this subroutine to evaluate the
c       functions for which the quadrature is being designed
c  a,b - the ends of the interval on which the functions are to be 
c       integrated
c  ifout - controls whether or not step length control is performed.  If
c       ifout .le. 0, then step length control is performed. If 
c       ifout .ge. 1, then step length control is not performed, with
c       the following exception. If any of the nodes end up outside of
c       the interval, then step length control will be performed,
c       regardless the value of ifout. See also kcontr below.
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output). Please note that the weight function
c       must be non-negative for all x \in [a,b].
c
c  funwhtder - the derivative of the weight function funwht (see above).
c       The calling sequence of funwhtder must be:
c
c           funwhtder(x,whtder),
c
c       where x is the argument (input) and whtder is the value of the
c       derivative of the weight function (output).
c
c  w - work array. Must be at least nfuns*npts*18 + 4*npts + 3*nfuns
c       + 600 real*8 elements long.
c  lw - the length of the work array w
c
c                          Output parameters:
c
c  ier - error return code.
c       ier=0 means a normal return.
c       ier=4 means that the maximum number of iterations of step length
c             control was exceeded.
c       ier=8 means that the amount of memory supplied in the work
c             array w is insufficient (see the parameter lw above).
c             This is a fatal error.
c  xs - updated nodes
c  ws - updated weights
c  dold - the square of the l^2 discrepancy between the true integrals
c       and their approximations by the initial quadrature
c  dnew - the square of the l^2 discrepancy between the true integrals
c       and their approximations by the quadrature at the new nodes 
c  kcontr - the number of times step length control was performed.  If
c       the Newton step fails to reduce the discrepancy between the true
c       integrals and their quadrature approximations (and if ifout .le.
c       0), the subroutine scales the change to the intial nodes by a
c       factor of 1/4, increments kcontr, and recomputes the
c       discrepancy. It repeats this process until either the Newton
c       step succeeds in reducing the discrepancy, or the maximum number
c       of iterations of step length control is reached.
c

        ier=0
c
        np2=npts*2
c
c
        isol=1
        lsol=np2+2
c
        irhs=isol+lsol
        lrhs=nfuns+2
c
        ixs2=irhs+lrhs
        lxs2=npts+2
c
        iws2=ixs2+lxs2
        lws2=npts+2
c
        isums=iws2+lws2
        lsums=nfuns+2
c
        iamatr=isums+lsums
        lamatr=nfuns*np2+2
c
        irnorms=iamatr+lamatr
        lrnorms=np2+2
c
        iww=irnorms+lrnorms
        lww=lw-iww-2

        lwwneeded=nfuns*npts*16 + 500
        if (lww .lt. lwwneeded) ier=8
        if (ier .ne. 0) return

        call quaenewt0(ier,xs,ws,npts,nfuns,rints,coefs,
     1      a,b,ifout,funwht,funwhtder,dnew,dold,kcontr,
     2      w(isol),w(irhs),w(ixs2),w(iws2),w(isums),w(iamatr),
     3      w(irnorms),w(iww))

        return
        end
c
c
c
c
c
        subroutine quaenewt0(ier,xs,ws,npts,nfuns,rints,coefs,
     1      a,b,ifout,funwht,funwhtder,dnew,dold,kcontr,
     2      sol,rhs,xs2,ws2,sums,amatr,rnorms,w)
        implicit real *8 (a-h,o-z)
        dimension xs(1),ws(1),rints(1)
        dimension w(1),sol(1),sums(1),rhs(1),xs2(1),ws2(1),
     1      amatr(nfuns,1),rnorms(1)
c
c       This subroutine conducts a single Newton iteration for the
c       determination of the npts-point quadrature for nfuns 
c       functions.
c
c                          Input parameters:
c
c  xs - the nodes in the initial quadrature
c  ws - the weights in the initial quadrature
c  npts - the number of nodes in the inital quadrature (and in the
c       quadrature being sought)
c  nfuns - the number of functions we want to integrate
c  rints - the integrals of the functions for which we are designing
c       the quadratures
c  coefs - the large array produced by a prior call to the subroutines
c       svbld or svcmb (see), used by this subroutine to evaluate the
c       functions for which the quadrature is being designed
c  a,b - the ends of the interval on which the functions are to be 
c       integrated
c  ifout - controls whether or not step length control is performed.  If
c       ifout .le. 0, then step length control is performed. If 
c       ifout .ge. 1, then step length control is not performed, with
c       the following exception. If any of the nodes end up outside of
c       the interval, then step length control will be performed,
c       regardless the value of ifout. See also kcontr below.
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output). Please note that the weight function
c       must be non-negative for all x \in [a,b].
c
c  funwhtder - the derivative of the weight function funwht (see above).
c       The calling sequence of funwhtder must be:
c
c           funwhtder(x,whtder),
c
c       where x is the argument (input) and whtder is the value of the
c       derivative of the weight function (output).
c
c                          Output parameters:
c
c  ier - error return code.
c       ier=0 means a normal return.
c       ier=4 means that the maximum number of iterations of step length
c             control was exceeded.
c  xs - updated nodes
c  ws - updated weights
c  dold - the square of the l^2 discrepancy between the true integrals
c       and their approximations by the initial quadrature
c  dnew - the square of the l^2 discrepancy between the true integrals
c       and their approximations by the quadrature at the new nodes 
c  kcontr - the number of times step length control was performed.  If
c       the Newton step fails to reduce the discrepancy between the true
c       integrals and their quadrature approximations (and if ifout .le.
c       0), the subroutine scales the change to the intial nodes by a
c       factor of 1/4, increments kcontr, and recomputes the
c       discrepancy. It repeats this process until either the Newton
c       step succeeds in reducing the discrepancy, or the maximum number
c       of iterations of step length control is reached.
c  
c                          Work arrays:
c
c  sol,rnorms - must be at least 2*npts elements long
c  rhs,sums - must be at least nfuns elements long
c  xs2,ws2 - must be at least npts elements long
c  amatr - must be at least 2*npts*nfuns elements long
c  w - must be at least nfuns*npts*16 + 500 elements long
c

        ier=0
c
        np2=npts*2
c
c        construct the linearized problem to be solved
c
        itype=1
        call quaematr(xs,ws,npts,nfuns,itype,coefs,
     1      funwht,funwhtder,amatr,sums)
c
c
        do 1200 i=1,nfuns
c
        rhs(i)=sums(i)-rints(i)
 1200 continue
c
        dold=0
        do 1400 i=1,nfuns
c
        dold=dold+(sums(i)-rints(i))**2 
 1400 continue
c
c        construct the Gram-schmidt decomposition of the matrix a
c
        eps=1.0d-100
c
        call nrleastsq(amatr,nfuns,np2,eps,ncols,rnorms,w)
ccc        call prin2('after nrleastsq, rnorms=',rnorms,nfuns)
ccc        call prinf('and ncols=',ncols,1)
c
c        construct the least squares solution of the Newton equation
c
        call nrleasts2(w,rhs,sol)
ccc        call prin2('after nrleasts2, sol=',sol,np2)
ccc        call prin2('now xs=',xs,npts)

c
c        perform step-length control
c
        scale=1
        do 4000 k=1,50
c
        kcontr=k-1
c
        call prinf('in quaenewt, k=*',k,1)
c
c        recompute the right-hand sides
c
        dstep=0
        do 2400 i=1,npts
c
        xs2(i)=xs(i)-sol(i)*scale
c
        if(xs2(i) .gt. b) then
            call prinf('node i hit right endpoint, with i=',i,1)
            goto 3900
        endif

        if(xs2(i) .lt. a) then
            call prinf('node i hit left endpoint, with i=',i,1)
            goto 3900
        endif
c
        ws2(i)=ws(i)-sol(npts+i)*scale
c
 2400 continue
        call prin2('and now xs2=',xs2,npts)
        call prin2('and ws2=',ws2,npts)
c
        itype=2
        call quaematr(xs2,ws2,npts,nfuns,itype,coefs,
     1      funwht,funwhtder,amatr,sums)
c
        dnew=0
        do 2600 i=1,nfuns
c
        dnew=dnew+(sums(i)-rints(i))**2 
 2600 continue
c
        call prin2('and dold=*',dold,1)
        call prin2('and dnew=*',dnew,1)
        call prinf('and npts=*',npts,1)
c
        if(ifout .ge. 1) then
c
            call prinf('exiting quaenewt on ifout=*',ifout,1)
c
            call quaemove(xs2,xs,npts)
            call quaemove(ws2,ws,npts)
            return
        endif

c
        if (dold .gt. dnew)  goto 4200
 3900 continue
c
        scale=scale/2
        scale=scale/2
c
        if(k .gt. 5) ier=4
ccc        if(k .gt. 20) ier=4
        if(ier .ne. 0) return
c
 4000 continue
c
 4200 continue
c
c
        call quaemove(xs2,xs,npts)
        call quaemove(ws2,ws,npts)
c
        return
        end
c
c
c
c
c
        subroutine quaematr(xs,ws,npts,nfuns,itype,coefs,
     1      funwht,funwhtder,a,sums)
        implicit real *8 (a-h,o-z)
        dimension a(nfuns,npts*2),xs(1),ws(1),sums(1)
        
        external funwht,funwhtder
c
c       Construct the Jacobian matrix of the mapping connecting the
c       quadrature points xs and the weights ws with the integrals of
c       the functions. Also, construct the approximations to the
c       integrals.
c
c                       Input parameters:
c
c  xs,ws - the nodes and weights of the npts-point quadrature formula
c  npts - the number of nodes in the input formula
c  nfuns - number of functions in coefs (see below) which xs and ws
c       attempt to integrate
c  itype - a flag controlling whether or not the Jacobian is computed.
c       itype=1 means that this subroutine will compute both the
c               Jacobian matrix and the approximations to the integrals.
c       itype=2 means that this subroutine will only compute the 
c               approximations to the integrals.
c
c  coefs - an array containing nested Legendre expansions of the
c       functions to be integrated, among other things, produced by
c       svbld or svcmb (see).
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output).
c
c  funwhtder - the derivative of the weight function funwht (see above).
c       The calling sequence of funwhtder must be:
c
c           funwhtder(x,whtder),
c
c       where x is the argument (input) and whtder is the value of the
c       derivative of the weight function (output).
c
c                       Output parameters:
c
c  a - the Jacobian matrix, dimensioned (nfuns,npts*2), mapping the
c       change in the nodes xs and weights ws to the change in the
c       approximations to the integrals of the functions in coefs (see
c       above)
c  sums - the nfuns approximations to the integrals of the functions in
c       coefs (see above)
c  

        if(itype. eq. 2) goto 2100

        do 2000 i=1,nfuns
c
        d=0
        do 1400 j=1,npts
c
        call quae_nesteva(ier,coefs,xs(j),i,funwht,funwhtder,pol,der)
        d=d+ws(j)*pol
c
        a(i,j)=der*ws(j)
        a(i,j+npts)=pol


 1400 continue
        sums(i)=d
 2000 continue
c
ccc        call prin2('in quaematr, sums=*',sums,nfuns)

        return
c
 2100 continue
c
c        calculate the approximations to the integrals
c
        do 2400 i=1,nfuns
c
        d=0
        do 2200 j=1,npts
c
        call quae_nestev2(ier,coefs,xs(j),i,funwht,pol)
c
        d=d+ws(j)*pol 
 2200 continue
c
        sums(i)=d
 2400 continue
c
       return
       end
c
c
c
c
c
        subroutine quaeiniq(ier,ncols,coefs,rlams,rints,
     1      funwht,eps,roots,weights,w,lw)
        implicit real *8 (a-h,o-z)
        dimension coefs(1),w(1)
c
c       This subroutine constructs an ncol-point quadrature for a
c       collection of ncols user-supplied left singular functions
c       produced by a previous call to svbld or svcmb (see). The
c       resulting quadrature nodes and weights integrate each left
c       singular function to the user-supplied precision eps.  The
c       quadrature this subroutine constructs requires twice as many
c       nodes as the Gaussian quadrature, but it is found much more
c       easily (using pivoted Gram-Schmidt).  Also, please note that the
c       resulting weights are not guaranteed to be positive, though they
c       tend to be so.
c
c                       Input parameters:
c
c  ncols - the number of functions for which the quadrature is to
c       be designed
c  coefs - the large array produced by svbld or svcmb (see) containing
c       nested Legendre expansions for the left singular functions,
c       among other things. This array should be usable as input to the
c       subroutines svbld_nesteva, svbld_nestev2, and svbld_nestem
c       (see svbld).
c  rlams - the array of ncols singular values corresponding to the
c       singular functions in coefs (see above)
c  rints - the integrals of the ncols singular functions for which the
c       quadrature is to be designed
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output).
c  
c  eps - the accuracy to which the subroutine will design the
c       quadratures
c  w - the work array. If its length is insufficient, the execution of
c       this subroutine is terminated and an error code is returned (see
c       ier below).
c  lw - the size of the work array w 
c
c                      Output parameters:
c
c  ier - error return code;
c       ier=0 means a normal return
c       ier=8 means that the amount of memory supplied in the work array
c             w is insufficient (see also the parameter lw above).
c  roots - the ncols quadrature nodes
c  weights - the weights corresponding to the nodes roots. Note that
c       these weights are not guaranteed to be positive, although
c       they usually will be.
c

        ier=0
c
c        recover discretization from coefs
c
        call svbld_decod(coefs,k7,kpts,nn,
     1      keep7,iab7,ix,iwhts,icoefs7)

        n=kpts*nn
c
c        allocate memory
c
        iamatr=1
        lamatr=ncols*n+2
c
        irnorms=iamatr+lamatr
        lrnorms=n+2  
c
        ninire=2

        iipivots=irnorms+lrnorms
        lipivots=n/ninire+4 
c
        irhs=iipivots+lipivots
        lrhs=ncols+2
c
c
        lwneeded=irhs+lrhs+100

        if (lw .lt. lwneeded) ier=8
        if (ier .ne. 0) return
c
        call quaeiniq0(ncols,coefs,rlams,rints,n,coefs(ix),
     1      coefs(iwhts),funwht,eps,roots,weights,
     2      w(iamatr),w(irnorms),w(iipivots),w(irhs))

        return
        end
c
c
c
c
c
        subroutine quaeiniq0(ncols,coefs,rlams,rints,n,xs,whts,
     1      funwht,eps,roots,weights,amatr,rnorms,ipivots,rhs)
        implicit real *8 (a-h,o-z)
        dimension amatr(ncols,n),coefs(1),xs(1),whts(1),
     1      rnorms(1),ipivots(1),roots(1),weights(1),
     2      rints(1),rhs(1),rlams(1)
c
c       This subroutine constructs an ncol-point quadrature for a
c       collection of ncols user-supplied left singular functions
c       produced by a previous call to svbld or svcmb (see). The
c       resulting quadrature nodes and weights integrate each left
c       singular function to the user-supplied precision eps.  The
c       quadrature this subroutine constructs requires twice as many
c       nodes as the Gaussian quadrature, but it is found much more
c       easily (using pivoted Gram-Schmidt).  Also, please note that the
c       resulting weights are not guaranteed to be positive, though they
c       tend to be so.
c
c                       Input parameters:
c
c  ncols - the number of functions for which the quadrature is to
c       be designed
c  coefs - the large array produced by svbld or svcmb (see) containing
c       nested Legendre expansions for the left singular functions,
c       among other things. This array should be usable as input to the
c       subroutines svbld_nesteva, svbld_nestev2, and svbld_nestem
c       (see svbld).
c  rlams - the array of ncols singular values corresponding to the
c       singular functions in coefs (see above)
c  rints - the integrals of the ncols singular functions for which the
c       quadrature is to be designed
c  n - the number of nodes in the discretization of the functions
c  xs - an array of length n containing the discretization of the
c       functions to be integrated
c  whts - the array of weights associated with the discretization xs
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output).
c  
c  eps - the accuracy to which the subroutine will design the
c       quadratures
c
c                      Output parameters:
c
c  roots - the ncols quadrature nodes
c  weights - the weights corresponding to the nodes roots. Note that
c       these weights are not guaranteed to be positive, although
c       they usually will be.
c  
c                      Work arrays:
c
c  amatr - must be at least n*ncols real *8 elements long
c  rnorms - must be at least n+1 real *8 elements long
c  ipivots - must be at least n+1 integer *4 elements long
c  rhs - must be at least ncols real *8 elements long
c

c
c        construct the matrix of values of the functions for which the
c        quadratures are to be designed
c
        do 1400 i=1,ncols
        do 1200 j=1,n
c
        call svbld_nestev2(ier,coefs,xs(j),i,val)
c
        amatr(i,j)=val *sqrt(whts(j))
 1200 continue
 1400 continue
c
c        conduct the pivoted Gram-Schmidt procedure on amatr
c
        call quaeppiv(amatr,ncols,n,rnorms,ipivots)
ccc        call prin2('in quaeiniq after quaeppiv, rnorms=',rnorms,ncols)
        call prinf('in quaeiniq, ipivots=',ipivots,ncols)
c
c        sort the array ipivots
c
        call quaeibubb(ipivots,ncols)
c
c        construct the nodes of the rudimentary quadrature
c
        do 1600 i=1,ncols
c
        roots(i)=xs(ipivots(i))
        weights(i)=whts(ipivots(i))
 1600 continue

ccc        call prin2('in quaeiniq, roots=*',roots,ncols)
c
c        construct the corresponding weights by solving for them
c        in the least squares sense
c
        do 2400 i=1,ncols
        do 2200 j=1,ncols
c
        call funwht(roots(j),ddd)
        call svbld_nestev2(ier,coefs,roots(j),i,val)
c
        amatr(i,j)=val*ddd
 2200 continue
c
        rhs(i)=rints(i)
 2400 continue
c
ccc        call prin2('in quaeiniq, rhs=*',rhs,ncols)
c       
        call qrsolv(amatr,ncols,rhs,rcond)
        call quaemove(rhs,weights,ncols)
c
        return
        end
c
c
c
c
c
        subroutine quaebubb(xs,ws,n)
        implicit real *8 (a-h,o-z)
        dimension xs(1),ws(1)
c
        do 1400 i=1,n
        do 1200 j=1,n-1
        if(xs(j) .lt. xs(j+1)) goto 1200
c
        d=xs(j)
        xs(j)=xs(j+1)
        xs(j+1)=d
c
        d=ws(j)
        ws(j)=ws(j+1)
        ws(j+1)=d
 1200 continue
 1400 continue
        return
        end
c
c
c
c
c
        subroutine quaeppiv(b,n,m,rnorms,ipivots)
        implicit real *8 (a-h,o-z)
        dimension b(n,m),rnorms(1),ipivots(1)
c
c       This subroutine applies a pivoted double Gram-Schmidt procedure
c       to the matrix b(n,m), where n < m, and returns an array of the
c       indicies of the pivot columns, sorted in the order they were
c       chosen, as well as the first n Gram-Schmidt vectors.
c
c                       Input parameters:
c
c  b - the matrix to be gram-schmidt'ed. It is destroyed by this
c       subroutine
c  n,m - dimensionalities of the matrix b
c  rnorms, ipivots - treated as both work arrays and as output arrays.
c       Both should be at least m+1 elements long.
c  
c                       Output parameters:
c
c  b - the matrix of gram-schmidt vectors of the matrix b. note 
c       that on exit from this subroutine only the first n columns of b
c       are meaningful, the rest making no sense whatsoever, so that
c       effectively on exit b is dimensioned b(n,n)
c  rnorms - the normalizing factors in the gram-schmidt process.  Only
c       the first n of them are meaningful, but the array has to be
c       dimensioned by the user to be at least m+1 real *8 elements
c       long.
c  ipivots - the sequence numbers of the pivots used, in the order in
c        which they were used.  Only the first n of them are
c        meaningful, but the array has to be dimensioned by the user to
c        be at least m+1 integer *4 elements long.
c
        do 1100 i=1,m
        ipivots(i)=i
 1100 continue
c
c       . . . prepare the array of values of norms 
c             of columns
c
        done=1
        dtot=0
        do 1400 i=1,m
        d=0
        do 1200 j=1,n
        d=d+b(j,i)**2
 1200 continue
        rnorms(i)=d
        dtot=dtot+d
 1400 continue
c
c       . . . conduct gram-schmidt iterations
c
        do 4000 i=1,n
c
c       find the pivot  
c
        ipivot=i
        rn=rnorms(i)
c
        do 2200 j=i+1,m
        if(rnorms(j) .le. rn) goto 2200
        rn=rnorms(j)
        ipivot=j
 2200 continue
 2400 continue
c
c       put the column number ipivot in the i-th place
c
        do 2600 j=1,n
        d=b(j,i)
        b(j,i)=b(j,ipivot)
        b(j,ipivot)=d
 2600 continue
c
        iijj=ipivots(i)
        ipivots(i)=ipivots(ipivot)
        ipivots(ipivot)=iijj
c
        d=rnorms(ipivot)
        rnorms(ipivot)=rnorms(i)
        rnorms(i)=d
c
c       orthogonalize the i-th column to all preceding ones
c
        if(i .eq. 1) goto 2790
        do 2780 j=1,i-1
c
        call mvecscap(b(1,i),b(1,j),n,d)
c
        do 2770 l=1,n
        b(l,i)=b(l,i)-b(l,j)*d
 2770 continue
 2780 continue
 2790 continue
c
c       normalize the i-th column
c
        call mvecscap(b(1,i),b(1,i),n,d)
c
c       if the norm of the remaining part of the matrix 
c       is sufficiently small - terminate the process
c
        d=done/dsqrt(d)
        do 2800 j=1,n
        b(j,i)=b(j,i)*d
 2800 continue
c
c        orthogonalize everything else to it 
c
        do 3200 j=i+1,m
c
        call mvecscap(b(1,i),b(1,j),n,d)
c
        rrn=0
        do 3000 l=1,n
        b(l,j)=b(l,j)-b(l,i)*d
        rrn=rrn+b(l,j)**2
 3000 continue
        rnorms(j)=dsqrt(rrn)
 3200 continue 
 3400 continue
 4000 continue
c
 4200 continue
c
        return
        end
c
c
c
c
c
        subroutine quaeheader(iw,ncols,rlams)
        implicit real *8 (a-h,o-z)
        dimension rlams(1)
c
c       store the header of this run
c
 1200 format('c        ')
 1800 format('c     In this run, the singular values are:')
        write(iw,1200)
        write(iw,1800)
        write(iw,1200)
c
 1900 format('c',6(2x,e11.5))
c
        n=ncols/6
        ii=ncols-n*6
c
        do 2000 i=1,n
c
        jj=(i-1)*6
        write(iw,1900) (rlams(jj+j),j=1,6)
 2000 continue
c
        jj=n*6
        if(ii .ne. 0)
     1      write(iw,1900) (rlams(jj+j),j=1,ii)
c
        write(iw,1200)
c
        return
        end
c
c
c
c
        subroutine quaestor(iw,ifquad,xs,ws,ns)
        implicit real *8 (a-h,o-z)

        if (ifquad .le. 0) then
            call quaestor_dble(iw,xs,ws,ns)
        endif

        if (ifquad .gt. 0) then
            call quaestor_quad(iw,xs,ws,ns)
        endif

        return
        end
c
c
c
c
c
        subroutine quaestor_dble(iw,xs,ws,ns)
        implicit real *8 (a-h,o-z)
        dimension xs(1),ws(1)
c
 2200 format('c        ')
        write(iw,2200)
c
 2400 format('c  Data for ',i3,' nodes')
        write(iw,2400) ns
        write(iw,2200)
c
 2500 format('c        Nodes:')
        write(iw,2500)
        write(iw,2200)
c
cccc 2600 format(5x,i1,2x,e22.16,',',e22.16,',')
 2600 format(5x,i1,2x,d22.16,',',d22.16,',')
c
        n=ns/2
        ii=ns-n*2
        do 2800 i=1,n
c
	i0=mod(i,10)
        if(i0 .eq. 0) i0=11
        write(iw,2600) i0,xs(i*2-1),xs(i*2)
 2800 continue
c
        if(ii .ne. 0) write(iw,2600) n+1,xs(ns)
c
        write(iw,2200)
 3200 format('c        Weights:')
        write(iw,3200)
        write(iw,2200)
c
        do 3400 i=1,n
c
	i0=mod(i,10)
        if(i0 .eq. 0) i0=11
        write(iw,2600) i0,ws(i*2-1),ws(i*2)
 3400 continue
c
        if(ii .ne. 0) write(iw,2600) n+1,ws(ns)
c
        write(iw,2200)
c
        return
        end
c
c
c
c
c
        subroutine quaestor_quad(iw,xs,ws,ns)
        implicit real *8 (a-h,o-z)
        dimension xs(1),ws(1)
c
 4100 format('c        ')
        write(iw,4100)
c
 4300 format('c  Data for ',i3,' nodes')
        write(iw,4300) ns
        write(iw,4100)
c
 4500 format('c        Nodes:')
        write(iw,4500)
        write(iw,4100)
c
ccc 4600 format(5x,i1,2x,e22.16,',',e22.16,',')
ccc 4600 format(5x,i1,2x,e45.39,',')
ccc 4600 format(5x,i1,2x,e41.35,',')
 4600 format(5x,i1,2x,d41.35,',')
c
        do 4800 i=1,ns
c
	i0=mod(i,10)
        if(i0 .eq. 0) i0=11
        write(iw,4600) i0,xs(i)
 4800 continue
c
c
        write(iw,4100)
 5200 format('c        Weights:')
        write(iw,5200)
        write(iw,4100)
c
        do 5400 i=1,ns
c
	i0=mod(i,10)
        if(i0 .eq. 0) i0=11
        write(iw,4600) i0,ws(i)
 5400 continue
c
c
        write(iw,4100)
c
        return
        end
c
c
c
c
c
        subroutine quabubb3(signifs,xs,ws,npts)
        implicit real *8 (a-h,o-z)
        dimension xs(1),ws(1),signifs(1)
c
        do 1400 i=1,npts
        do 1200 j=1,npts-1
c
        if(signifs(j) .le. signifs(j+1) ) goto 1200
c
        d=xs(j)
        xs(j)=xs(j+1)
        xs(j+1)=d
c
        d=ws(j)
        ws(j)=ws(j+1)
        ws(j+1)=d
c
        d=signifs(j)
        signifs(j)=signifs(j+1)
        signifs(j+1)=d
c
 1200 continue
 1400 continue
c
        return
        end
c
c
c
c
c
c
        subroutine quaeneqns(ier,xs,ws,npts,coefs,nfuns,rints,funwht,
     1      funwhtder,w,lw,signifs)
        implicit real *8 (a-h,o-z)
        dimension xs(1),ws(1),w(1),signifs(1)
c
c       Evaluate the magnitudes of the contributions of all the nodes.
c       Specifically, this subroutine first constructs the Jacobian
c       matrix connecting the changes in the quadrature nodes xs and
c       weights ws (see) with the changes in the approximations to the
c       integrals of the functions. Then, one at a time, it omits a node
c       and its corresponding weight and solves the linear system
c       involving the Jacobian matrix (minus those two columns), in the
c       least squares sense, for the required corrections to xs and ws.
c       The magnitude of the contribution of the omitted node is the sum
c       of squares of the vector of corrections.
c
c                      Input parameters:
c
c  xs,ws - the nodes and weights of the npts-point quadrature formula
c  npts - the number of nodes in the input formula
c  coefs - the large array produced by svbld or svcmb (see) and used by
c       this subroutine to evaluate the functions to be integrated. This
c       array should be usable as input to the subroutines
c       svbld_nesteva, svbld_nestev2, and svbld_nestem (see svbld).
c  nfuns - the number of functions that the input quadrature formula
c       integrates exactly 
c  rints - the integrals of the functions
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output).
c
c  funwhtder - the derivative of the weight function funwht (see above).
c       The calling sequence of funwhtder must be:
c
c           funwhtder(x,whtder),
c
c       where x is the argument (input) and whtder is the value of the
c       derivative of the weight function (output).
c
c  w - the work array. If the length of w is too small, the execution of
c       the subroutine is terminated and an error code is returned (see
c       ier below).
c  lw - the length of the work array w
c  
c                      Output parameters:
c
c  ier - error return code. 
c       ier=0 mean a normal return
c       ier=8 means that the amount of memory was supplied in the work
c             array w is insufficient (also, see parameter lw above).
c             This is a fatal error.
c  signifs - the significances of the nodes in the quadrature formula
c       (n of them).
c

        ier=0
c
c     ... allocate memory
c
        np2=npts*2
c
        ia=1
        la=nfuns*np2+2
c
        ib=ia+la
        lb=nfuns*nfuns+2
c
        ic=ib+lb
        lc=nfuns*np2+2
c
        id=ic+lc
        ld=nfuns*nfuns+2
c
        irhs=id+ld
        lrhs=nfuns+2
c
        isol=irhs+lrhs
        lsol=nfuns+2
c
        istep=isol+lsol
        lstep=np2+2
c
        isums=istep+lstep
        lsums=nfuns+2
c
        iwork=isums+lsums

        lwneeded=lsums + nfuns*(nfuns+2) + 100
c
        if( lwneeded .gt. lw ) then
            ier=8
            call prinf_long('in quaeneqns, memory needed is*',
     1          lwneeded,1)
            call prinf_long('in quaeneqns, memory available is*',lw,1)
            return
        endif
c
        call quaeneqns0(xs,ws,npts,coefs,nfuns,rints,
     1      funwht,funwhtder,signifs,w(isums),w(ia),w(ib),
     2      w(ic),w(id),w(irhs),w(isol),w(istep),w(iwork))
c
        return
        end
c
c
c
c
        subroutine quaeneqns0(xs,ws,npts,coefs,nfuns,rints,
     1      funwht,funwhtder,signifs,sums,a,b,c,d,rhs,
     2      sol,step,work)
        implicit real *8 (a-h,o-z)
c
        dimension a(nfuns,npts*2),b(nfuns,nfuns),
     1       c(nfuns,npts*2),d(nfuns,nfuns),
     2       work(1),sums(1),xs(1),ws(1),coefs(1),
     3       rhs(1),sol(1),step(1),signifs(1),rints(1)
c
c       Evaluate the magnitudes of the contributions of all the nodes.
c       Specifically, this subroutine first constructs the Jacobian
c       matrix connecting the changes in the quadrature nodes xs and
c       weights ws (see) with the changes in the approximations to the
c       integrals of the functions. Then, one at a time, it omits a node
c       and its corresponding weight and solves the linear system
c       involving the Jacobian matrix (minus those two columns), in the
c       least squares sense, for the required corrections to xs and ws.
c       The magnitude of the contribution of the omitted node is the sum
c       of squares of the vector of required corrections.
c
c                      Input parameters:
c
c  xs,ws - the nodes and weights of the npts-point quadrature formula
c  npts - the number of nodes in the input formula
c  coefs - the large array produced by svbld or svcmb (see) and used by
c       this subroutine to evaluate the functions to be integrated. This
c       array should be usable as input to the subroutines
c       svbld_nesteva, svbld_nestev2, and svbld_nestem (see svbld).
c  nfuns - the number of functions that the input quadrature formula
c       integrates exactly 
c  rints - the integrals of the functions
c  funwht - a user-supplied weight function.  The calling sequence of
c       funwht must be:
c
c           funwht(x,weight),
c
c       where x is the argument (input) and weight is the value of the
c       weight function (output).
c
c  funwhtder - the derivative of the weight function funwht (see above).
c       The calling sequence of funwhtder must be:
c
c           funwhtder(x,whtder),
c
c       where x is the argument (input) and whtder is the value of the
c       derivative of the weight function (output).
c  
c                      Output parameters:
c
c  signifs - the significances of the nodes in the quadrature formula
c       (n of them).
c
c                       Work arrays:
c
c  sums,rhs,sol - must be at least nfuns elements long
c  a,c - must be at least 2*npts*nfuns elements long
c  b,d - must be at least nfuns*nfuns elements long
c  step - must be at least 2*npts elements long
c  work - must be at least nfuns*(nfuns+2)+10 elements long
c

        np2=npts*2
c

c
c     construct the linearized problem to be solved
c
        ier=0
        itype=1
        call quaematr(xs,ws,npts,nfuns,itype,coefs,
     1      funwht,funwhtder,a,sums)
ccc        call prin2('sums=',sums,nfuns)
ccc        call prin2('rints=',rints,nfuns)

c
c     construct the system of normal equations
c

        call quaenmul(a,b,nfuns,np2)
        call orthom(b,nfuns,work,rcond)

cccc        call prin2('after orthom, rcond=*',rcond,1)
cccc        call prin2('and a=*',a,nfuns*np2)
cccc        call prin2('and b=*',b,nfuns*nfuns)

c
c     store a and b
c
        call quaemove(a,c,nfuns*np2)
        call quaemove(b,d,nfuns*nfuns)
c
c
c     evaluate the magnitudes of the contributions of all nodes by
c     trying to omit the nodes one at a time and constructing the least
c     squares solutions (npts of them) to the resulting problems
c
c
        do 1200 k=1,npts
c
c
c     now, a is the matrix of the problem to be solved, and
c     b contains the inverse of a a', get them...
c
        call quaemove(c,a,nfuns*np2)
        call quaemove(d,b,nfuns*nfuns)

c
c     omit the k-th node and weight
c
c     NOTE that the omission of the i-th column of the matrix a
c     is a rank-1 update. This corresponds to a rank-1 
c     update (NOT a rank-2 update as one may think)
c     of the matrix a a', 
c     
c     a a' - u u'
c
c     where u is the i-th column of the matrix a. We use the 
c     Sherman-Morrison-Woodbury formula with the parameter ifsign=1.
c

c
c     first, eliminate the k-th column (i.e. the k-th node)
c     and find the rank-1 update to the inverse of a a'
c
        jcol=k
        ifsign=1
        call quaemu(b,nfuns,a(1,jcol),a(1,jcol),work,ifsign)
        do i=1,nfuns
           a(i,jcol)=0
        enddo
c
c     now, eliminate the (k+npts)-th column (i.e. the k-th weight)
c     and find the rank-1 update to the inverse of a a'
c
        jcol=k+npts
        ifsign=1
        call quaemu(b,nfuns,a(1,jcol),a(1,jcol),work,ifsign)
        do i=1,nfuns
           a(i,jcol)=0
        enddo


c
c     construct the error vector
c
        do i=1,nfuns
           rhs(i)=-rints(i)+sums(i)-ws(k)*c(i,k+npts)
        enddo
ccc        call prin2('rhs=*',rhs,nfuns)

c
c     find the least squares solution 
c
        call quaematvec1(b,nfuns,rhs,sol)
        call quaematvec4(a,nfuns,np2,sol,step)
ccc        call prin2('and sol=*',sol,nfuns)
ccc        call prin2('and step=*',step,np2)

c
c     find the significance 
c
        dstep=0
        do i=1,np2
           dstep=dstep+step(i)**2
        enddo

        signifs(k)=dstep

 1200   continue

cccc        call prin2('signifs=*',signifs,npts)

        return
        end

c
c
c
c
c
        subroutine quaenmul(a,c,m,n)
        implicit real *8 (a-h,o-z)
        real *8 a(m,n),c(m,m),cd
c
c        multiply matrices a and a' getting c
c
        do 2000 i=1,m
        do 1800 j=1,m
        cd=0
        do 1200 k=1,n
        cd=cd+a(i,k)*a(j,k)
 1200 continue
        c(i,j)=cd
 1800 continue
 2000 continue
        return
        end
c
c
c
c
c
        subroutine quaemu(ainv,n,u,v,work,ifsign)
        implicit real *8 (a-h,o-z)
c
c     This subroutine applies Sherman-Morrison-Woodbury formula
c     to obtain the rank-1 update of the inverse of the matrix a.
c
c                                         -1
c     More precisely, given the inverse  a
c     the subroutine will return 
c
c                         -1
c                (a + uv')  , ifsign=0, or      (1)
c                                       
c                         -1
c                (a - uv')  , ifsign=1,         (2)
c                                       
c     where u and v are two given n-dimensional vectors.
c
c     Please note that u and v are used in the rank-1 update of the 
c     original matrix a, and that all computations in this subroutine
c     are performed with the INVERSE of the matrix a. 
c
c     This is a memory management routine for the routine
c     quaemu0, which performs the actual work.
c
c            Input paramenters:
c
c  a - the matrix dimensioned a(n,n) that contains the inverse of a
c  u,v - the vectors dimensioned u(n) and v(n) 
c
c  ifsign - the parameter that chooses the sign in 
c           Sherman-Morrison-Woodbury formula:
c
c     ifsign=0
c
c              -1    -1    -1              -1   -1     -1
c     (a + uv')   = a   - a   u  (1 + v' a   u)    v' a       (3)
c
c
c     ifsign=1
c
c              -1    -1    -1              -1   -1     -1
c     (a - uv')   = a   + a   u  (1 - v' a   u)    v' a       (4)
c
c            Output parameters:
c
c  a - the rank-1 update of the inverse of a.
c
c            Work arrays:
c
c  work - must be at least 2*n real *8 elements long.
c
        real *8 ainv(n,n),u(n),v(n),  work(1)
c
        ix=1
        lx=n
c
        iy=ix+lx
        ly=n
c
        call quaemu0(ainv,n,u,v,work(ix),work(iy),ifsign)
        return
        end
c
c
c
c
c
        subroutine quaemu0(ainv,n,u,v,x,y,ifsign)
        implicit real *8 (a-h,o-z)
c
        real *8 ainv(n,n),u(n),v(n),x(n),y(n)
c
        call quaematvec1(ainv,n,u,x)
        call quaematvec2(ainv,n,v,y)
c
        alpha=0
        do 1200 i=1,n
        alpha=alpha+v(i)*x(i)
 1200   continue
c
        if( ifsign.eq.0 ) alpha=+1/(1+alpha)
        if( ifsign.eq.1 ) alpha=-1/(1-alpha)
c
        do 1600 j=1,n
        do 1400 i=1,n
c
        ainv(j,i)=ainv(j,i)-alpha*x(j)*y(i)
 1400   continue
 1600   continue
c
        return
        end
c
c
c
c
c
        subroutine quaemv(a,m,n,u,v,x,y)
        implicit real *8 (a-h,o-z)
c
c     Specifically, given the rank-1 update of the matrix a, 
c
c     a + u v'               (1)
c
c     this subroutine will return two vectors x and y 
c     to be used in rank-2 update of the matrix a a' 
c
c     a a' + x u' + u y'     (2)
c
c     Please note that u and v describe the rank-1 update of the 
c     original matrix a, and all computations in this subroutine
c     are performed with the ORIGINAL matrix a. 
c
c            Input paramenters:
c
c  a - the matrix dimensioned a(m,n) 
c  u,v - the vectors dimensioned u(m) and v(n) 
c
c            Output parameters:
c
c  x,y - the vectors dimensioned x(m) and y(m) 
c
        real *8 a(m,n),u(m),v(n),x(m),y(m) 
c
        call quaematvec3(a,m,n,v,x)
c
        alpha=0
        do 1200 i=1,n
        alpha=alpha+v(i)*v(i)
 1200   continue
c
        do 1400 i=1,m
        y(i)=alpha*u(i)+x(i)
 1400   continue
c
        return
        end
c
c
c
c
c
        subroutine quaemn(icol,a,m,n,aainv,work,ifzero)
        implicit real *8 (a-h,o-z)
c
c     Find the rank-1 update of the normal equations due to omission of
c     a column in the underlying linear system.
c
c     More precisely, given the rank-1 update of the matrix a, obtained
c     by setting to zero (omitting) the icol-th column of the matrix a,
c     the routine will return the rank-1 update of the inverse of the
c     normal equation matrix a a'
c
c            Input parameters:
c
c  a - the matrix dimensioned a(m,n) 
c  aainv - the inverse of the matrix a a' dimensioned aainv(m,m)
c  icol - the column of the matrix a to be eliminated 
c  ifzero - if this parameter is equal to 1, set the icol-th
c           column of the matrix a to zero. Otherwise, it is ignored.
c
c            Output parameters:
c
c  aainv - the rank-1 update of the inverse of the matrix a a'
c
c            Work arrays:
c
c  work - must be at least 2*m real *8 elements long
c
        real *8 a(m,n),aainv(m,m), work(1)
c
        ifsign=1
        call quaemu(aainv,m,a(1,icol),a(1,icol),work,ifsign)
c
        if( ifzero.eq.1 ) then
        do 1200 i=1,m
           a(i,icol)=0
 1200   continue
        endif
c        
        return
        end
c
c
c
c
c
        subroutine quaematvec1(a,n,x,y)
        implicit real *8 (a-h,o-z)
        real *8 a(n,n),x(1),y(1),cd
c
c        apply the matrix a to the vector x obtaining y
c
        do 1400 i=1,n
        cd=0
        do 1200 j=1,n
        cd=cd+a(i,j)*x(j)
 1200 continue
        y(i)=cd
 1400 continue
        return
        end
c
c
c
c
c
        subroutine quaematvec2(a,n,x,y)
        implicit real *8 (a-h,o-z)
        real *8 a(n,n),x(1),y(1),cd
c
c        apply the transpose of the matrix a to the vector x obtaining y
c
        do 1400 i=1,n
        cd=0
        do 1200 j=1,n
        cd=cd+a(j,i)*x(j)
 1200 continue
        y(i)=cd
 1400 continue
        return
        end
c
c
c
c
c
        subroutine quaematvec3(a,m,n,x,y)
        implicit real *8 (a-h,o-z)
        real *8 a(m,n),x(1),y(1),cd
c
c        apply the matrix a to the vector x obtaining y
c
        do 1400 i=1,m
        cd=0
        do 1200 j=1,n
        cd=cd+a(i,j)*x(j)
 1200 continue
        y(i)=cd
 1400 continue
        return
        end
c
c
c
c
c
        subroutine quaematvec4(a,m,n,x,y)
        implicit real *8 (a-h,o-z)
        real *8 a(m,n),x(1),y(1),cd
c
c        apply the transpose of the matrix a to the vector x obtaining y
c
        do 1400 i=1,n
        cd=0
        do 1200 j=1,m
        cd=cd+a(j,i)*x(j)
 1200 continue
        y(i)=cd
 1400 continue
        return
        end
c
c
c
c
c
        subroutine quae_nesteva(ier,coefs,x,i,funwht,funwhtder,
     1      val,der)
        implicit real *8 (a-h,o-z)
        external funwht,funwhtder

        call svbld_nesteva(ier,coefs,x,i,val2,der2)

        call funwht(x,whtval)
        val=val2 *whtval

        call funwhtder(x,whtder)
        der= val2*whtder +der2*whtval
c
c
ccc        val=val2
ccc        der=der2
        
        return
        end
c
c
c
c
c
        subroutine quae_nestev2(ier,coefs,x,i,funwht,val)
        implicit real *8 (a-h,o-z)

        call funwht(x,whtval)
        call svbld_nestev2(ier,coefs,x,i,val2)

        val=val2 *whtval
c
c
ccc        val=val2

        return
        end
c
c
c
c
c
        subroutine quaeibubb(ipivots,ncols)
        dimension ipivots(1)
c
        do 1400 i=1,ncols
        do 1200 j=1,ncols-1
c
        if(ipivots(j) .lt. ipivots(j+1)) goto 1200
c
        k=ipivots(j)
        ipivots(j)=ipivots(j+1)
        ipivots(j+1)=k
 1200 continue
 1400 continue
c
        return
        end

c
c
c
c
c
        subroutine quaemove(x,y,n)
        implicit real *8 (a-h,o-z)
        dimension x(1),y(1)
c
        do 1200 i=1,n
        y(i)=x(i)
 1200 continue

        return
        end
