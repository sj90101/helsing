c 
c 
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc 
c
c       This is the end of the debugging code, and the beginning of the 
c       "practical" Chebychev code proper. 
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c        The code below contains two user-callable subroutines:
c        chebexps_pract and chebinm_pract. Following is a brief 
c        description of these two subroutines.
c 
c   chebexps_pract - constructs the "practical" chebychev nodes 
c         on the interval [-1,1], and the weights for the
c         corresponding order n quadrature. It also constructs
c         the matrix converting the values of a function at
c         the said nodes into the coefficients of this function's
c         Chebychev transform (the matrix u), and the inverse 
c         v of u, converting the Chebychev coefficients of a 
c         function into its values at the "practical" Chebychev
c         nodes.
c
c   chebinm_pract - For the user-specified n, this constructs
c        the matrices of spectral indefinite integration and/or
c        spectral differentiation on the n PRACTICAL Chebychev 
c        nodes on the interval [-1,1]
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c 
        subroutine chebexps_pract(itype,n,x,u,v,whts)
        implicit real *8 (a-h,o-z)
        save
        dimension x(1),whts(1),u(n,n),v(n,n)
c 
c       This subroutine constructs the "practical" Chebychev nodes (also
c       called Chebyshev extrema nodes) on the interval [-1,1], and the
c       weights for the corresponding order n quadrature. It also
c       constructs the matrix converting the coefficients of a Chebychev
c       expansion into its values at the n "practical" Chebychev nodes.
c       No attempt has been made to make this code efficient, but its
c       speed is normally sufficient, and it is mercifully short.
c 
c                   input parameters:
c 
c  itype - the type of the calculation to be performed
c          itype=0 means that only the practical Chebychev nodes are
c                  to be constructed.
c          itype=1 means that only the nodes and the weights
c                  are to be constructed
c          itype=2 means that the nodes, the weights, and
c                  the matrices u, v are to be constructed
c  n - the number of practical Chebychev nodes and weights to be generated
c 
c                   output parameters:
c 
c  x - the order n practical Chebychev nodes - computed independently
c      of the value of itype.
c  u - the n*n matrix converting the  values at of a polynomial of order
c      n-1 at n practical Chebychev nodes into the coefficients of its
c      Chebychev expansion - computed only in itype=2
c  v - the n*n matrix converting the coefficients of an n-term Chebychev
c      expansion into its values at n practical Chebychev nodes (note that
c      v is the inverse of u) - computed only in itype=2
c  whts - the corresponding quadrature weights - computed only
c         if itype .ge. 1
c

c 
c       . . . construct the chebychev nodes on the interval [-1,1]
c 
        ZERO=0
        DONE=1
        pi=atan(done)*4
        h=pi/(n-1)
        do 1200 i=1,n
        t=(i-1)*h
        x(n-i+1)=cos(t)
1200  CONTINUE
c 
        if(itype .eq. 0) return
c 
c        construct the weights of the quadrature
c        formula based on the chebychev extrema nodes,
c        and also the matrix of the chebychev transform
c 
c        . . . construct the first two rows of the matrix
c 
        if(itype .eq. 1) goto 1350
        do 1300 i=1,n
        u(1,i)=1
        u(2,i)=x(i)
 1300 continue
 1350 continue
c 
c       construct the rest of the rows
c 
        do 2000 i=1,n

        Tjm2=1
        Tjm1=x(i)
        whts(i)=1
c 
        ic=-1
        do 1400 j=2,n-1
c 
c       calculate the T_j(x(i))
c 
        Tj=2*x(i)*Tjm1-Tjm2
c 
        if(itype .eq. 2) u(j+1,i)=Tj
c 
        tjm2=tjm1
        tjm1=tj
c 
c       calculate the contribution of this power to the
c       weight
c 
        ic=-ic
        if(ic .lt. 0) goto 1400
        rint=-(done/(j+1)-done/(j-1))
        whts(i)=whts(i)-rint*tj
 1400 continue

        whts(i)=whts(i)*2/(n-1)
        if (i .eq. 1) whts(i)=whts(i)/2
        if (i .eq. n) whts(i)=whts(i)/2
 2000 continue
c
c       scale the matrix
c
        if (itype .eq. 1) goto 4300
        do 2200 i=1,n
        do 2100 j=1,n

        u(j,i)=u(j,i)*2*done/(n-1)
c
        if (j .eq. 1)  u(j,i)=u(j,i)/2
        if (j .eq. n)  u(j,i)=u(j,i)/2
c
        if (i .eq. 1)  u(j,i)=u(j,i)/2
        if (i .eq. n)  u(j,i)=u(j,i)/2
 2100 continue
 2200 continue
c 
c        finally, construct the matrix v, converting the values at the
c        chebychev nodes into the coefficients of the chebychev
c        expansion
c 

        dd=n-1
        dd=dd/2
        do 4000 i=1,n
        do 3800 j=1,n
        v(j,i)=u(i,j)*dd
c
        if (j .eq. 1)  v(j,i)=v(j,i)*2
        if (j .eq. n)  v(j,i)=v(j,i)*2
c
        if (i .eq. 1)  v(j,i)=v(j,i)*2
        if (i .eq. n)  v(j,i)=v(j,i)*2
 3800 continue
 4000 continue
 4300 continue
c
c
        return
        end
c
c
c
c
c
        subroutine chebinmt_pract(n,ainte,adiff,x,whts,
     1      itype,w)
        implicit real *8 (a-h,o-z)
        save
        dimension ainte(1),w(1),x(1),whts(1),adiff(1)
c 
c        for the user-specified n, this subroutine constructs
c        the matrices of spectral indefinite integration and/or
c        spectral differentiation on the n PRACTICAL Chebychev 
c        nodes on the interval [-1,1]. Actually, this is only a
c        memory management routine. All the actual work is done
c        by the subroutine legeinm0 (see)
c 
c                           input parameters:
c 
c  n - the number of Chebychev nodes on the interval [-1,1]
c  itype - the type of the calculation to be performed
c          EXPLANATION:
c       itype=1 means that only the matrix ainte will
c               be constructed
c       itype=2 means that only the matrix adiff will
c               be constructed
c       itype=3 means that both matrices ainte and adiff
c               will be constructed
c 
c                           output paramaters:
c 
c  ainte - the matrix of spectral indefinite integration on
c          the Chebychev nodes
c  adiff - the matrix of spectral differentiation on
c          the Chebychev nodes
c  x - the n Chebychev nodes on the intervl [-1,1]
c  whts - the n Chebychev weights on the interval [-1,1]
c                           work arrays:
c 
c  w - must be 3* n**2 + 2*n +50 *8 locations long
c 
c        . . . allocate memory for the construction of the integrating
c              matrix
c 
        ipolin=1
        lpolin=n+5
c 
        ipolout=ipolin+lpolin
        lpolout=n+5
c 
        iu=ipolout+lpolout
        lu=n**2+1
c 
        iv=iu+lu
        lv=n**2+1
c 
        iw=iv+lv
        lw=n**2+1
c 
        ltot=iw+lw
c 
c        construct the integrating matrix
c 
        call chebinm0_pract(n,ainte,adiff,w(ipolin),w(ipolout),
     1      x,whts,w(iu),w(iv),w(iw),itype,endinter)
c 
        return
        end
c 
c 
c 
c 
c 
        subroutine chebinm0_pract(n,ainte,adiff,polin,polout,
     1      x,whts,u,v,w,itype,endinter)
        implicit real *8 (a-h,o-z)
        save
        dimension ainte(n,n),u(n,n),v(n,n),w(n,n),
     1      endinter(1),x(n),whts(n),polin(n),polout(n),
     2      adiff(n,n)
c 
c        for the user-specified n, this subroutine constructs
c        the matrices of spectral indefinite integration and/or
c        spectral differentiation on the n PRACTICAL Chebychev 
c        nodes on the interval [-1,1]
c 
c                           input parameters:
c 
c  n - the number of nodes on the interval [-1,1]
c  itype - the type of the calculation to be performed
c          EXPLANATION:
c       itype=1 means that only the matrix ainte will
c               be constructed
c       itype=2 means that only the matrix adiff will
c               be constructed
c       itype=3 means that both matrices ainte and adiff
c               will be constructed
c 
c                           output paramaters:
c 
c  ainte - the matrix of spectral indefinite integration on
c          the PRACTICAL Chebychev nodes
c  adiff - the matrix of spectral differentiation on
c          the PRACTICAL Chebychev nodes
c  x - the n PRACTICAL Chebychev nodes on the intervl [-1,1]
c  whts - the n PRACTICAL Chebychev weights on the interval [-1,1]
c 
c                           work arrays:
c 
c  polin, polout - must be n+3 real *8 locations each
c 
c  u, v, w - must be n**2+1 real *8 locations each
c 
c        . . . construct the matrices of the forward and inverse
c              Chebychev transforms
c 
        itype2=2
        call chebexps_pract(itype2,n,x,u,v,whts)
c 
c        if the user so requested, construct the matrix converting 
c        the values of a function into the values of the indefinite 
c        integral of that function
c 
        if(itype. eq. 2) goto 2000
c 
        do 1600 i=1,n
c 
        do 1200 j=1,n+3
        polin(j)=0
 1200 continue
c 
        polin(i)=1
        call chebinte(polin,n+3,polout)
c 
        do 1400 j=1,n
cccc        ainte(i,j)=polout(j)
        ainte(j,i)=polout(j)
 1400 continue
c 
 1600 continue
c 
c        multiply the three, obtaining the integrating matrix
c 
        call cheb_matmul(ainte,u,w,n)
        call cheb_matmul(v,w,ainte,n)
 2000 continue
c 
c        if the user so requested, construct the matrix converting 
c        the values of a function into the values of the derivative 
c        of that function
c 
        if(itype. eq. 1) goto 3000
c 
        do 2600 i=1,n
c 
        do 2200 j=1,n+3
        polin(j)=0
 2200 continue
c 
        polin(i)=1
        call chebdiff(polin,n+1,polout)
c 
        do 2400 j=1,n
        adiff(j,i)=polout(j)
 2400 continue
c 
 2600 continue
c 
c        multiply the three, obtaining the differentiating matrix
c 
        call cheb_matmul(adiff,u,w,n)
        call cheb_matmul(v,w,adiff,n)
 3000 continue
c 
        return
        end
