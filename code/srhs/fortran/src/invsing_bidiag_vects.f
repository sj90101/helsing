c
c
c
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c        This is the end of the debugging code, and the beginning of the
c        SVD code proper
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
c        This file has two user-callable subroutines (or rather, 
c        entries): invsing_bidiag_vects and  invsing_bidiag_getinfo. 
c        The first of the two constructs the SVD of a lower real 
c        bidiagonal matrix via a somewhat detailed implementation
c        of the inverse power method. The second (if called after
c        the first) returns to the user the total number of inverse
c        power iterations and the number of orthogonalizations 
c        performed by the scheme in the process of constructing 
c        the SVD.
c        
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c
        subroutine invsing_bidiag_vects(ier,nn,da,suba,
     1      rlams,u,v,w)
        implicit real *8 (a-h,o-z)
        save
        real *8 da(1),suba(1),rlams(1),u(nn,1),v(nn,1),w(1)
c
c        This subroutine constructs the SVD of a lower real 
c        bidiagonal matrix. Given an input matrix A, the 
c        subroutine produces the matrices U, D, V, such that
c
c               A = U D V^*;
c
c        Needless to say, only the diagonal elements of D 
c        are returned. The subroutine uses a simple and 
c        effective version of the inverse power method. In 
c        most cases, the cost is of the order N^2 operations, 
c        with a largish coefficient.
c
c                Input parameters:
c
c  nn - the dimensionality of the matrix
c  da - the diagonal of the matrix to be SWD'ed
c  suba - the subdiagonal of the matrix to be SWD'ed
c
c                Output parameters:
c
c  ier - error return code:
c      ier=0 means normal return
c      ier=16 means that the scheme failed to converge at some point.
c        This is a whorrible error; it has never been observed, and is 
c        not expected. If it has happened, it is most likely a result 
c        of a bug. The author encourages the user to assume that it is 
c        HIS bug, as opposed to the author's. An exceeded array would
c        be the most likely explanation.
c        
c  u -left singular vectors of the input matrix A
c  rlams - the n singular values of the matrix A
c  v - right singular vectors of the matrix A
c
c                 Work array:
c
c  w - must be at least 46*nn+100 real *8 elements long
c
c       . . . allocate memory
c
        ier=0
        n=nn*2
c
        isubb=1
        lsubb=nn*2+2
c
        icda=isubb+lsubb
        lcda=n+2
        lcda=lcda*2
c
        iww=icda+lcda        
        lww=4*n+10
        lww=lww*2
c
        iww2=iww+lww
        lww2=4*n+10
        lww2=lww2*2
c
        icxs0=iww2+lww2
        lcxs0=n+2  
        lcxs0=lcxs0*2    
c
        icys=icxs0+lcxs0
        lcys=n+2
        lcys=lcys*2
c
        ii=0
        do 1200 i=1,nn-1
c
        ii=ii+1
        w(ii)=da(i)
        ii=ii+1
        w(ii)=suba(i)
 1200 continue
c
        w(2*nn-1)=da(nn)
c
        call invsing_bidiag_vects0(ier,n,w,
     1      w(icda),w(icxs0),w(icys),w(iww),w(iww2),
     2      rlams,u,v)
c
        do 1600 i=1,n/2
c
        if(rlams(i) .gt. 0) goto 1600
c
        rlams(i)=-rlams(i)
c
        do 1500 j=1,n/2
c
         u(j,i)=-u(j,i)
 1500 continue
c
 1600 continue
c
c        reorder the obtained eigenvalues and eigenvectors
c
        iw=1
        lw=n+2
c
        iinds=iw+lw
        linds=n+2
c
        iinds2=iinds+linds
c
        call invsing_bidiag_bubble(rlams,n,n/2,w(iw),w(iinds),
     1      w(iinds2),u,v)
c
        d=2
        d=sqrt(d)
c
        do 2400 i=1,n/2
        do 2200 j=1,n/2
c
        u(j,i)=u(j,i)*d        
        v(j,i)=v(j,i)*d        
 2200 continue
 2400 continue
c
        return
        end
c
c
c
c
c
        subroutine invsing_bidiag_vects0(ier,n,suba,
     1      cda,cxs0,cys,ww,ww2,rlams,u,v)
        implicit real *8 (a-h,o-z)
        save
        real *8 suba(1),arrsmall(6),rlams(1),
     1      u(n/2,n/2),v(n/2,n/2)
        complex *16 cda(1),ima,ww(1),cxs0(1),cd,cys(1),ww2(1)
        data ima/(0.0d0,1.0d0)/
c
c       set the machine epsilon
c
        call invsing_bidiag_mach_zero(zero_mach)
c
        d=0
        do 1100 i=1,n-1
        d=d+suba(i)**2
 1100 continue
c
        dnorm=sqrt(d)
        eps=sqrt(zero_mach*d)/10 /10
        eps2=zero_mach*dnorm/10
        eps2=zero_mach*dnorm*10
        delta=zero_mach*dnorm*100 
        delta=zero_mach*100  /10  *10*10
c
c        construct a random vector
c
        call invsing_bidiag_rand(N*2,cxs0)    
c
c       one eigenvalue after another, use inverse power
c       to find them all
c
        ic=0
c
        niter_tot=0
        nort=0
        do 3000 k=1,n/2
c
        ic=ic+1
        if(ic .eq. 100) then
            call prinf('k=*',k,1)
            ic=0
        endif
c
        ifall=0
c
        do 2050 ijk=1,5
c
        ifout=-3
        ifout2=1
c
        if(ijk .ne. 1) call prinf('ijk=*',ijk,1)
c
        if(ijk .ne. 1) call invsing_bidiag_rand(N*2,cxs0)    
        call invsing_bidiag_copy(cxs0,cys,n*2)
c
        call invsing_bidiag_rand(5,arrsmall)    
        clam=dnorm*arrsmall(5)
        do 2000 i=1,200
c
        niter=i
        if(abs(clam) .lt. dnorm*1.0d-40) clam=dnorm*1.0d-40
c
        imax=i
c        
        do 1200 j=1,n
c
        cda(j)=ima*delta*clam-clam 
 1200 continue
c
        call invsing_bidiag_comp_fact(cda,suba,n,ww)
c
        do 1300 j=1,n*4+8
c
        ww2(j)=conjg(ww(j))
 1300 continue
c
c       orthogonalize the vector cys to appropriately chosen
c       previously obtained vectors
c
        if( ( (ifout .eq. 2) .or. (ifout2 .eq. 2)) .and. (k .ne. 1) )
     1      call invsing_bidiag_all_orthog(n,k-1,rlams,cys,
     2      clam,dnorm,ifout,ifall,u,v,nort)
c
        call invsing_bidiag_comp_solv(cys,n,ww)
c
        if(k .ne. 1) call invsing_bidiag_all_orthog(n,k-1,rlams,cys,
     1      clam,dnorm,ifout,ifall,u,v,nort)
c
        call invsing_bidiag_comp_solv(cys,n,ww2)
c
        if(k .ne. 1) call invsing_bidiag_all_orthog(n,k-1,rlams,cys,
     1      clam,dnorm,ifout,ifall,u,v,nort)
 
        call invsing_bidiag_kill_ima(cys,n)
c
        call invsing_bidiag_correct_norm(cys,n)
c
c       find the largest element of cys and normalize
c
        dm=0
        do 1400 j=1,n
c
        d=cys(j)*conjg(cys(j))
        if(d .lt. dm) goto 1400
c
        dm=d
        jmax=j
 1400 continue
c
        cd=1/cys(jmax)
        do 1600 j=1,n
c
        cys(j)=cys(j)*cd
 1600 continue
c
        clamold=clam
c
        j=jmax
        if( (j .ne. 1) .and. (j .ne. n) )
     1      clam=cys(j-1)*suba(j-1)+suba(j)*cys(j+1)
c
        if(j .eq. 1) clam=suba(1)*cys(2)
        if(j .eq. n) clam=suba(n-1)*cys(n-1)
c
        diff=abs(clam-clamold)
        if(diff .lt. eps) ifout=ifout+1
        if(diff .lt. eps2) ifout2=ifout2+1
c
        if(ifout .eq. 3) goto 2100
        if(ifout2 .eq. 3) goto 2100
        if(diff .lt. eps*1.0d-40) goto 2100
 2000 continue
c
        ifall=1
c
 2050 continue
c
        ier=16
c
 2100 continue
c
        niter_tot=niter_tot+niter
        rlams(k)=clam
c
        ifall=0    
c
c       normalize cys properly and store it
c
        dd=0
        ii=0
        do 2600 i=1,n/2
c
        ii=ii+1
        d=cys(ii)
        dd=dd+d**2
        u(i,k)=d
c
        ii=ii+1
        d=cys(ii)
        dd=dd+d**2
        v(i,k)=d
 2600 continue
c
        dd=1/sqrt(dd)
        do 2650 i=1,n/2
c
        u(i,k)=u(i,k)*dd
        v(i,k)=v(i,k)*dd
 2650 continue
c
        call invsing_bidiag_crscapro7(cxs0,u(1,k),v(1,k),cd,n)
c
        ii=0
        do 2700 i=1,n/2
c
        ii=ii+1
        cxs0(ii)=cxs0(ii)-cd*u(i,k)
        ii=ii+1
        cxs0(ii)=cxs0(ii)-cd*v(i,k)
 2700 continue
c
        call invsing_bidiag_crscapro37(cxs0,u(1,k),v(1,k),cd,n)
c
        ii=0
        do 2900 i=1,n/2
c
        ii=ii+1
        cxs0(ii)=cxs0(ii)+cd*u(i,k)
        ii=ii+1
        cxs0(ii)=cxs0(ii)-cd*v(i,k)
 2900 continue
c
 3000 continue
c
        return
c
c
c
c
        entry invsing_bidiag_getinfo(nort7,niter_tot7)
        nort7=nort
        niter_tot7=niter_tot
c
        return      
        end
c 
c 
c 
c 
c 
        subroutine invsing_bidiag_crscapro37(x,y,z,d,n)
        implicit complex *16 (a-h,o-z)
        save
        dimension x(n)
        real *8 y(1),z(1)
c 
        d=0
        ii=0
        do 2000 i=1,n,2
        ii=ii+1
        d=d-x(i)*y(ii)
        d=d+x(i+1)*z(ii)
 2000 continue
        return
        end

c 
c 
c 
c 
c 
        subroutine invsing_bidiag_crscapro7(x,y,z,d,n)
        implicit complex *16 (a-h,o-z)
        save
        dimension x(n)
        real *8 y(1),z(1)
c 
        d=0
        ii=0
        do 2000 i=1,n,2
        ii=ii+1
        d=d+x(i)*y(ii)
        d=d+x(i+1)*z(ii)
 2000 continue
        return
        end

c 
c 
c 
c 
c 
        subroutine invsing_bidiag_kill_ima(cys,n)
        implicit real *8 (a-h,o-z)
        save
        complex *16 cys(1)
c
        do 1200 i=1,n
c
        d=cys(i)
        cys(i)=d
 1200 continue
c
        return
        end
c 
c 
c 
c 
c 
        subroutine invsing_bidiag_correct_norm(cys,n)
        implicit real *8 (a-h,o-z)
        save
        complex *16 cys(1)
c
        d1=0
        d2=0
c
        i1=0
        i2=-1
        do 1200 i=1,n/2
c
        i1=i1+2
        i2=i2+2
c
        d=cys(i1)
        d1=d1+d**2
        d=cys(i2)
        d2=d2+d**2
 1200 continue
c
        d1=1/sqrt(d1)
        d2=1/sqrt(d2)
c
        i1=0
        i2=-1
        do 1400 i=1,n/2
c
        i1=i1+2
        i2=i2+2
c
        cys(i1)=cys(i1)*d1       
        cys(i2)=cys(i2)*d2       
 1400 continue
c
        return
        end
c 
c 
c 
c 
c 
        subroutine invsing_bidiag_all_orthog
     1      (n,k,rlams,f,clam,dnorm,ifout,ifall,u,v,nort)
        implicit real *8 (a-h,o-z)
        save
        dimension rlams(1),u(n/2,n/2),v(n/2,n/2)
        complex *16 f(1),cd
c
        ddd=dnorm/100000
        if(ifout .eq. 2) ddd=dnorm/1000

        ddd=dnorm/100000 /2 
        if(ifout .eq. 2) ddd=dnorm/1000 /2
c
        if(ifall .eq. 1) ddd=1.0d60
c
        do 2000 i=1,k
c
        d=abs(clam-rlams(i))
        if(d .gt. ddd) goto 1500
c
        nort=nort+1
c
        call invsing_bidiag_crscapro7(f,u(1,i),v(1,i),cd,n)
c
        ii=0
        do 1300 j=1,n/2
c
        ii=ii+1
        f(ii)=f(ii)-cd*u(j,i)
        ii=ii+1
        f(ii)=f(ii)-cd*v(j,i)
 1300 continue
c
        nort=nort+1
 1500 continue
c
        d=abs(clam+rlams(i))
        if(d .gt. ddd) goto 2000
c
        call invsing_bidiag_crscapro37(f,u(1,i),v(1,i),cd,n)
c
        ii=0
        do 1700 j=1,n/2
c
        ii=ii+1
        f(ii)=f(ii)+cd*u(j,i)
        ii=ii+1
        f(ii)=f(ii)-cd*v(j,i)
 1700 continue
c
 2000 continue
c
        return
c
c
c
c
        entry invsing_bidiag_all_orthog_nort2(nort7)
        nort7=nort77
        return        
        end
c
c 
c 
c 
c 
        subroutine invsing_bidiag_comp_fact(da,suba,n,ww)
        implicit complex *16 (a-h,o-z)
        save
        complex *16 ww(1),da(1)
        real *8 suba(1)
c 
c        allocate memory
c
        i0=0
c
        iu=1
        lu=n+2
c
        iv=iu+lu
        lv=n+2
c
        iw=iv+lv
        lw=n+2
c
        ia=iw+lw
        la=n+2
c
        call invsing_bidiag_copy(da,ww(ia),n*2)
c
        call invsing_bidiag_comp_fact0(ww(ia),suba,suba(i0),n,
     1      ww(iu),ww(iv),ww(iw) )
c
        return
c
c
c
c
        entry invsing_bidiag_comp_solv(rhs,n,ww)
c
        iu=1
        lu=n+2
c
        iv=iu+lu
        lv=n+2
c
        iw=iv+lv
        lw=n+2
c
        call invsing_bidiag_comp_solv0(ww(iu),ww(iv),ww(iw),n,rhs)
        return
        end
c 
c 
c 
c 
c 
        subroutine invsing_bidiag_comp_fact0(a,b,c,n,u,v,w)
        implicit complex *16 (a-h,o-z)
        save
        complex *16 a(1),u(1),v(1),w(1),rhs(1),d
        real *8 b(1),c(1)
c 
c        eliminate down
c 
        done=1
        w(1)=done/a(1)        
        do 1200 i=1,n-1
        d=c(i+1)*w(i)
        a(i+1)=a(i+1)-b(i)*d
        u(i)=d
        w(i+1)=done/a(i+1)
 1200 continue
c 
c        eliminate up
c 
        do 1400 i=n,2,-1
        v(i)=b(i-1)*w(i)
 1400 continue
c 
        return
c 
c 
c 
c 
        entry invsing_bidiag_comp_solv0(u,v,w,n,rhs)
c 
c        eliminate down
c 
        do 2400 i=1,n-1
        rhs(i+1)=rhs(i+1)-u(i)*rhs(i)
 2400 continue
c 
c        eliminate up
c 
        do 2600 i=n,2,-1
        rhs(i-1)=rhs(i-1)-rhs(i)*v(i) 
 2600 continue
c
c       scale
c 
        do 2800 i=1,n
        rhs(i)=rhs(i)*w(i)
 2800 continue
        return
        end
c
c
c
c
c
        SUBROUTINE invsing_bidiag_rand(N,Y)
        IMPLICIT REAL *8 (A-H,O-Z)
        save
        DIMENSION Y(1)
        DATA IFCALL /0/
c
        IF (IFCALL. EQ. 1) GOTO  1200
C
C       GENERATE PSEUDO-RANDOM NUMBERS
C
        lambda=13
        mu=1
        ip=2**20
        d=1.0d0/ip
        half=0.5d0
c
        ifcall=1
 1200 continue
c
        DO 1400 I=1,N
        M1=M*LAMBDA +MU
        J=M1/IP
        M=M1-J*IP
        Y(I)=M*D-half
 1400 CONTINUE
        RETURN
        end
c
c
c
c
c
        subroutine invsing_bidiag_copy(a,b,n)
        implicit real *8 (a-h,o-z)
        dimension a(1),b(1)
c
        do 1200 i=1,n
        b(i)=a(i)
 1200 continue
c
        return
        end
c
c
c
c
c
        subroutine invsing_bidiag_bubble(s,n,m,w,inds,inds2,u,v)
        implicit real *8 (a-h,o-z)
        dimension s(1),inds(1),w(1),inds2(1),u(n/2,1),v(n/2,1)
c
c       bubble the eigenvalues
c
        do 1100 i=1,m
c
        inds(i)=i
 1100 continue
c
        do 1400 i=1,m-1
        do 1200 j=1,m-i
        if(s(j+1) .lt. s(j)) goto 1200
c
        d=s(j)
        s(j)=s(j+1)
        s(j+1)=d
c
        jj=inds(j)
        inds(j)=inds(j+1)
        inds(j+1)=jj
c
 1200 continue
 1400 continue
c
c        now, reorder vectors
c
        do 1800 i=1,m
c
       j=inds(i)
       inds2(j)=i
 1800 continue
c
        do 2600 ijk=1,1000000
c
        ifmoved=0
c
        do 2400 i=1,m-1
c
        j=inds2(i)
        if(j .eq. i) goto 2400
c
        ifmoved=1
c
        call invsing_bidiag_copy(u(1,i),w,n/2)
        call invsing_bidiag_copy(u(1,j),u(1,i),n/2)
        call invsing_bidiag_copy(w,u(1,j),n/2)
c
        call invsing_bidiag_copy(v(1,i),w,n/2)
        call invsing_bidiag_copy(v(1,j),v(1,i),n/2)
        call invsing_bidiag_copy(w,v(1,j),n/2)
c
        ii=inds2(i)
        inds2(i)=inds2(j)
        inds2(j)=ii
 2400 continue
c
        if(ifmoved .eq. 0) goto 2800
c
 2600 continue
c
 2800 continue
c
        return
        end
c 
c 
c 
c 
c 
        subroutine invsing_bidiag_mach_zero(zero_mach)
        implicit real *8 (a-h,o-z)
        save
c
        zero_mach=100       
c
        d1=1.1
        d3=1.1
        d=1.11
        do 1200 i=1,1000
c
        d=d/2
        d2=d1+d
        call invsing_bidiag_mach_zero0(d2,d3,d4)
c
        if(d4 .eq. 0) goto 1400
c
 1200 continue
 1400 continue
c
        zero_mach=d
        return
        end
c 
c 
c 
c 
c 
        subroutine invsing_bidiag_mach_zero0(a,b,c)
        implicit real *8 (a-h,o-z)
        save
c
        c=b-a
        return
        end
