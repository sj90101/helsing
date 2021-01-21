# mwrapdemo makefile for interfacing to a Fortran library
# Barnett 7/30/15
# System-dependent settings for makefiles.
# If you want to alter these settings, copy this file to make.inc, and
# edit any locations of utilities, before running make.
# Barnett 8/3/15

# Change these if you want to use different compilers:

CC = gcc
FC = gfortran

# Change this to location of MATLAB's command line mex executable:
# (For a Mac system, this is something of the form
#  /Applications/MATLAB_R2014a.app/bin/mex )
# For Mac if you want to bypass mex as the compiler, see */makefile.nomex

MEX = mex

# Change this to location of your MWrap executable if you don't want to use
# the shipped version. This is either an absolute path, or a path relative to
# each of the four demo subdirectories:

MWRAP = ./mwrap

# This is the task run if "make" is done with no arguments ("mexfile" is not
# a file, just a name for a compilation task given below):
default: mexfile

# How to compile your library function: (-fPIC is needed for linking to MEX)
lib.o: abramm1.f makefile
	$(FC) -c -fPIC -O3 -funroll-loops -march=native -std=legacy abramm1.f

# Tell mwrap to make the interface and the name of the final MEX file:
# Note: -c99complex assumes usual Fortran complex numbers (see MWrap docs)
gateway.c: abramm1.mw makefile
	$(MWRAP) -c99complex -mex gateway -mb -list abramm1.mw
	$(MWRAP) -c99complex -mex gateway -c gateway.c abramm1.mw

# How to make MATLAB/MEX compile the interface (whatever libs needed):
mexfile: gateway.c abramm1.o makefile
	$(MEX) gateway.c abramm1.o -largeArrayDims -lgfortran -lm

# Remove the MEX interface, MATLAB caller, and MEX file:
clean:
	rm -f gateway.c *.o *.mex* *~
