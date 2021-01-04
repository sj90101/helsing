PROJECT = int2
FC = gfortran -freal-8-real-16 -c -w
#FC = gfortran -c -w
FFLAGS = -O2
FLINK = gfortran -w -o $(PROJECT)

SRC = ../src

.PHONY: all clean list


SOURCES = testabram.f \
  $(SRC)/quaevol.f \
  $(SRC)/prini_new.f \
  $(SRC)/legeexps.f \
  $(SRC)/mvecsvd.f \
  $(SRC)/qrsolve.f \
  $(SRC)/orthom.f \
  $(SRC)/svbld.f \
  $(SRC)/svcmb.f \
  $(SRC)/manincon.f \
  $(SRC)/quaplot_new.f \
  $(SRC)/invsing_bidiag_vects.f \
  $(SRC)/nrleastsq.f \
  $(SRC)/qleigen_trid.f \
  $(SRC)/svdpivot.f \
  $(SRC)/chebexps.f \
  $(SRC)/chebexps_pract.f \
  abramm1quad.f



OBJECTS = $(patsubst %.f,%.o,$(patsubst %.f90,%.o,$(SOURCES)))
#

%.o : %.f
	$(FC) $(FFLAGS) $< -o $@

%.o : %.f90
	$(FC) $(FFLAGS) $< -o $@

all: $(OBJECTS)
	rm -f $(PROJECT)
	$(FLINK) $(OBJECTS) $(FEND)
	./$(PROJECT)

clean:
	rm -f $(OBJECTS)
	rm -f $(PROJECT)

list: $(SOURCES)
	$(warning Requires:  $^)
