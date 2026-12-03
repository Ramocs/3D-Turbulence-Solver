# ===============================================================================================================
# compiler

FC	= gfortran

# ===============================================================================================================
# flags

OPT 	:=  -O3 #-O0 -g #-O3
DBG 	:= -pedantic #-O0 -g -pedantic -fbounds-check -Wextra -Wall -ffpe-trap=invalid,zero,denormal,overflow,underflow

# ===============================================================================================================
# targets

TRG 	= ../SmallSolver.exe
OBJ 	= bcs.o common.o io.o main.o param.o poisson.o rhs.o rk.o

# ===============================================================================================================

FFL 	:= $(OPT) $(DBG)

all: $(OBJ)
	$(FC) $(FFL) $(OBJ) -o $(TRG)

clean:
	rm -rf *.o *.mod ../*dSYM $(TRG)

# ===============================================================================================================
# dependencies

bcs.o: bcs.f90 common.o param.o 
	$(FC) $(FFL) -cpp -c $<

common.o: common.f90 param.o 
	$(FC) $(FFL) -cpp -c $<

io.o: io.f90 common.o param.o 
	$(FC) $(FFL) -cpp -c $<

main.o: main.f90 bcs.o common.o io.o rk.o param.o poisson.o
	$(FC) $(FFL) -cpp -c $<

param.o: param.f90 
	$(FC) $(FFL) -cpp -c $<

poisson.o: poisson.f90 bcs.o common.o param.o
	$(FC) $(FFL) -cpp -c $<

rhs.o: rhs.f90 bcs.o common.o param.o
	$(FC) $(FFL) -cpp -c $<

rk.o: rk.f90 bcs.o common.o param.o poisson.o rhs.o
	$(FC) $(FFL) -cpp -c $<


# ===============================================================================================================

