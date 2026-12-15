#Makefile to compile with modules

delivery: math.o read_file.o delivery.o
			gfortran -o delivery.exe math.o read_file.o delivery.o

delivery.o: delivery.f90 read_file.o math.o
			gfortran -c delivery.f90

read_file.o:	read_file.f90 math.o
			gfortran -c read_file.f90
math.o:  math.f90
		  gfortran -c math.f90

clean:
			rm  *.o  *.mod  *.exe


