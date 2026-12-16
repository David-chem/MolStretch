#Makefile to compile with modules

delivery: math.o leer.o tras_rot.o modify.o delivery.o
			gfortran -o delivery.exe modify.o math.o tras_rot.o leer.o delivery.o

delivery.o: delivery.f90 leer.o tras_rot.o math.o modify.o
			gfortran -c delivery.f90

leer.o: leer.f90 modify.o math.o
		  gfortran -c leer.f90

tras_rot.o:	tras_rot.f90 math.o
			gfortran -c tras_rot.f90

math.o:  math.f90
		  gfortran -c math.f90

modify.o: modify.f90 math.o
		  gfortran -c modify.f90

clean:
			rm  *.o  *.mod  *.exe


