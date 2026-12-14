#Makefile to compile with modules

delivery: read_file.o delivery.o
			gfortran -o delivery.exe read_file.o delivery.o

delivery.o: delivery.f90 read_file.o
			gfortran -c delivery.f90

read_file.o:	read_file.f90
			gfortran -c read_file.f90


clean:
			rm  *.o  *.mod  *.exe


