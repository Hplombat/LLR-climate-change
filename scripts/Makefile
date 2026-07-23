# Variables
FC = gfortran                 # Fortran compiler
FLAGS = -O3                   # Optimization flag
TARGET =  EarthUs #Climch #EarthTiedeU.f #EarthTideUOld #EarthUs ReImK2              # Name of the output executable
SRC =  EarthUs.f  #  ReImK2.f #ClimCh.f #EarthTideU.f # EarthUs.f         # Source file(s)

#TARGET =  EarthUs              # Name of the output executable
#SRC =  EarthUs.f 
# Build target
$(TARGET): $(SRC)
	$(FC) $(FLAGS) -o $(TARGET) $(SRC)

# Clean target
clean:
	rm -f $(TARGET)
