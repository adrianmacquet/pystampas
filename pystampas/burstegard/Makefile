# standard compile options for the c++ executable
FLAGS = -fPIC

# the python interface through swig
PYTHONI = -I/home/amacquet/anaconda3/include/python3.7m
PYTHONL = -Xlinker -export-dynamic

# default super-target
all: 
	g++ -fPIC -c burstegard.cpp -o burstegard.o
	swig -c++ -python -o burstegard_wrap.cxx burstegard.i 
	g++ $(FLAGS) $(PYTHONI) -c burstegard_wrap.cxx -o burstegard_wrap.o
	g++ $(PYTHONL) $(LIBFLAGS) -shared burstegard.o burstegard_wrap.o -o _burstegard.so
