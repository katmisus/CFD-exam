CXX      = g++
CXXFLAGS = -std=c++17 -O2

GMSH_INC = /home/katmi/gmsh/include
GMSH_LIB = /home/katmi/gmsh/lib

TARGET  = geom
SRCS    = main.cpp geometry.cpp

$(TARGET): $(SRCS)
	mkdir -p MeshGeometry
	$(CXX) $(CXXFLAGS) -I$(GMSH_INC) -L$(GMSH_LIB) -Wl,-rpath,$(GMSH_LIB) \
		$(SRCS) -o $(TARGET) -lgmsh

clean:
	rm -f $(TARGET)
	rm -f MeshGeometry/cylinder.msh