#include <gmsh.h>
#include "geometry.hpp"

int main() {
    gmsh::initialize();

    geom::BuildCylinder();

    gmsh::model::mesh::generate(2);
    gmsh::option::setNumber("Mesh.Algorithm", 5);
    gmsh::option::setNumber("Mesh.MshFileVersion", 2.2);

    // gmsh::model::mesh::generate(2);

    gmsh::write("../Meshes/cylinder.msh");

    gmsh::finalize();

    return 0;
}