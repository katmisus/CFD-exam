#include <gmsh.h>
#include "geometry.hpp"

namespace geom {

void BuildCylinder() {
    double Lx = 50.0, Ly = 40.0;
    double cx = 20.0, cy = Ly/2, R = 1.0;
    double h_wall = 0.035, h_far = 0.5;

    gmsh::model::add("cylinder_channel");

    // ── точки ─────────────────────────────
    gmsh::model::geo::addPoint(0,0,0,h_far,1);
    gmsh::model::geo::addPoint(Lx,0,0,h_far,2);
    gmsh::model::geo::addPoint(Lx,Ly,0,h_far,3);
    gmsh::model::geo::addPoint(0,Ly,0,h_far,4);

    gmsh::model::geo::addPoint(cx,cy,0,h_wall,5);
    gmsh::model::geo::addPoint(cx+R,cy,0,h_wall,6);
    gmsh::model::geo::addPoint(cx,cy+R,0,h_wall,7);
    gmsh::model::geo::addPoint(cx-R,cy,0,h_wall,8);
    gmsh::model::geo::addPoint(cx,cy-R,0,h_wall,9);

    // ── линии ─────────────────────────────
    gmsh::model::geo::addLine(1,2,1);
    gmsh::model::geo::addLine(2,3,2);
    gmsh::model::geo::addLine(3,4,3);
    gmsh::model::geo::addLine(4,1,4);

    // ── цилиндр ───────────────────────────
    gmsh::model::geo::addCircleArc(6,5,7,5);
    gmsh::model::geo::addCircleArc(7,5,8,6);
    gmsh::model::geo::addCircleArc(8,5,9,7);
    gmsh::model::geo::addCircleArc(9,5,6,8);

    // ── поверхность ───────────────────────
    gmsh::model::geo::addCurveLoop({1,2,3,4},1);
    gmsh::model::geo::addCurveLoop({5,6,7,8},2);
    gmsh::model::geo::addPlaneSurface({1,2},1);

    gmsh::model::geo::synchronize();

    // ── физические группы ─────────────────
    gmsh::model::addPhysicalGroup(1,{4},10);
    gmsh::model::setPhysicalName(1,10,"inflow");

    gmsh::model::addPhysicalGroup(1,{1,2,3},11);
    gmsh::model::setPhysicalName(1,11,"outflow");

    gmsh::model::addPhysicalGroup(1,{5,6,7,8},12);
    gmsh::model::setPhysicalName(1,12,"wall");

    gmsh::model::addPhysicalGroup(2,{1},1);
    gmsh::model::setPhysicalName(2,1,"fluid");

    // ── поле сгущения ─────────────────────
    int f1 = gmsh::model::mesh::field::add("Distance");
    gmsh::model::mesh::field::setNumbers(f1,"CurvesList",{5,6,7,8});
    gmsh::model::mesh::field::setNumber(f1,"Sampling",200);

    int f2 = gmsh::model::mesh::field::add("Threshold");
    gmsh::model::mesh::field::setNumber(f2,"InField",f1);
    gmsh::model::mesh::field::setNumber(f2,"SizeMin",h_wall);
    gmsh::model::mesh::field::setNumber(f2,"SizeMax",h_far);
    gmsh::model::mesh::field::setNumber(f2,"DistMin",0);
    gmsh::model::mesh::field::setNumber(f2,"DistMax",10.0);

    gmsh::model::mesh::field::setAsBackgroundMesh(f2);
}

void BuildStep_unstruct() {

    //
    //  y=Ly:  (1)──────────────────────────(2)
    //          |                           |
    //  y=sh:   |           (5)────────────(6)
    //          |            |           
    //  y=0:   (4)──────────(3)
    //         x=0         x=bx         x=Lx

    const double Lx     = 3.0;
    const double Ly     = 1.0;
    const double sx     = 1.2;
    const double sh     = 0.2;
    const double bx     = Lx - sx;
    const double h_far  = 0.04;
    const double h_step = 0.01;

    gmsh::model::add("step_unstructured");

    // ── Точки ───────────────────────────────
    gmsh::model::geo::addPoint(0,Ly,0,h_far,1);  // левый верх
    gmsh::model::geo::addPoint(Lx,Ly,0,h_far,2);  // правый верх
    gmsh::model::geo::addPoint(Lx,sh,0,h_far,3);  // правый низ (на уровне уступа)
    gmsh::model::geo::addPoint(bx,sh,0,h_step,4);  // острый угол уступа
    gmsh::model::geo::addPoint(bx,0,0,h_step,5);  // нижний угол уступа
    gmsh::model::geo::addPoint(0,0,0,h_far,6);  // левый низ

    // ── Линии ────────────────────────────────
    gmsh::model::geo::addLine(1, 2, 1);  // потолок
    gmsh::model::geo::addLine(2, 3, 2);  // правая стенка (outflow)
    gmsh::model::geo::addLine(3, 4, 3);  // пол правее уступа (на высоте sh)
    gmsh::model::geo::addLine(4, 5, 4);  // вертикаль уступа
    gmsh::model::geo::addLine(5, 6, 5);  // пол левее уступа (y=0)
    gmsh::model::geo::addLine(6, 1, 6);  // левая стенка (inflow)

    // ── Поверхность ───────────────────────────
    gmsh::model::geo::addCurveLoop({1, 2, 3, 4, 5, 6}, 1);
    gmsh::model::geo::addPlaneSurface({1}, 1);

    gmsh::model::geo::synchronize();

    // ── Физические группы ─────────────────────
    gmsh::model::addPhysicalGroup(1, {6}, 10);
    gmsh::model::setPhysicalName (1, 10, "inflow");

    gmsh::model::addPhysicalGroup(1, {2}, 11);
    gmsh::model::setPhysicalName (1, 11, "outflow");

    gmsh::model::addPhysicalGroup(1, {1, 3, 4, 5}, 12);
    gmsh::model::setPhysicalName (1, 12, "wall");

    gmsh::model::addPhysicalGroup(2, {1}, 1);
    gmsh::model::setPhysicalName (2, 1, "fluid");

    // ── Поле сгущения у острого угла ──────────────────────────────
    int f1 = gmsh::model::mesh::field::add("Distance");
    gmsh::model::mesh::field::setNumbers(f1, "PointsList", {4});

    int f2 = gmsh::model::mesh::field::add("Threshold");
    gmsh::model::mesh::field::setNumber(f2, "InField",  f1);
    gmsh::model::mesh::field::setNumber(f2, "SizeMin",  h_step);
    gmsh::model::mesh::field::setNumber(f2, "SizeMax",  h_far);
    gmsh::model::mesh::field::setNumber(f2, "DistMin",  0.0);
    gmsh::model::mesh::field::setNumber(f2, "DistMax",  0.5);

    gmsh::model::mesh::field::setAsBackgroundMesh(f2);
}


void BuildStep_struct() {
    //
    //  y=Ly: (1)────────(2)──────────(3)
    //         |  Блок A  |   Блок B   |
    //  y=sh: (4)────────(5)──────────(6)
    //         |  Блок C  |              
    //  y=0:  (7)────────(8)
    //        x=0       x=bx      x=Lx
    //
 
    const double Lx  = 3.0;
    const double Ly  = 1.0;
    const double sx  = 2.4;
    const double sh  = 0.2;
    const double bx  = Lx - sx;
 
    const double h   = 0.02;
 
    const int NA_x = (int)std::round(bx / h);       
    const int NB_x = (int)std::round(sx / h);        
    const int NA_y = (int)std::round((Ly-sh) / h); 
    const int NC_y = (int)std::round(sh / h);       
 
    gmsh::model::add("step_structured");
 
    // ── Точки ───────────────────────────
    gmsh::model::geo::addPoint(0,Ly,0,h,1);  // левый верх
    gmsh::model::geo::addPoint(bx,Ly,0,h,2);  // верх общей границы A-B
    gmsh::model::geo::addPoint(Lx,Ly,0,h,3);  // правый верх
    gmsh::model::geo::addPoint(0,sh,0,h,4);  // лево на уровне уступа
    gmsh::model::geo::addPoint(bx,sh,0,h,5);  // острый угол уступа
    gmsh::model::geo::addPoint(Lx,sh,0,h,6);  // право на уровне уступа
    gmsh::model::geo::addPoint(0,0, 0,h,7);  // левый низ
    gmsh::model::geo::addPoint(bx,0,0,h,8);  // низ уступа
 
    // ── Линии ───────────────────────────
    // Блок A: (1)(2)(5)(4)
    gmsh::model::geo::addLine(1, 2, 1);   // потолок A
    gmsh::model::geo::addLine(2, 5, 2);   // общая граница A-B (stitch)
    gmsh::model::geo::addLine(5, 4, 3);   // низ A = верх блока C
    gmsh::model::geo::addLine(4, 1, 4);   // лево A (inflow верхняя часть)
 
    // Блок B: (2)(3)(6)(5)
    gmsh::model::geo::addLine(2, 3, 5);   // потолок B
    gmsh::model::geo::addLine(3, 6, 6);   // право B (outflow)
    gmsh::model::geo::addLine(6, 5, 7);   // низ B (горизонталь уступа)

 
    // Блок C: (4)(5)(8)(7)
    gmsh::model::geo::addLine(5, 8, 8);   // право C = вертикаль уступа (wall)
    gmsh::model::geo::addLine(8, 7, 9);   // низ C (wall)
    gmsh::model::geo::addLine(7, 4, 10);  // лево C (inflow нижняя часть)
 
    // ── Поверхности ──────────────────────────────
    gmsh::model::geo::addCurveLoop({1, 2, 3, 4}, 1);
    gmsh::model::geo::addPlaneSurface({1}, 1);
 
    // Блок B: обход (2->3->6->5->2) = линии 5, 6, 7, -2
    gmsh::model::geo::addCurveLoop({5, 6, 7, -2}, 2);
    gmsh::model::geo::addPlaneSurface({2}, 2);
 
    gmsh::model::geo::addCurveLoop({-3, 8, 9, 10}, 3);
    gmsh::model::geo::addPlaneSurface({3}, 3);
 
    gmsh::model::geo::synchronize();
 
    // ── Transfinite ──────────────────────────────────
    // Блок A
    gmsh::model::mesh::setTransfiniteCurve(1,  NA_x + 1);  // потолок A
    gmsh::model::mesh::setTransfiniteCurve(2,  NA_y + 1);  // граница A-B
    gmsh::model::mesh::setTransfiniteCurve(3,  NA_x + 1);  // низ A
    gmsh::model::mesh::setTransfiniteCurve(4,  NA_y + 1);  // лево A
 
    // Блок B 
    gmsh::model::mesh::setTransfiniteCurve(5,  NB_x + 1);  // потолок B
    gmsh::model::mesh::setTransfiniteCurve(6,  NA_y + 1);  // право B
    gmsh::model::mesh::setTransfiniteCurve(7,  NB_x + 1);  // низ B
 
    // Блок C
    gmsh::model::mesh::setTransfiniteCurve(8,  NC_y + 1);  // право C
    gmsh::model::mesh::setTransfiniteCurve(9,  NA_x + 1);  // низ C
    gmsh::model::mesh::setTransfiniteCurve(10, NC_y + 1);  // лево C
 
    gmsh::model::mesh::setTransfiniteSurface(1);
    gmsh::model::mesh::setTransfiniteSurface(2);
    gmsh::model::mesh::setTransfiniteSurface(3);
 
    // Recombine — треугольники -> квадраты
    gmsh::model::mesh::setRecombine(2, 1);
    gmsh::model::mesh::setRecombine(2, 2);
    gmsh::model::mesh::setRecombine(2, 3);
 
    // ── Физические группы ─────────────────────
    // Inflow = левая сторона блока A + левая сторона блока C
    gmsh::model::addPhysicalGroup(1, {4, 10}, 10);
    gmsh::model::setPhysicalName (1, 10, "inflow");
 
    // Outflow = правая сторона блока B
    gmsh::model::addPhysicalGroup(1, {6}, 11);
    gmsh::model::setPhysicalName (1, 11, "outflow");
 
    // Wall
    gmsh::model::addPhysicalGroup(1, {1, 5, 7, 8, 9}, 12);
    gmsh::model::setPhysicalName (1, 12, "wall");
 
    gmsh::model::addPhysicalGroup(2, {1, 2, 3}, 1);
    gmsh::model::setPhysicalName (2, 1, "fluid");
}


} 

