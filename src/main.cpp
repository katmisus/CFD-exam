#include "mesh/mesh_io.hpp"
#include "physics/init.hpp"
#include "solver/solver.hpp"
#include "io/vtk.hpp"
#include "io/config.hpp"
#include <iostream>
#include <string>
#include <iomanip>
#include <sstream>
#include <filesystem>

int main(int argc, char* argv[]) {

    std::string cfg_file = (argc > 1) ? argv[1] : "config.txt";
    Config cfg(cfg_file);

    // 1. Считываем все, что надо
    // Параметры течения
    FlowParams fp;
    fp.mach    = cfg.get_double("mach", 0.3);
    fp.alpha   = cfg.get_double("alpha", 0.0) * M_PI / 180.0; 
    fp.gamma   = cfg.get_double("gamma", 1.4);
    fp.p_inf   = cfg.get_double("p_inf", 1.0 / 1.4);
    fp.rho_inf = cfg.get_double("rho_inf", 1.0);
    fp.update();

    // Параметры схемы
    std::string mesh_file = cfg.get_string("mesh_file", "Meshes/cylinder.msh");
    Mesh mesh = load_gmsh(mesh_file);
    
    const double CFL = cfg.get_double("CFL", 0.5);

    // Параметры записи
    const double T_end   = cfg.get_double("T_end", 10.0);
    const int    io_step = cfg.get_int   ("io_step", 100);

    // 2. Обрабатываем все, что нужно для корректной записи файлов
    namespace fs = std::filesystem;
    std::string mesh_name = fs::path(mesh_file).stem().string();
    std::string cfg_name = fs::path(cfg_file).stem().string();
    std::string out_dir  = cfg.get_string("out_dir", "output") + "/" + cfg_name;

    std::string out_name = "output/" + cfg_name + "/final.vtk";
    fs::create_directories(fs::path(out_name).parent_path());

    if (fs::exists(out_dir))
        fs::remove_all(out_dir);
    fs::create_directories(out_dir);

    auto make_filename = [&](int fr) {
        std::ostringstream ss;
        ss << out_dir << "/flow_" << std::setw(4) << std::setfill('0') << fr << ".vtk";
        return ss.str();
    };

    // 3. Считаем
    double t = 0.0;
    int step = 0;
    int frame = 0;

    init_flow(mesh, fp);
    write_vtk(mesh, make_filename(frame++));  

    while (t < T_end) {

        double dt = compute_dt(mesh, CFL, fp);
        if (t + dt > T_end) dt = T_end - t;

        residuals(mesh, fp);
        euler_step(mesh, dt);

        t += dt;
        step += 1;

        if (step % io_step == 0){
            write_vtk(mesh, make_filename(frame++));
            std::cout << "t = " << std::fixed << std::setprecision(4) << t
                            << "  step = " << step
                            << "  frame = " << frame - 1 << "\n";
        }
        if (t == T_end) {
            write_vtk(mesh, make_filename(frame++));
            write_vtk(mesh, out_name);
            std::cout << "t = " << std::fixed << std::setprecision(4) << t
                            << "  step = " << step
                            << "  frame = " << frame - 1 << "\n";
        }
        
    }

    std::cout << "Done. " << frame << " frames written to " << out_dir << "/\n";
    return 0;
}
