/* ************************************************************************ */
/* Coded by Takuro Tokunaga                                                 */
/* Two-dimensional heat conduction equation solved by Finite Element Method */
/* About this code:                                                         */
/* Liner interpolation                                                      */
/* Required files:                                                          */
/* 1. rectangle1.msh: number of coord and nord                              */
/* 2. rectangle2.msh: cord information                                      */
/* 3. rectangle3.msh: nord information                                      */
/* 4. parameters.txt                                                        */
/* 5. rectangle-t.bc                                                        */
/* 6. rectangle-num.bc                                                      */
/* 7. rectangle-n.bc                                                        */
/* Started: September 20, 2026                                              */
/* Updated: November 26, 2026                                               */
/* ************************************************************************ */
/* For functions */
#include "../include/Timer.hpp"
#include "../include/Parameter.hpp"
#include "../include/Mesh.hpp"
#include "../include/Boundary.hpp"
#include "../include/Element.hpp"
#include "../include/Output.hpp"
#include "../include/Solver.hpp"

/*  */
#include <format>   /* for format*/
#include <iostream> /* for std cout*/

int main(){    
    const std::filesystem::path root_dir{PROJECT_ROOT_DIR};
    const std::filesystem::path input_dir  = root_dir / "inputs";
    const std::filesystem::path output_dir = root_dir / "results";    
    
    //
    Timer timer("LoadedTimer instance");                     /* instance of a class */
    ParameterInput param("Parameter instance");              /* instance of a class */
    MeshInput mesh("Mesh instance");                         /* instance of a class */
    BoundaryInput bc("Boundary Condition instance");         /* instance of a class */
    ElementInput elem("Element instance");                   /* instance of a class */
    OutputResult out("Output instance", output_dir, "step"); /* instance of a class */
    Solver solver("Solver instance");                        /* instance of a class */

    // configurationT, display functions
    timer.configurationTimer();
    param.displayParameters();
    mesh.displayParameters();
    bc.display_NBC_Numbers();
    elem.displayElements();
    out.displayOutput();
    solver.displaySolver();        

    // read parameters    
    param.readParameters((input_dir / "parameters.txt").string()); 
    
    // mesh
    mesh.readMeshParameters((input_dir / "rectangle1.msh").string()); 
    mesh.readMeshCoordinates((input_dir / "rectangle2.msh").string());     
    mesh.readMeshNodes((input_dir / "rectangle3.msh").string());
    
    // bc
    bc.read_NBC_Numbers((input_dir / "rectangle-num.bc").string());
    bc.readFixedTemperature((input_dir / "rectangle-t.bc").string());
    bc.readNBC((input_dir / "rectangle-n.bc").string()); // memo - line 220 to 245 were skipped. You can update them when applying for natural BC.

    // display thermal properties
    std::cout << std::format("--- Loaded Thermal Properties ---\n");
    std::cout << std::format("Thermal conductivity: {}\n", param.thermal_conductivity);
    std::cout << std::format("Density: {}\n", param.density);
    std::cout << std::format("Specific Heat: {}\n", param.specific_heat);

    // display mesh parameters
    std::cout << std::format("--- Loaded Mesh Parameters ---\n");    
    std::cout << std::format("Number of Nodes: {}\n", mesh.getNumNodes());    
    std::cout << std::format("Number of Elements: {}\n", mesh.getNumElements());    
    std::cout << std::format("Time Step: {}\n", mesh.getDt());    
    
    // display number of boundary & natural boundary conditions
    std::cout << std::format("--- Loaded Mesh Parameters ---\n");    
    std::cout << std::format("Number of Boundary Condition 1: {}\n", bc.nbc1);    
    std::cout << std::format("Number of Boundary Condition 2: {}\n", bc.nbc2);    
    std::cout << std::format("Number of Boundary Condition 3: {}\n", bc.nbc3);
    std::cout << std::format("Number of Natural Boundary Condition: {}\n", bc.nbcn);

    // display
    //mesh.displayCoordinates(mesh.np); // display mesh coordinates
    //mesh.displayNodes(mesh.ne);       // display mesh noedes    
    //bc.displayTemperature();          // display temperature
    //bc.displayNBC();                  // display natural boundary conditions

    // Calculation of the element matrix
    elem.elementMatrix(mesh); // pass mesh object

    // solve & output
    solver.initialize(mesh.getNumNodes(), 0.0);
    out.writeVtk(0, mesh, solver.getTemperature());

    constexpr int max_steps{10};
    constexpr int output_interval{1};    

    // Remaining: 346-396, time loop routine
    const double elapsed_time = timer.timeCount([&](){
        for (int step = 1; step <= max_steps; ++step) {
            solver.advanceStep(mesh);
            if (step % output_interval == 0) {
                out.writeVtk(step, mesh, solver.getTemperature());
            }
        }
    });    
    
    timer.timeDisplay(elapsed_time);

    return 0;
}