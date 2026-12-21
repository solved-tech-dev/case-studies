// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
/*****************************************************************************
 *   See the file COPYING for full copying permissions.                      *
 *                                                                           *
 *   This program is free software: you can redistribute it and/or modify    *
 *   it under the terms of the GNU General Public License as published by    *
 *   the Free Software Foundation, either version 3 of the License, or       *
 *   (at your option) any later version.                                     *
 *                                                                           *
 *   This program is distributed in the hope that it will be useful,         *
 *   but WITHOUT ANY WARRANTY; without even the implied warranty of          *
 *   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the            *
 *   GNU General Public License for more details.                            *
 *                                                                           *
 *   You should have received a copy of the GNU General Public License       *
 *   along with this program.  If not, see <http://www.gnu.org/licenses/>.   *
 *****************************************************************************/

#include <config.h>

#include <iostream>

#include <dune/common/parallel/mpihelper.hh>

#include <dumux/common/properties.hh>
#include <dumux/common/parameters.hh>

#include <dumux/linear/istlsolvers.hh>
#include <dumux/common/initialize.hh>
#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/linear/pdesolver.hh>
#include <dumux/assembly/fvassembler.hh>

#include <dumux/io/vtkoutputmodule.hh>
#include <dumux/io/format.hh>

#include "gridmanager.hh"
#include "properties.hh"

int simulate(int argc, char** argv)
{
    using namespace Dumux;

    //! define the type tag for this problem
    using TypeTag = Properties::TTag::TracerTest;

    //! initialize MPI, finalize is done automatically on exit
    Dumux::initialize(argc, argv);

    // parse the command line arguments and input file
    Parameters::init(argc, argv);

    // try to create a grid (from the given grid file or the input file)
    ImageGridManager gridManager;
    gridManager.init();
    const auto& gridData = gridManager.data();

    //! we compute on the leaf grid view
    const auto& leafGridView = gridManager.grid().leafGridView();

    //! create the finite volume grid geometry
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    auto gridGeometry = std::make_shared<GridGeometry>(leafGridView);


    //! the problem (initial and boundary conditions)
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    auto problem = std::make_shared<Problem>(gridGeometry, gridData);

    //! the solution vector
    using SolutionVector = GetPropType<TypeTag, Properties::SolutionVector>;
    SolutionVector x;
    problem->applyInitialSolution(x);

    //! the grid variables
    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;
    auto gridVariables = std::make_shared<GridVariables>(problem, gridGeometry);
    gridVariables->init(x);

    //! intialize the vtk output module
    VtkOutputModule<GridVariables, SolutionVector> vtkWriter(*gridVariables, x, problem->name());
    vtkWriter.addVolumeVariable([](const auto& v){ return v.moleFraction(0, 0)*v.molarDensity(0); }, "T");
    vtkWriter.addVolumeVariable([](const auto& v){ return v.diffusionCoefficient(0, 0, 0); }, "λ");
    const bool enableVtkOutput = getParam<bool>("Problem.EnableVtkOutput", true);


    //! the assembler with time loop for instationary problem
    using Assembler = FVAssembler<TypeTag, DiffMethod::numeric>;
    auto assembler = std::make_shared<Assembler>(problem, gridGeometry, gridVariables);

    //! the linear solver
    using LinearSolver = AMGFGMRESIstlSolver<LinearSolverTraits<GridGeometry>, LinearAlgebraTraitsFromAssembler<Assembler>>;
    auto linearSolver = std::make_shared<LinearSolver>(leafGridView, gridGeometry->dofMapper());

    LinearPDESolver<Assembler, LinearSolver> solver(assembler, linearSolver);
    solver.solve(x);

    // write output
    if (enableVtkOutput)
        vtkWriter.write(1.0, Dune::VTK::appendedraw);

    //! Compute fluxes over the Dirichlet boundaries
    std::ofstream field("final.bin",std::ios::binary);
    for(auto& block:x) for(auto value:block) field.write(reinterpret_cast<const char*>(&value),sizeof(value));
    return 0;
} // end main

int main(int argc,char** argv) {
 std::cout.setstate(std::ios::failbit);
 try {auto rc=simulate(argc,argv); bench::dump();return rc;}
 catch(const std::exception& e){bench::dump();std::ofstream("error.txt")<<e.what();return 1;}
 catch(...){bench::dump();std::ofstream("error.txt")<<"unknown failure";return 1;}
}
