// -*- mode: C++; tab-width: 4; indent-tabs-mode: nil; c-basic-offset: 4 -*-
// vi: set et ts=4 sw=4 sts=4:
//
// SPDX-FileCopyrightText: Copyright © Timo Koch
// SPDX-License-Identifier: GPL-3.0-or-later
//
#include <config.h>
#include <type_traits>

#include <chrono>
#include <thread>

#include <dune-alugrid-config.hh>
#include <dune/alugrid/grid.hh>
#include <dune/common/fvector.hh>

#include <dumux/common/initialize.hh>
#include <dumux/common/properties.hh>
#include <dumux/common/parameters.hh>
#include <dumux/common/numeqvector.hh>
#include <dumux/common/boundarytypes.hh>
#include <dumux/common/fvproblem.hh>

#include <dumux/io/vtkoutputmodule.hh>
#include <dumux/io/grid/gridmanager_alu.hh>
#include <dumux/io/container.hh>
#include <dumux/io/chrono.hh>

#include <dumux/discretization/box.hh>
#include <dumux/discretization/evalsolution.hh>
#include <dumux/discretization/elementsolution.hh>

#include <dumux/linear/linearsolvertraits.hh>
#include <dumux/linear/linearalgebratraits.hh>
#include <dumux/linear/istlsolvers.hh>
#include <dumux/linear/pdesolver.hh>

#include <dumux/assembly/fvassembler.hh>

#ifdef PREPARE_BOUNDARY
#include <dumux/nonlinear/leastsquares.hh>
#endif

#include "model.hh"

namespace Dumux {

//////////////////////////////////////////////////////////////
//
// We solve the diffusion equation (see model.hh):
//
//     ∂c/∂t - ∇·(D∇c) = q,
//
// which means on the boundary we have to specify the flux:
//
//     -D∇c·n = k (c_b/φ_b - c/φ),
//
// where c_b is the boundary concentration, φ is the porosity,
// and k is the surface conductance. By dividing by φ, we get
// the fluid concentration c_f = c/φ from the
// total concentration c.
//
// To obtain the boundary concentration c_b at time t, two
// strategies are implemented. The parameter
// "Problem.UseCurveFit" in the parameter file determines
// which strategy is used:
//
// 1. Linear interpolation between given data points (false)
// 2. Biexponential curve fit (true)
//
// The source term q is implemented in the `source` method of
// the problem class. Here we have a simple transfer to blood
// compartment:
//
//     q = c kB,
//
// where kB is the transfer coefficient to the blood compartment.
//
// The diffusion tensor D can be isotropic or anisotropic.
// The parameter "Problem.UseIsotropicMeanDiffusion" in the
// parameter file determines which strategy is used. In the
// isotropic case, the diffusion tensor is diagonal with the
// same value in all directions. The mean value from the
// data set is used. For the anisotropic case, the full
// diffusion tensor is used.
//
// The simulation can be run in parallel with MPI.
//
///////////////////////////////////////////////////////////////
template<class TypeTag>
class DiffusionTestProblem : public FVProblem<TypeTag>
{
    using ParentType = FVProblem<TypeTag>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using FVElementGeometry = typename GridGeometry::LocalView;
    using SubControlVolume = typename GridGeometry::SubControlVolume;
    using SubControlVolumeFace = typename GridGeometry::SubControlVolumeFace;
    using Element = typename GridGeometry::LocalView::Element;
    using GlobalPosition = typename Element::Geometry::GlobalCoordinate;
    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using PrimaryVariables = GetPropType<TypeTag, Properties::PrimaryVariables>;
    using NumEqVector = Dumux::NumEqVector<PrimaryVariables>;
    using BoundaryTypes = Dumux::BoundaryTypes<GetPropType<TypeTag, Properties::ModelTraits>::numEq()>;
    using Tensor = Dune::FieldMatrix<double, 3, 3>;
    enum class DiffusionType { DataIsotropic, DataTensor, LiteratureIsotropic };
public:
    DiffusionTestProblem(std::shared_ptr<const GridGeometry> gridGeometry)
    : ParentType(gridGeometry)
    {
        // model parametersr read from parameter file
        k_ = getParam<Scalar>("Problem.SurfaceConductance");
        transferCoeffToBlood_ = getParam<Scalar>("Problem.TransferCoeffToBlood");
        porosityBrain_ = getParam<Scalar>("Problem.PorosityBrain", 0.2);
        porositySAS_ = getParam<Scalar>("Problem.PorositySAS", 1.0);

        // the time points at which the boundary data is given
        times_ = {0, 15716, 86001, 172280, 251641};

        // whether to use a biexpontial curve fit or just linear interpolation in between the given data points
        useCurveFit_ = getParam<bool>("Problem.UseCurveFit", false);

        // whether to use isotropic mean diffusion or the full potentially anisotropic diffusion tensor
        const auto diffType = getParam<std::string>("Problem.DiffusionType");
        if (diffType != "LiteratureIsotropic") throw std::runtime_error("unsupported input fields");
        diffusionType_ = DiffusionType::LiteratureIsotropic;
    }

    BoundaryTypes boundaryTypesAtPos(const GlobalPosition& globalPos) const
    {
        BoundaryTypes values;
        values.setAllNeumann();
        return values;
    }

    template<class ElementVolumeVariables, class ElementFluxVariablesCache>
    NumEqVector neumann(const Element& element,
                        const FVElementGeometry& fvGeometry,
                        const ElementVolumeVariables& elemVolVars,
                        const ElementFluxVariablesCache& elemFluxVarsCache,
                        const SubControlVolumeFace& scvf) const
    {
        const auto& scv = fvGeometry.scv(scvf.insideScvIdx());
        const auto dofIndex = scv.dofIndex();
        const auto& volVars = elemVolVars[scv];
        const auto insideConcentration = volVars.priVar(0);
        const auto boundaryConcentration = concentrationBoundaryData(dofIndex);

        // to convert total concentration to fluid concentration, divide by porosity
        return {
            -k_*(boundaryConcentration/porositySAS_ - insideConcentration/porosityBrain_)
        };
    }

    // transfer to blood
    template<class ElementVolumeVariables>
    NumEqVector source(const Element &element,
                       const FVElementGeometry& fvGeometry,
                       const ElementVolumeVariables& elemVolVars,
                       const SubControlVolume &scv) const
    {
        return {
            -(elemVolVars[scv].priVar(0)/porosityBrain_)*transferCoeffToBlood_
        };
    }

    Tensor diffusionCoefficient(const Element& element, const SubControlVolume& scv) const
    { return diffusionCoefficient_[scv.elementIndex()]; }

    void setTime(const Scalar t) { time_ = t; }

    template<class GridData>
    void setGridData(const GridData& gridData) { setGridData_(gridData); }

    void updateBoundaryDataForOutput(std::vector<Scalar>& cBoundary, const Scalar t)
    {
        const auto& gridView = this->gridGeometry().gridView();
        for (const auto& vertex : vertices(gridView))
        {
            const auto vIdx = this->gridGeometry().dofMapper().index(vertex);
            if (this->gridGeometry().dofOnBoundary(vIdx))
                cBoundary[vIdx] = concentrationBoundaryData(vIdx);
        }
    }

    const Dune::BlockVector<double>& checkPoints() const
    { return times_; }

private:
    Scalar concentrationBoundaryData(int dofIndex) const
    {
        const auto& p = concentrationBoundaryDataParams_[dofIndex];
        return concentrationBoundaryDataFunction_(time_, p);
    }

    Scalar concentrationBoundaryDataFunction_(const Scalar time, const Dune::BlockVector<Scalar>& p) const
    {
        // check if any parameters are not finite
        for (int i = 0; i < p.size(); ++i)
            if (!std::isfinite(p[i]))
                DUNE_THROW(Dune::Exception, "Invalid parameter values: " << p);

        if (useCurveFit_)
        {
            const auto days = time/86400.0;
            return p[0]*days*std::exp(-p[1]*days);
        }
        else
            return Dumux::interpolate<InterpolationPolicy::LinearTable>(time, times_, p);
    }

private:
    Scalar k_;
    Scalar transferCoeffToBlood_;
    Scalar porosityBrain_, porositySAS_;
    std::vector<Tensor> diffusionCoefficient_;
    std::vector<Dune::BlockVector<Scalar>> concentrationBoundaryDataParams_;
    std::vector<Dune::BlockVector<Scalar>> concentrationElementDataParams_;
    Scalar time_;
    bool useCurveFit_;
    DiffusionType diffusionType_;

    Dune::BlockVector<double> times_;

    template<class GridData>
    void setGridData_(const GridData& gridData)
    {
        const auto& gridView = this->gridGeometry().gridView();
        diffusionCoefficient_.resize(gridView.size(0), Tensor(0.0));

        for (const auto& element : elements(gridView))
        {
            const auto eIdx = this->gridGeometry().elementMapper().index(element);
            if (diffusionType_ == DiffusionType::DataTensor)
            {
                static const auto waterToGadobutrolRatio = getParam<Scalar>("Problem.DiffusionCoefficientWaterToGadobutrolRatio", 3.5e-10/3e-9); // mm^2/s
                const auto data = gridData.template getArrayParameter<double, 9>(element, "dt");
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j)
                        diffusionCoefficient_[eIdx][i][j] = data[i*3 + j] * waterToGadobutrolRatio;
            }
            else if (diffusionType_ == DiffusionType::DataIsotropic)
            {
                static const auto waterToGadobutrolRatio = getParam<Scalar>("Problem.DiffusionCoefficientWaterToGadobutrolRatio", 3.5e-10/3e-9); // mm^2/s
                const auto data = gridData.getParameter(element, "md");
                for (int i = 0; i < 3; ++i)
                    diffusionCoefficient_[eIdx][i][i] = data * waterToGadobutrolRatio;
            }
            else
            {
                const auto marker = gridData.getParameter(element, "subdomains");
                static const auto grayMatterEffDiffusionCoefficient = getParam<Scalar>("Problem.GrayMatterEffectiveDiffusionCoefficient", 1.4e-4); // mm^2/s
                static const auto whiteMatterEffDiffusionCoefficient = getParam<Scalar>("Problem.WhiteMatterEffectiveDiffusionCoefficient", 1.1e-4); // mm^2/s
                for (int i = 0; i < 3; ++i)
                    diffusionCoefficient_[eIdx][i][i] = marker == 1 ? grayMatterEffDiffusionCoefficient : whiteMatterEffDiffusionCoefficient;
            }
        }

        Dune::BlockVector<Scalar> boundaryData(times_.size());
        concentrationBoundaryDataParams_.resize(this->gridGeometry().numDofs());
#ifdef PREPARE_BOUNDARY
        std::ofstream coeff("fit.bin",std::ios::binary);
        coeff.exceptions(std::ios::badbit | std::ios::failbit);
        std::size_t converged = 0;
#else
        std::ifstream coeff("fit.bin",std::ios::binary);
        coeff.exceptions(std::ios::badbit | std::ios::failbit);
#endif
        std::size_t numBoundaryVertices = 0;
        for (const auto& vertex : vertices(gridView))
        {
            const auto vIdx = this->gridGeometry().dofMapper().index(vertex);
            if (!this->gridGeometry().dofOnBoundary(vIdx))
                continue;

            ++numBoundaryVertices;

            for (int i = 0; i < times_.size(); ++i)
            {
                boundaryData[i]
                    = gridData.getParameter(vertex, Fmt::format("boundary-concentration-{:d}", int(times_[i])));

                if (!std::isfinite(boundaryData[i]))
                    DUNE_THROW(Dune::Exception, "Invalid boundary data at vertex " << vIdx << " at time " << times_[i]);
            }

            if (useCurveFit_)
            {
                Dune::BlockVector<double> p({0.2, 1.0});
#ifdef PREPARE_BOUNDARY
                Dune::BlockVector<double> res(times_.size());
                const auto residual = [&](const auto& params)
                {
                    for (size_t i = 0; i < times_.size(); ++i)
                    {
                        res[i] = this->concentrationBoundaryDataFunction_(times_[i], params) - boundaryData[i];

                        // enforce some bounds on the parameters
                        if (params[0] < 0.0 || params[0] > 10.0)
                            res[i] = params[0]*1e4;

                        if (params[1] < 0.0 || params[1] > 5.0)
                            res[i] = params[1]*1e4;

                        if (!std::isfinite(res[i]))
                            DUNE_THROW(Dune::Exception, "Invalid residual value at vertex " << vIdx << " at time "
                                        << times_[i] << ": " << res[i] << " for parameters " << params);
                    }
                    return res;
                };

                {



                    const auto c = Optimization::makeNonlinearLeastSquaresSolver(residual, p, times_.size())->apply(p);



                    if (c) ++converged;
                }

                std::uint64_t key=vIdx;
                coeff.write(reinterpret_cast<char*>(&key),8);
                for (double y:boundaryData) coeff.write(reinterpret_cast<char*>(&y),8);
                for (double y:p) coeff.write(reinterpret_cast<char*>(&y),8);
#else
                std::uint64_t key;
                coeff.read(reinterpret_cast<char*>(&key),8);
                if (key!=vIdx) throw std::runtime_error("boundary index mismatch");
                for (double y:boundaryData) {
                    double z; coeff.read(reinterpret_cast<char*>(&z),8);
                    if (y!=z) throw std::runtime_error("boundary input mismatch");
                }
                for (auto& y:p) coeff.read(reinterpret_cast<char*>(&y),8);
#endif
                concentrationBoundaryDataParams_[vIdx] = p;
            }
            else
                concentrationBoundaryDataParams_[vIdx] = boundaryData;
        }

#ifdef PREPARE_BOUNDARY
        std::cerr << "Boundary fits " << converged << "/" << numBoundaryVertices << std::endl;
#else
        if (coeff.peek()!=EOF) throw std::runtime_error("extra boundary coefficients");
#endif
    }
};

} // end namespace Dumux

namespace Dumux::Properties::TTag {

// compile-time configuration of simulation
struct DiffusionTest
{
    using InheritsFrom = std::tuple<DiffusionModel, BoxModel>;

    using Scalar = double;
    using Grid = Dune::ALUGrid<3, 3, Dune::simplex, Dune::nonconforming>;

    template<class TypeTag>
    using Problem = DiffusionTestProblem<TypeTag>;

    using EnableGridVolumeVariablesCache = std::true_type;
    using EnableGridFluxVariablesCache = std::true_type;
    using EnableGridGeometryCache = std::true_type;
};

} // end namespace Dumux::Properties::TTag


//////////////////////////////////////////////////////////////
//
// Main function
//
// The main function initializes the grid, the problem, and
// the solution vector. It then sets up the time loop and
// the VTK output module. The main loop advances the solution
// in time and writes the solution to VTK files.
//
// The assembler assembles the linear system in residual form
// and the linear solver solves the linear system. Here, we
// use an algebraic multigrid preconditioned flexible GMRES
// (AMG-FGMRES) solver.
//
///////////////////////////////////////////////////////////////
int simulate(int argc, char** argv)
{
    using namespace Dumux;

    Dumux::initialize(argc, argv);
    Parameters::init(argc, argv);

    using TypeTag = Properties::TTag::DiffusionTest;

    using Scalar = GetPropType<TypeTag, Properties::Scalar>;
    using Grid = GetPropType<TypeTag, Properties::Grid>;
    using GridGeometry = GetPropType<TypeTag, Properties::GridGeometry>;
    using Problem = GetPropType<TypeTag, Properties::Problem>;
    using SolutionVector = GetPropType<TypeTag, Properties::SolutionVector>;
    using GridVariables = GetPropType<TypeTag, Properties::GridVariables>;

    std::ifstream input(getParam<std::string>("Grid.File"),std::ios::binary);
    input.exceptions(std::ios::badbit|std::ios::failbit);
    auto read=[&](auto& a){input.read(reinterpret_cast<char*>(&a),sizeof(a));};
    unsigned nv,ne;
    read(nv); read(ne);
    if(nv!=208817 || ne!=1022134) throw std::runtime_error("unexpected mesh dimensions");
    auto factory = std::make_shared<Dune::GridFactory<Grid>>();
    for(unsigned i=0;i<nv;i++) {
        Dune::FieldVector<double,3> p;
        for(auto& v:p)read(v);
        factory->insertVertex(p);
    }
    std::vector<unsigned> ids(4);
    for(unsigned i=0;i<ne;i++) {
        for(auto& v:ids)read(v);
        factory->insertElement(Dune::GeometryTypes::tetrahedron,ids);
    }
    VTKReader::Data cellData,pointData;
    std::array<std::vector<double>*,5> histories;
    int idx=0;
    for(int t:{0,15716,86001,172280,251641}){
        auto& a=pointData["boundary-concentration-"+std::to_string(t)];
        a.resize(nv); histories[idx++]=&a;
    }
    for(unsigned i=0;i<nv;i++) for(auto* h:histories)read((*h)[i]);
    auto& sub=cellData["subdomains"]; sub.resize(ne);
    for(auto& x:sub){unsigned char region;read(region);x=region;}
    std::shared_ptr<Grid> grid=factory->createGrid();
    auto gridData=std::make_shared<GridData<Grid>>(grid,factory,std::move(cellData),std::move(pointData));
    const auto leafGridView=grid->leafGridView();
    if(leafGridView.size(3)!=nv || leafGridView.size(0)!=ne) throw std::runtime_error("inconsistent grid");
    auto gridGeometry = std::make_shared<GridGeometry>(leafGridView);
    auto problem = std::make_shared<Problem>(gridGeometry);
    SolutionVector sol(gridGeometry->numDofs()); sol = 0.0;

    // read diffusion tensor data and concentration boundary data
    problem->setGridData(*gridData);
#ifdef PREPARE_BOUNDARY
    return 0;
#else

    auto gridVariables = std::make_shared<GridVariables>(problem, gridGeometry);
    gridVariables->init(sol);

    auto timeLoop = std::make_shared<CheckPointTimeLoop<Scalar>>(
        Chrono::toSeconds(getParam("TimeLoop.TStart", "0")),
        Chrono::toSeconds(getParam("TimeLoop.InitialTimeStepSize")),
        Chrono::toSeconds(getParam("TimeLoop.TEnd"))
    );

    using Assembler = FVAssembler<TypeTag, DiffMethod::numeric>;
    using LinearSolver = AMGFGMRESIstlSolver<LinearSolverTraits<GridGeometry>, LinearAlgebraTraitsFromAssembler<Assembler>>;
    using Solver = Dumux::LinearPDESolver<Assembler, LinearSolver>;

    auto oldSol = sol; // copy the vector to store state of previous time step
    auto assembler = std::make_shared<Assembler>(problem, gridGeometry, gridVariables, timeLoop, oldSol);
    auto linearSolver = std::make_shared<LinearSolver>(gridGeometry->gridView(), gridGeometry->dofMapper());
    Solver solver(assembler, linearSolver);

    const auto& cp = problem->checkPoints();
    timeLoop->setCheckPoint(cp.begin()+1, cp.end());
    timeLoop->start(); do
    {
        // set the current time in the problem
        problem->setTime(timeLoop->time() + timeLoop->timeStepSize());

        // assemble & solve
        bench::cur.step = timeLoop->timeStepIndex()+1;
        bench::cur.dt = timeLoop->timeStepSize();
        solver.solve(sol);

        // make the new solution the old solution
        oldSol = sol;
        gridVariables->advanceTimeStep();

        // advance to the time loop to the next step
        timeLoop->advanceTimeStep();

    } while (!timeLoop->finished());
    timeLoop->finalize(leafGridView.comm());
    if (std::abs(timeLoop->time()-259200.)>1e-6) throw std::runtime_error("incomplete simulation");
    VtkOutputModule<GridVariables, SolutionVector> vtkWriter(*gridVariables,sol,problem->name());
    vtkWriter.addVolumeVariable([](const auto& vv){return vv.priVar(0);},"c");
    vtkWriter.write(timeLoop->time());
    auto& x=sol;
    std::ofstream field("final.bin",std::ios::binary);
    for(auto& block:x) for(auto value:block) field.write(reinterpret_cast<const char*>(&value),sizeof(value));
    return 0;
#endif
} // end main

int main(int argc,char** argv) {
 std::cout.setstate(std::ios::failbit);
 try {
     auto rc=simulate(argc,argv);
#ifndef PREPARE_BOUNDARY
     bench::dump();
#endif
     return rc;
 }
 catch(const std::exception& e){bench::dump();std::ofstream("error.txt")<<e.what();return 1;}
 catch(...){bench::dump();std::ofstream("error.txt")<<"unknown failure";return 1;}
}
